#ifndef BARTCORE_WORKERS_HPP
#define BARTCORE_WORKERS_HPP

#include <algorithm>
#include <condition_variable>
#include <cstddef>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#ifndef _WIN32
#include <csignal>   // block SIGINT in worker threads
#include <unistd.h>  // getpid
#endif
#include <thread>
#include <vector>

/// \file
/// The threads the engine starts, and how many a job is worth. None of them
/// calls into R.

namespace bartcore {

/// The threads to take \p numRows rows through \p numTrees trees, a tree
/// counted once for each draw of it: one for each 65,536 rows of a tree, at
/// least 1 and otherwise at most \p most.
///
/// So many take several times as long as waking a thread, or starting one, on
/// the machines timed (docs/design/engine-constants.md). A tree costs as much
/// before its first row as some 32 rows do, hence the 32. No result depends on
/// the answer.
inline std::size_t threadsFor(std::size_t numRows, std::size_t numTrees,
                              std::size_t most) {
  constexpr std::size_t rowsPerThread = 65536;
  const std::size_t worth = numTrees * (numRows + 32) / rowsPerThread;
  return std::max(std::min(worth, most), std::size_t(1));
}

/// Starts numWorkers threads, worker w running body(w), with SIGINT blocked
/// across the spawn so the workers inherit the block and a Ctrl-C reaches only
/// the calling thread, whose mask is restored before return. body is copied
/// into each thread, so it must capture only what outlives the caller's join.
/// A spawn that fails (std::system_error at the process thread limit) must not
/// unwind past a joinable std::thread, which is std::terminate: stopStarted
/// tells the workers already running to finish early, they are joined, and the
/// exception is rethrown on the caller's thread with workers left empty.
template <typename Body, typename StopStarted>
void spawnWorkers(std::vector<std::thread>& workers, std::size_t numWorkers,
                  const Body& body, StopStarted&& stopStarted) {
  workers.reserve(numWorkers);
#ifndef _WIN32
  sigset_t interruptSet, previousSet;
  sigemptyset(&interruptSet);
  sigaddset(&interruptSet, SIGINT);
  pthread_sigmask(SIG_BLOCK, &interruptSet, &previousSet);
#endif
  try {
    for (std::size_t w = 0; w < numWorkers; ++w) workers.emplace_back(body, w);
  } catch (...) {
#ifndef _WIN32
    pthread_sigmask(SIG_SETMASK, &previousSet, nullptr);
#endif
    stopStarted();
    for (std::thread& worker : workers) worker.join();
    workers.clear();
    throw;
  }
#ifndef _WIN32
  pthread_sigmask(SIG_SETMASK, &previousSet, nullptr);
#endif
}

/// Threads that share the pieces of one job after another with the thread that
/// hands them out, and sleep between jobs.
///
/// That thread takes pieces too, so a helper slow to wake holds nothing up: it
/// finds none left.
class WorkerPool {
public:
  /// Starts \p numHelpers threads. Throws, leaving none, where the system
  /// refuses one or the memory for it.
  explicit WorkerPool(std::size_t numHelpers) {
    spawnWorkers(helpers_, numHelpers, [this](std::size_t) { help(); },
                 [this]() { stop(); });
  }
  ~WorkerPool() {
    stop();
    for (std::thread& helper : helpers_) helper.join();
  }
  WorkerPool(const WorkerPool&) = delete;
  WorkerPool& operator=(const WorkerPool&) = delete;

  std::size_t numHelpers() const { return helpers_.size(); }

  /// Calls piece(k) once for each k below \p numPieces, on any of the threads,
  /// and returns when every call has. Allocates nothing. \p piece must not
  /// throw: that ends the process.
  template <typename Piece>
  void run(std::size_t numPieces, const Piece& piece) {
    std::unique_lock<std::mutex> lock(mutex_);
    piece_ = std::cref(piece);
    next_ = 0;
    numPieces_ = numPieces;
    pieceOrStop_.notify_all();
    takePieces(lock);
    allDone_.wait(lock, [this]() { return numRunning_ == 0; });
  }

private:
  /// Takes pieces until none is left to take, some perhaps still running on
  /// other threads. \p lock is held at the call and at the return, not while a
  /// piece runs.
  void takePieces(std::unique_lock<std::mutex>& lock) noexcept {
    while (next_ < numPieces_) {
      const std::size_t k = next_++;
      ++numRunning_;
      lock.unlock();
      piece_(k);
      lock.lock();
      if (--numRunning_ == 0) allDone_.notify_one();
    }
  }

  /// What a helper does until stop().
  void help() {
    std::unique_lock<std::mutex> lock(mutex_);
    while (true) {
      pieceOrStop_.wait(lock,
                        [this]() { return stopped_ || next_ < numPieces_; });
      if (stopped_) return;
      takePieces(lock);
    }
  }

  void stop() {
    {
      std::lock_guard<std::mutex> lock(mutex_);
      stopped_ = true;
    }
    pieceOrStop_.notify_all();
  }

  std::vector<std::thread> helpers_;
  /// Refers to run()'s argument. Read without the mutex by the taker of a
  /// piece, since run() writes it only when every piece is done.
  std::function<void(std::size_t)> piece_;
  std::mutex mutex_;  ///< Held to read or write what follows.
  std::condition_variable pieceOrStop_, allDone_;
  std::size_t next_ = 0, numPieces_ = 0;    ///< The next piece, and their end.
  std::size_t numRunning_ = 0;              ///< Pieces taken and not finished.
  bool stopped_ = false;
};

/// A pool kept from one job to the next, however long between them, so that
/// many small jobs start its threads once.
///
/// The threads are those of the process that started them. One forked from it
/// has the pool without them, and can neither free it, which waits for them,
/// nor have help from it. There it is let go as it is, its memory not given
/// back, and the next job starts another.
class KeptWorkerPool {
public:
  KeptWorkerPool() = default;
  ~KeptWorkerPool() { letGoIfForked(); }
  KeptWorkerPool(const KeptWorkerPool&) = delete;
  KeptWorkerPool& operator=(const KeptWorkerPool&) = delete;

  /// The pool at hand, or a new one in its place where it has not \p numHelpers
  /// helpers. Throws as WorkerPool's constructor does, and has none then.
  WorkerPool& withHelpers(std::size_t numHelpers) {
    letGoIfForked();
    if (!pool_ || pool_->numHelpers() != numHelpers) {
      pool_.reset();
      pool_ = std::make_unique<WorkerPool>(numHelpers);
      startedBy_ = thisProcess();
    }
    return *pool_;
  }

private:
  /// On Windows no process is forked from another, and one number does for all.
  static long thisProcess() {
#ifndef _WIN32
    return static_cast<long>(getpid());
#else
    return 0;
#endif
  }
  void letGoIfForked() {
    if (pool_ && startedBy_ != thisProcess())
      static_cast<void>(pool_.release());
  }

  std::unique_ptr<WorkerPool> pool_;
  long startedBy_ = 0;  ///< The process that made pool_, where there is one.
};

}  // namespace bartcore

#endif  // BARTCORE_WORKERS_HPP
