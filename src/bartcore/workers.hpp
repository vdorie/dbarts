#ifndef BARTCORE_WORKERS_HPP
#define BARTCORE_WORKERS_HPP

#include <algorithm>
#include <chrono>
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
/// So many take several times as long as waking a thread, or starting one. A
/// tree costs as much before its first row as some 32 rows do, hence the 32. No
/// result depends on the answer.
inline std::size_t threadsFor(std::size_t numRows, std::size_t numTrees,
                              std::size_t most) {
  constexpr std::size_t rowsPerThread = 65536;
  const std::size_t worth = numTrees * (numRows + 32) / rowsPerThread;
  return std::max(std::min(worth, most), std::size_t(1));
}

/// One of the parts a range is cut into: from \p begin up to \p end.
struct Part {
  std::size_t begin, end;
};

/// Part \p k of the \p numParts that [0, \p size) is cut into, in order, no two
/// of them differing by more than one in length.
inline Part partOf(std::size_t size, std::size_t k, std::size_t numParts) {
  return {k * size / numParts, (k + 1) * size / numParts};
}

/// How long the thread that hands out a job goes without the work only it may
/// do, such as asking whether the user wants it stopped.
constexpr std::chrono::milliseconds hostPollInterval(100);

/// Threads that share the pieces of one job after another with the thread that
/// hands them out, and sleep between jobs.
///
/// That thread takes pieces too, so a helper slow to wake holds nothing up: it
/// finds none left. Nor may it only wait, with a helper more in its place: it
/// still holds its core when it wakes them, and with one for each core two are
/// put on the same core.
class WorkerPool {
public:
  /// Starts \p numHelpers threads. Throws, leaving none, where the system
  /// refuses one or the memory for it.
  ///
  /// SIGINT is blocked while they start, so that they inherit the block and a
  /// Ctrl-C reaches only the calling thread: a helper running R's handler could
  /// longjmp across threads. (On Windows R's console Ctrl-C already runs on the
  /// main thread.)
  explicit WorkerPool(std::size_t numHelpers) {
    helpers_.reserve(numHelpers);
#ifndef _WIN32
    sigset_t interruptSet, previousSet;
    sigemptyset(&interruptSet);
    sigaddset(&interruptSet, SIGINT);
    pthread_sigmask(SIG_BLOCK, &interruptSet, &previousSet);
#endif
    std::exception_ptr refusal;
    try {
      while (helpers_.size() < numHelpers)
        helpers_.emplace_back([this]() { help(); });
    } catch (...) {
      refusal = std::current_exception();
    }
#ifndef _WIN32
    pthread_sigmask(SIG_SETMASK, &previousSet, nullptr);
#endif
    if (refusal) {
      // a std::thread that is destroyed unjoined ends the process
      stop();
      std::rethrow_exception(refusal);
    }
  }
  ~WorkerPool() { stop(); }
  WorkerPool(const WorkerPool&) = delete;
  WorkerPool& operator=(const WorkerPool&) = delete;

  std::size_t numHelpers() const { return helpers_.size(); }

  /// Calls piece(k) once for each k below \p numPieces, on any of the threads,
  /// and returns when every call has. Allocates nothing. \p piece must not
  /// throw: that ends the process.
  template <typename Piece>
  void run(std::size_t numPieces, const Piece& piece) {
    run(numPieces, piece, []() {});
  }

  /// As above, for a caller with work that only it may do: once no piece is
  /// left to take, it calls whileWaiting() every hostPollInterval until all are
  /// done. The last piece to end wakes it, so the call returns then. Nor may
  /// \p whileWaiting throw.
  template <typename Piece, typename WhileWaiting>
  void run(std::size_t numPieces, const Piece& piece,
           const WhileWaiting& whileWaiting) noexcept {
    std::unique_lock<std::mutex> lock(mutex_);
    piece_ = std::cref(piece);
    next_ = 0;
    numPieces_ = numPieces;
    pieceOrStop_.notify_all();
    takePieces(lock);
    while (!allDone_.wait_for(lock, hostPollInterval,
                              [this]() { return numRunning_ == 0; })) {
      lock.unlock();
      whileWaiting();
      lock.lock();
    }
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

  /// Ends the helpers, each once its piece is done.
  void stop() {
    {
      std::lock_guard<std::mutex> lock(mutex_);
      stopped_ = true;
    }
    pieceOrStop_.notify_all();
    for (std::thread& helper : helpers_) helper.join();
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
  /// helpers. Where the system refuses a thread, or the memory for it, a pool
  /// of none, whose caller does every piece; the next job asks again.
  WorkerPool& withHelpers(std::size_t numHelpers) {
    letGoIfForked();
    if (!pool_ || pool_->numHelpers() != numHelpers) {
      pool_.reset();
      try {
        pool_ = std::make_unique<WorkerPool>(numHelpers);
      } catch (const std::exception&) {
        return callerAlone_;
      }
      startedBy_ = thisProcess();
    }
    return *pool_;
  }

  /// The pool at hand where it has \p numHelpers helpers or more, and null
  /// where there is none or it has fewer. Starts nothing and ends nothing.
  WorkerPool* atHand(std::size_t numHelpers) {
    letGoIfForked();
    return pool_ && pool_->numHelpers() >= numHelpers ? pool_.get() : nullptr;
  }

  /// Ends the pool's threads and returns how many there were; withHelpers()
  /// starts others.
  std::size_t release() {
    letGoIfForked();
    const std::size_t numReleased = pool_ ? pool_->numHelpers() : 0;
    pool_.reset();
    return numReleased;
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
  WorkerPool callerAlone_{0};  ///< What a refusal leaves.
  long startedBy_ = 0;  ///< The process that made pool_, where there is one.
};

}  // namespace bartcore

#endif  // BARTCORE_WORKERS_HPP
