#ifndef BARTCORE_WORKERS_HPP
#define BARTCORE_WORKERS_HPP

#include <condition_variable>
#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#ifndef _WIN32
#include <csignal>  // block SIGINT in worker threads
#endif
#include <thread>
#include <vector>

/// \file
/// The threads the engine starts. None of them calls into R, and none outlives
/// the call that started it, so a process forked between two calls is whole.

namespace bartcore {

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
/// hands them out.
///
/// That thread takes pieces too, so a helper slow to wake holds nothing up: it
/// finds none left.
class WorkerPool {
public:
  /// Starts \p numHelpers threads. Where the system refuses one, or the memory
  /// for it, there are none, and run() does every piece on its caller's thread.
  explicit WorkerPool(std::size_t numHelpers) {
    try {
      spawnWorkers(helpers_, numHelpers, [this](std::size_t) { help(); },
                   [this]() { stop(); });
    } catch (const std::exception&) {
      // helpers_ is empty: spawnWorkers has joined the ones it started
    }
  }
  ~WorkerPool() {
    stop();
    for (std::thread& helper : helpers_) helper.join();
  }
  WorkerPool(const WorkerPool&) = delete;
  WorkerPool& operator=(const WorkerPool&) = delete;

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

}  // namespace bartcore

#endif  // BARTCORE_WORKERS_HPP
