// Task parallelism over independent units of work (subspaces, operators, spectra).

#ifndef _tasks_hpp_
#define _tasks_hpp_

#include <cstddef>
#include <exception>

#include "openmp.hpp"

namespace NRG {

// Limits BLAS/LAPACK (MKL or OpenBLAS) to one thread while it exists and restores the previous number of threads, so
// that application threads do not each start a team of BLAS threads. Other BLAS libraries are left unchanged.
class BlasSingleThread {
 private:
   int previous = 0;
 public:
   BlasSingleThread() {
     previous = detail::blas_thread_count();
     if (previous > 1) set(1);
   }
   ~BlasSingleThread() {
     if (previous > 1) set(previous);
   }
   BlasSingleThread(const BlasSingleThread &) = delete;
   BlasSingleThread &operator=(const BlasSingleThread &) = delete;
   static void set(const int n) {
     if (const auto f = detail::symbol_as<void (*)(int)>("MKL_Set_Num_Threads")) { f(n); return; }
     if (const auto f = detail::symbol_as<void (*)(int)>("mkl_set_num_threads")) { f(n); return; }
     if (const auto f = detail::symbol_as<void (*)(int)>("openblas_set_num_threads")) f(n);
   }
};

// Run f(0), ..., f(n-1). Each call must only write to data that no other call accesses. With application OpenMP
// (NRGLJUBLJANA_ENABLE_APP_OPENMP) and threads > 1, the calls run on 'threads' OpenMP threads with single-threaded
// BLAS; otherwise they run in order. Each unit of work is computed by one thread, so the results do not depend on
// the number of threads. The first exception thrown by a call is rethrown after the loop.
template<typename F> void parallel_tasks(const size_t n, [[maybe_unused]] const size_t threads, F &&f) {
#if NRG_ENABLE_APP_OPENMP
  if (threads > 1 && n > 1) {
    const BlasSingleThread blas_guard;
    std::exception_ptr error;
#pragma omp parallel for schedule(dynamic) num_threads(static_cast<int>(threads))
    for (long i = 0; i < static_cast<long>(n); i++) {
      try {
        f(static_cast<size_t>(i));
      } catch (...) {
#pragma omp critical(nrgljubljana_task_error)
        if (!error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
    return;
  }
#endif
  for (size_t i = 0; i < n; i++) f(i);
}

} // namespace NRG

#endif
