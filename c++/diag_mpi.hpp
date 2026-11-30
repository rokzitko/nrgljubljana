#ifndef _diag_mpi_hpp_
#define _diag_mpi_hpp_

#include <cstddef>
#include <iostream>
#include <list>
#include <deque>
#include <algorithm>
#include <numeric>
#include <utility>
#include <vector>

#ifdef OMPI_SKIP_MPICXX // workaround to avoid warnings for for redefinition in mpi/environment.hpp
 #undef OMPI_SKIP_MPICXX
#endif
#include <boost/mpi/environment.hpp>
#include <boost/mpi/communicator.hpp>
#include <boost/mpi/collectives.hpp> // broadcast

#include "traits.hpp"
#include "invar.hpp"
#include "step.hpp"
#include "operators.hpp"
#include "symmetry.hpp"
#include "params.hpp"
#include "diag.hpp"
#include "misc.hpp"
#include "core.hpp"
#include "diagengine.hpp"
#include "subspaces.hpp"

namespace NRG {

enum TAG : int { TAG_EXIT = 1, TAG_DIAG, TAG_SYNC, TAG_INVAR, TAG_MATRIX, TAG_MATRIX_PART, TAG_MATRIX_SIZE, TAG_VEC };

// A matrix is sent as its contiguous row-major storage, in messages of at most max_message_bytes (MPI counts are int,
// and some implementations limit a message to 2 GB): pairs (offset, count) of elements.
inline constexpr size_t max_message_bytes = size_t(1) << 30;
template <scalar S> std::vector<std::pair<size_t, size_t>> matrix_chunks_for(const size_t total) {
  const size_t per_message = std::max<size_t>(1, max_message_bytes / sizeof(S));
  std::vector<std::pair<size_t, size_t>> chunks;
  for (size_t offset = 0; offset < total; offset += per_message) chunks.emplace_back(offset, std::min(per_message, total - offset));
  return chunks;
}

template <scalar S>
class DiagMPI : public DiagEngine<S>{
 private:
   boost::mpi::environment &mpienv;
   boost::mpi::communicator &mpiw;

 public:
    DiagMPI(boost::mpi::environment &mpienv_, boost::mpi::communicator &mpiw_) : mpienv(mpienv_), mpiw(mpiw_) {}
    int nodes() const override { return mpiw.size(); }
    ~DiagMPI() {
      if (mpiw.rank() != 0) return;
      for (auto i = 1; i < mpiw.size(); i++) mpiw.send(i, TAG_EXIT, 0); // notify slaves we are done
    }
   void send_params(const DiagParams &DP) {
     mpilog("Sending diag parameters: diag=" << DP.diag << " diagratio=" << DP.diagratio);
     for (auto i = 1; i < mpiw.size(); i++) mpiw.send(i, TAG_SYNC, 0);
     auto DPcopy = DP;
     boost::mpi::broadcast(mpiw, DPcopy, 0);
   }
    DiagParams receive_params() {
      DiagParams DP;
      boost::mpi::broadcast(mpiw, DP, 0);
      mpilog("Received diag parameters: diag=" << DP.diag << " diagratio=" << DP.diagratio);
      validate_cuda_diagonalisation_request(DP.diag);
      return DP;
    }
   void send_matrix(const int dest, const EigenMatrix<S> &m) {
     mpilog("send_matrix() caled, dest=" << dest);
     const size_t size1 = NRG::size1(m);
     mpiw.send(dest, TAG_MATRIX_SIZE, size1);
     const size_t size2 = NRG::size2(m);
     mpiw.send(dest, TAG_MATRIX_SIZE, size2);
     mpilog("Sending matrix of size " << size1 << " x " << size2 << " to " << dest);
     const auto *ptr = m.data();
     for (const auto &[offset, count] : matrix_chunks_for<S>(size1 * size2))
       mpiw.send(dest, TAG_MATRIX_PART, ptr + offset, static_cast<int>(count));
   }
   auto receive_matrix(const int source) {
     mpilog("receive_matrix() called, source=" << source);
     size_t size1;
     mpiw.recv(source, TAG_MATRIX_SIZE, size1);
     size_t size2;
     mpiw.recv(source, TAG_MATRIX_SIZE, size2);
     mpilog("Receiving matrix of size " << size1 << " x " << size2 << " from " << source);
     EigenMatrix<S> m(size1, size2);
     auto *ptr = m.data();
     for (const auto &[offset, count] : matrix_chunks_for<S>(size1 * size2))
       mpiw.recv(source, TAG_MATRIX_PART, ptr + offset, static_cast<int>(count));
     return m;
   }
   void send_raweigen(const int dest, const RawEigen<S> &eig) {
     mpilog("Sending eigen from " << mpiw.rank() << " to " << dest);
     mpiw.send(dest, TAG_VEC, eig.val);
     send_matrix(dest, eig.vec);
   }
   auto receive_raweigen(const int source) {
     mpilog("Receiving eigen from " << source << " on " << mpiw.rank());
     RawEigen<S> eig;
     mpiw.recv(source, TAG_VEC, eig.val);
     eig.vec = receive_matrix(source);
     return eig;
   } 
   // Read results from a slave process.
   std::pair<Invar, RawEigen<S>> read_from(const int source) {
     mpilog("Reading results from " << source);
     const auto eig = receive_raweigen(source);
     Invar Irecv;
     mpiw.recv(source, TAG_INVAR, Irecv);
     mpilog("Received results for subspace " << Irecv << " [nr=" << eig.getnrcomputed() << ", dim=" << eig.getdim() << "]");
     return {Irecv, eig};
   }
   auto myrank() { return mpiw.rank(); }
   // Handle a diagonalisation request
   void slave_diag(const int master, const DiagParams &DP) {
     // 1. receive the matrix and the subspace identification
     mpilog("slave_diag() called, master=" << master);
     Invar I;
     mpiw.recv(master, TAG_INVAR, I);
     mpilog("Received I=" << I);
     auto m = receive_matrix(master);
     // 2. preform the diagonalisation
     const auto eig = diagonalise(m, DP, myrank(), DP.minimum(I));
     // 3. send back the results
     send_raweigen(master, eig);
     mpiw.send(master, TAG_INVAR, I);
   }
   DiagInfo<S> diagonalisations(const Step &step, const Opch<S> &opch, const Coef<S> &coef, const DiagInfo<S> &diagprev, const Output<S> &output,
                                const std::vector<Invar> &tasks, const SubspaceStructure &structure, const DiagParams &DP,
                                const Symmetry<S> &Sym, const Params &P) override {
       DiagInfo<S> diagnew;
       send_params(DP);                                         // Synchronise parameters
      const auto tasks_by_size = tasks_descending_by_subspace_dimension(tasks, structure);
       std::list<std::pair<size_t, Invar>> tasks_todo(tasks_by_size.begin(), tasks_by_size.end());
       std::list<Invar> tasks_done;
       std::deque<int> nodes_available(mpiw.size());            // Available nodes including the master, which is always at the head of the deque
       std::iota(nodes_available.begin(), nodes_available.end(), 0);
       nrglog('M', "nrtasks=" << tasks_todo.size() << " nrnodes=" << nodes_available.size());
       while (!tasks_todo.empty()) {
         my_assert(!nodes_available.empty());
         // i is the node to which the next job will be scheduled. (If a single task is left undone, do it on the master
         // node to avoid the unnecessary network copying.)
         const auto i = tasks_todo.size() != 1 ? get_back(nodes_available) : 0;
         // Master handles short jobs locally; workers receive long jobs first.
         const auto [dim, I] = i == 0 ? get_back(tasks_todo) : get_front(tasks_todo);
        auto h = hamiltonian(step, I, opch, coef, diagprev, output, structure.at(I), Sym, P);
         nrglog('M', "Scheduler: job " << I << " (dim=" << dim << ")" << " on node " << i);
         if (i == 0) {
           // On master, diagonalize immediately.
           auto e = diagonalise(h, DP, myrank(), DP.minimum(I));
           diagnew[I] = Eigen<S>(std::move(e), step);
           tasks_done.push_back(I);
           nodes_available.push_back(0);
         } else {
           mpiw.send(i, TAG_DIAG, 0);
           mpiw.send(i, TAG_INVAR, I);
           send_matrix(i, h);
         }
         // Check for terminated jobs
         while (auto status = mpiw.iprobe(boost::mpi::any_source, TAG_VEC)) {
           nrglog('M', "Receiveing results from " << status->source());
           auto [Irecv, eig] = read_from(status->source());
           diagnew[Irecv] = Eigen<S>(std::move(eig), step);
           tasks_done.push_back(Irecv);
           // The node is now available for new tasks!
           nodes_available.push_back(status->source());
         }
       }
       // Keep reading results sent from the slave processes until all tasks have been completed.
       while (tasks_done.size() != tasks.size()) {
         const auto status = mpiw.probe(boost::mpi::any_source, TAG_VEC);
         auto [Irecv, eig]  = read_from(status.source());
         diagnew[Irecv] = Eigen<S>(std::move(eig), step);
         tasks_done.push_back(Irecv);
       }
       return diagnew;
   }
};

} // namespace

#endif
