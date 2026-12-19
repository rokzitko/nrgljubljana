#ifndef NRG_FDM_SQRT_HPP
#define NRG_FDM_SQRT_HPP

#include "traits.hpp"

namespace NRG::detail {

// Principal Hermitian root in the kept energy basis. A Cholesky factor would
// give the same total weight, but a different distribution over energies.
template<scalar S> EigenMatrix<S> fdm_density_root(const EigenMatrix<S> &);

} // namespace NRG::detail

#endif
