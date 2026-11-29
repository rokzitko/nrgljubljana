#ifndef _mult_backend_hpp_
#define _mult_backend_hpp_

namespace NRG {

// Matrix-multiplication backend selected by the 'mult' parameter (Params::mult_backend()).
enum class MultBackend { blas, cuda };

} // namespace NRG

#endif
