#ifndef NRG_SP2K_IMPURITY_HPP
#define NRG_SP2K_IMPURITY_HPP

#include "symplectic.hpp"

#include <Eigen/Core>
#include <complex>
#include <iosfwd>
#include <map>
#include <string>
#include <vector>

namespace NRG {
class Params;

namespace SP2K {

using Symplectic::Weight;
using Matrix = ::Eigen::MatrixXcd;

// Spin labels are doubled. Weight holds orthogonal coordinates, not Dynkin labels.
// The rows of h are the ordered copies of this irrep, not magnetic substates.
struct Sector {
  int spin;
  Weight weight;
  int parity; // +1 even, -1 odd
  Matrix h;
};

struct Transition {
  size_t bra, ket; // sector indices (primitive degrees for site tensors)
  int copy;        // embedding of bra in ket x tensor
  auto operator<=>(const Transition &) const = default;
};

struct Tensor {
  int spin = 0;
  Weight weight;
  int parity;
  std::map<Transition, Matrix> blocks;
  int component = spin%2; // doubled q for output in SP2KSZ
};

struct Exchange {
  std::string name; // impurity vector, or empty for the total spin generator
  double jz, jperp;
};

struct Contraction {
  std::string impurity, site;
  std::complex<double> coefficient; // coefficient of sum_q A_q B_q^dagger, plus Hermitian conjugate
};

struct TensorProduct {
  std::string name, left, right;
  int spin;
  Weight weight;
  int copy; // embedding of weight in left x right
  std::complex<double> coefficient;
};

struct SP2KImpurity {
  size_t channels = 0;
  std::vector<Sector> sectors;
  std::map<std::string, Tensor> tensors, site_tensors;
  std::vector<Exchange> exchange;
  double symplectic_exchange = 0.;
  double field = 0., anisotropy = 0., quartic = 0.;
  std::vector<Contraction> contractions;
  std::vector<TensorProduct> products; // ordered products on the complete site-zero seed
};

double spin_casimir(int spin);
double sp_casimir(const Weight &weight, int rank);
SP2KImpurity fundamental_kondo(int channels, double jsp);
SP2KImpurity anderson_hund(int channels, double jh, double hybridization);
void validate(const SP2KImpurity &model, bool axial, bool complex_data);
class SP2KSeedBuilder {
 public:
  explicit SP2KSeedBuilder(const SP2KImpurity &impurity) : model(impurity) {}
  void write(std::ostream &out, Params &P, size_t nmax, bool complex_data) const;

 private:
  const SP2KImpurity &model;
};

} // namespace SP2K
} // namespace NRG
#endif
