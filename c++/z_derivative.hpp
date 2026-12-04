#ifndef NRG_Z_DERIVATIVE_HPP
#define NRG_Z_DERIVATIVE_HPP

#include <fstream>
#include <iomanip>
#include <map>
#include <vector>

#include "blas_gemm.hpp"
#include "matrix.hpp"
#include "read-input.hpp"
#include "z_stencil.hpp"

namespace NRG {

template<scalar S>
class ZDerivative {
  using Matrix = Matrix_traits<S>;
  using Coefficients = set_of_coef_tables<S>;
  using SectorMatrices = std::map<Invar, Matrix>;
  struct Shell {
    ShellEnergySlopes slopes;
    double offset = 0.0;
  };

  const Params &P;
  Coef<S> coefficients;
  SectorMatrices kept;
  std::vector<Shell> shells;

  static void expect(std::istream &in, const std::string &expected) {
    std::string token;
    if (!(in >> token) || token != expected) throw std::invalid_argument("dhdz.in: expected " + expected);
  }

  template<typename T>
  static T read(std::istream &in, const char *label) {
    T value{};
    if (!(in >> value)) throw std::invalid_argument(std::string("dhdz.in: invalid ") + label);
    if constexpr (std::is_same_v<T, double>)
      if (!std::isfinite(value)) throw std::invalid_argument(std::string("dhdz.in: nonfinite ") + label);
    return value;
  }

  void read_table(std::istream &in, Coefficients &table, const Coefficients &base) const {
    table.resize(P.channels);
    for (size_t ch = 0; ch < P.channels; ++ch) {
      const auto max = read<size_t>(in, "coefficient table length");
      if (ch >= base.nr_tabs() || max != base.max(ch)) throw std::invalid_argument("dhdz.in: coefficient table length mismatch");
      for (size_t n = 0; n <= max; ++n) table.set(n, ch, read<double>(in, "chain coefficient"));
    }
  }

  void assign_difference(Coefficients &table, const Coefficients &base, const Coefficients &a,
                         const Coefficients &b, const ZStencil &stencil) const {
    table.resize(P.channels);
    for (size_t ch = 0; ch < P.channels; ++ch)
      for (size_t n = 0; n <= base.max(ch); ++n) {
        const double derivative = stencil.derivative(std::real(base(n, ch)), std::real(a(n, ch)), std::real(b(n, ch)));
        if (!std::isfinite(derivative)) throw std::invalid_argument("dhdz.in: nonfinite reconstructed chain derivative");
        table.set(n, ch, derivative);
      }
  }

  void read_star_pair(std::istream &in, const Coef<S> &base) {
    if (P.tri != "cpp") throw std::invalid_argument("dhdz.in: neighboring stars require tri=cpp");
    const auto z1 = read<double>(in, "first neighboring z"), z2 = read<double>(in, "second neighboring z");
    const ZStencil stencil(P.z, z1, z2);
    Coef<S> first(P), second(P);
    for (auto *star : {&first, &second}) {
      read_table(in, star->ep, base.ep);
      read_table(in, star->em, base.em);
      read_table(in, star->u0p, base.u0p);
      read_table(in, star->u0m, base.u0m);
      star->xi.resize(P.channels);
      star->zeta.resize(P.channels);
      Tridiag<S>(*star, P.Nmax, P);
    }
    assign_difference(coefficients.xi, base.xi, first.xi, second.xi, stencil);
    assign_difference(coefficients.zeta, base.zeta, first.zeta, second.zeta, stencil);
  }

  static void check_normal(const Coef<S> &base) {
    for (const auto *table : {&base.delta, &base.kappa, &base.xiR, &base.zetaR})
      for (size_t ch = 0; ch < table->nr_tabs(); ++ch)
        for (size_t n = 0; n <= table->max(ch); ++n)
          if ((*table)(n, ch) != S{}) throw std::invalid_argument("Adaptive broadening requires normal scalar Wilson coefficients.");
  }

  void read_seed(std::istream &in, const DiagInfo<S> &seed) {
    expect(in, "seed");
    if (read<size_t>(in, "seed sector count") != seed.size()) throw std::invalid_argument("dhdz.in: seed sector count mismatch");
    auto &seed_shell = shells.at(P.first_iteration());
    auto &slopes = seed_shell.slopes;
    for (size_t i = 0; i < seed.size(); ++i) {
      const auto sector = read<Invar>(in, "seed sector");
      const auto dim = read<size_t>(in, "seed sector dimension");
      const auto eig = seed.find(sector);
      if (eig == seed.end() || dim != eig->second.getnrcomputed() || kept.contains(sector))
        throw std::invalid_argument("dhdz.in: unknown, repeated, or incorrectly sized seed sector " + sector.str());
      Matrix matrix(dim, dim);
      for (size_t r = 0; r < dim; ++r)
        for (size_t c = 0; c < dim; ++c) {
          const double re = read<double>(in, "seed derivative"), im = read<double>(in, "seed derivative");
          if constexpr (is_complex<S>::value) matrix(r,c) = S(re, im);
          else {
            if (im != 0.0) throw std::invalid_argument("dhdz.in: imaginary derivative in a real seed");
            matrix(r,c) = re;
          }
        }
      if (!matrix.isApprox(matrix.adjoint(), 1e-10)) throw std::invalid_argument("dhdz.in: non-Hermitian seed derivative");
      auto &values = slopes[sector];
      for (size_t state = 0; state < dim; ++state) values.push_back(std::real(matrix(state,state)));
      kept.emplace(sector, std::move(matrix));
    }
    center(seed_shell, 0.0, kept);
  }

  static void center(Shell &shell, double inherited_offset, SectorMatrices &matrices) {
    const auto common = shell.slopes.begin()->second.front();
    shell.offset = inherited_offset + common;
    for (auto &[sector, slopes] : shell.slopes)
      for (auto &value : slopes) value -= common;
    for (auto &[sector, matrix] : matrices) matrix.diagonal().array() -= S(common);
  }

 public:
  ZDerivative(const Params &params, const InputData<S> &input) : P(params), coefficients(P), shells(P.Nmax + 1) {
    std::ifstream in("dhdz.in");
    if (!in)
      throw std::runtime_error("Adaptive broadening requires dhdz.in. Generate it with nrginit++, nrginit, or instantiate, or supply derivatives.");
    expect(in, "NRGLJUBLJANA-DHDZ");
    const auto &matrix = input.coef.matrix_chain;
    expect(in, matrix ? "2" : "1");
    const auto fingerprint = read<uint64_t>(in, "data fingerprint");
    if (matrix && read<uint64_t>(in, "matrix chain fingerprint") != checkpoint_file_fingerprint(P.chain_file.value()))
      throw std::invalid_argument("dhdz.in: matrix derivative input does not match chain_file");
    const auto z = read<double>(in, "z"), lambda = read<double>(in, "Lambda"), band = read<double>(in, "bandrescale");
    expect(in, P.symtype.value());
    const auto channels = read<size_t>(in, "channel count");
    const auto seed_site = matrix ? read<size_t>(in, "seed site") : 0;
    const auto last = read<unsigned>(in, "last chain site");
    const auto equal = [](double a, double b) { return std::abs(a - b) <= 1e-13 * std::max(std::abs(a), std::abs(b)); };
    if (fingerprint != checkpoint_file_fingerprint("data") || !equal(z, P.z) || !equal(lambda, P.Lambda) ||
        !equal(band, P.bandrescale) || channels != P.channels || seed_site != P.Ninit.value())
      throw std::invalid_argument("dhdz.in: derivative input does not match data or the chain parameters");
    if (matrix) {
      const auto final_site = P.Nmax / (P.substeps ? P.channels : std::size_t{1});
      if (last < final_site || last > matrix->header.last)
        throw std::invalid_argument("dhdz.in: matrix derivative coverage does not match the requested chain length");
      read_seed(in, input.diag);
      expect(in, "matrix");
      std::string remainder;
      std::getline(in, remainder);
      if (remainder.find_first_not_of(" \t\r") != std::string::npos)
        throw std::invalid_argument("dhdz.in: unexpected data after matrix marker");
      auto header = matrix->header;
      header.last = last;
      coefficients.matrix_chain = MatrixChain::read_derivative(in, header, P.symtype.value(), P.channels, P.spin,
                                                               seed_site, P.substeps, is_complex<S>::value);
      return;
    }
    if (last != P.Nmax)
      throw std::invalid_argument("dhdz.in: derivative input does not match data or the chain parameters");
    check_normal(input.coef);
    read_seed(in, input.diag);
    const auto mode = read<std::string>(in, "coefficient format");
    if (mode == "chain") {
      read_table(in, coefficients.xi, input.coef.xi);
      read_table(in, coefficients.zeta, input.coef.zeta);
    } else if (mode == "stars") {
      read_star_pair(in, input.coef);
    } else {
      throw std::invalid_argument("dhdz.in: expected chain or stars");
    }
    if (in >> std::ws && in.peek() != std::char_traits<char>::eof()) throw std::invalid_argument("dhdz.in: unexpected trailing data");
    coefficients.delta = input.coef.delta;
    coefficients.kappa = input.coef.kappa;
    validate_equal_bath_chains(coefficients, P);
  }

  void propagate(const Step &step, const Opch<S> &opch, const SubspaceStructure &subspaces,
                 const Symmetry<S> &symmetry, const DiagInfo<S> &diag) {
    auto &shell = shells.at(step.ndx() + 1);
    SectorMatrices next;
    for (const auto &[sector, eig] : diag) {
      const auto &layout = subspaces.at(sector);
      const auto dim = eig.getdim(), states = eig.getnrcomputed();
      Matrix upper = zero_matrix<S>(dim);
      symmetry.make_matrix(upper, step, layout, sector, layout.ancestor_labels(), opch, coefficients);
      upper *= step.scale();
      for (size_t i = 0; i < layout.combs(); ++i) {
        const auto n = layout.rmax(i);
        if (n != 0) upper.block(layout.offset(i), layout.offset(i), n, n) += kept.at(layout.ancestor(i));
      }
      const Matrix derivative = upper.template selfadjointView<::Eigen::Upper>();
      Matrix reconstructed;
      if (!eig.vectors.available()) reconstructed = eig.U.reconstruct(states, dim);
      const auto &vectors = eig.vectors.available() ? eig.vectors.get() : reconstructed;
      Matrix product(states, dim);
      gemm_nn<S>(S(1), vectors, derivative, S(0), product);
      auto &slopes = shell.slopes[sector];
      slopes.reserve(states);
      for (size_t i = 0; i < states; ++i) {
        const auto slope = std::real(vectors.row(i).dot(product.row(i)));
        if (!std::isfinite(slope)) throw std::runtime_error("Nonfinite shell energy derivative");
        slopes.push_back(slope);
      }
      const auto count = eig.getnrkept();
      if (!step.last() && count != 0) {
        Matrix block(count, count);
        gemm_nh<S>(S(1), product.topRows(count), vectors.topRows(count), S(0), block);
        next.emplace(sector, std::move(block));
      }
    }
    center(shell, shells.at(step.ndx()).offset, next);
    kept = std::move(next);
  }

  [[nodiscard]] const ShellEnergySlopes &slopes(size_t iteration) const { return shells.at(iteration + 1).slopes; }

  void save() const {
    auto out = safe_open("dhdz-states.dat");
    out << "# shell sector state dE_dz\n" << std::setprecision(17);
    for (size_t n = P.first_iteration(); n < shells.size(); ++n) {
      const auto &shell = shells[n];
      for (const auto &[sector, values] : shell.slopes)
        for (size_t i = 0; i < values.size(); ++i)
          out << n << ' ' << std::quoted(sector.name()) << ' ' << i << ' ' << values[i] + shell.offset << '\n';
    }
    out.close();
    if (!out) throw std::runtime_error("Cannot finish writing dhdz-states.dat");
  }
};

} // namespace NRG

#endif
