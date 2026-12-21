#include <nrgljubljana/solver_self_energy.hpp>
#include <Eigen/Dense>
#include <iostream>
#include <numbers>
#include <random>
#include <stdexcept>

namespace {
using namespace NRG::Workflow;
using Complex = std::complex<double>;
using Matrix = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

void check(bool condition, const char *what) {
  if (!condition) throw std::runtime_error(what);
}

void close(Complex value, Complex reference, double tol = 2.e-12) {
  if (!(std::abs(value-reference) <= tol)) {
    std::cerr << "computed " << value << ", reference " << reference << '\n';
    throw std::runtime_error("Self-energy disagreement");
  }
}

void rejects(auto f) {
  try { f(); } catch (const std::exception &) { return; }
  throw std::runtime_error("Accepted invalid input");
}

FdmMatrix flat(const Matrix &m) { return {m.data(), m.data()+m.size()}; }

void scalar() {
  // Half-filled atom with U=2. The only self-energy pole is the zero of G.
  const CorrelatorSpectrum atom{1, {1.}, {{1., {.3,.6,.6,1.2}}, {-1., {.5,0.,0.,0.}}, {1., {.2,.4,.4,.8}}}};
  const Complex z{.3,.25};
  for (const auto method : {Estimator::fg, Estimator::fg_right, Estimator::ifg}) {
    auto p = discrete_self_energy(atom, method);
    check(p.poles.size() == 1, "atom pole count");
    close(p.poles.front().energy, 0.);
    close(p.poles.front().weight[0], 1.);
    close(p.evaluate(z)[0], 1.+1./z);
    close(evaluate_self_energy(atom, z, method)[0], 1.+1./z);
  }
  const CorrelatorSpectrum independent{1, {0.}, {{-1., {1.,0.,0.,0.}}, {2., {0.,0.,0.,3.}}}};
  close(discrete_self_energy(independent).evaluate(z)[0], 3./(z-2.));
  for (double delta : {1., 1.e-10, std::nextafter(1., 2.)-1.}) {
    const CorrelatorSpectrum tiny{1, {0.}, {{1., {1.,0.,0.,0.}}, {1.+delta, {1.e-80,1.e-40,1.e-40,1.}}}};
    close(discrete_self_energy(tiny).evaluate(z)[0], 1./(z-(1.+delta)));
  }
  // The weak electron pole sits exactly at a zero of the background G.
  // G = z/(z^2-1) + g/z, F = sqrt(g)/z, I = 1/z.
  for (const double g : {1.e-12, 1.e-30, 1.e-60, 1.e-200}) {
    const auto f = std::sqrt(g);
    const CorrelatorSpectrum split{1, {f}, {{-1., {.5,0.,0.,0.}}, {0., {g,f,f,1.}}, {1., {.5,0.,0.,0.}}}};
    const auto p = discrete_self_energy(split);
    check(p.poles.size() == 2, "weak central pole lost a zero");
    for (std::size_t k = 0; k < 2; ++k) {
      close(p.poles[k].energy / f, (k ? 1. : -1.) / std::sqrt(1.+g));
      close(p.poles[k].weight[0], .5/(1.+g));
    }
    close(p.evaluate(z)[0], evaluate_self_energy(split,z)[0]);
  }
  auto weak = independent;
  weak.poles[1].weight[3] = 1.e-200;
  close(discrete_self_energy(weak).poles.at(0).weight[0] / 1.e-200, 1.);
  // Boltzmann tails can put the root displacement in the subnormal range.
  const double tail = 1.e-317;
  const CorrelatorSpectrum thermal{1, {0.}, {{0., {tail,std::sqrt(tail),std::sqrt(tail),1.}}, {.012, {1.,0.,0.,0.}}}};
  close(discrete_self_energy(thermal).evaluate(z)[0], evaluate_self_energy(thermal,z)[0]);
  // The background nearly cancels, but the zero is near the middle of
  // the gap. A quadratic step with the curvature held fixed oscillates.
  const double g = 1.050275625e-9;
  const CorrelatorSpectrum gap{1, {std::sqrt(g)}, {{-1., {.499,0.,0.,0.}}, {0., {g,std::sqrt(g),std::sqrt(g),1.}},
                                                  {1.e-6, {1.e-20,0.,0.,0.}}, {1., {.501,0.,0.,0.}}}};
  for (auto method : {Estimator::fg, Estimator::ifg}) {
    const auto p = discrete_self_energy(gap, method);
    check(p.poles.size() == 3, "missing interlacing zero");
    close(p.poles[1].energy/1.e-6, .525, 1.e-9);
    close(p.evaluate(z)[0], evaluate_self_energy(gap,z,method)[0]);
  }
  auto bad = atom;
  bad.poles[0].weight[1] = 0.;
  check(diagnose_spectrum(bad).max_nonhermiticity > .5, "missed asymmetry");
  rejects([&] { discrete_self_energy(bad); });
  check(evaluate_self_energy(bad,z,Estimator::fg) != evaluate_self_energy(bad,z,Estimator::fg_right), "mixed inputs identified");
  bad.poles[0].weight[2] = 0.;
  bad.poles[0].weight[3] = -1.;
  check(diagnose_spectrum(bad).negative_mass > 0., "missed negative residue");
  rejects([&] { discrete_self_energy(bad); });
  rejects([&] { discrete_self_energy({1, {0.}, {}}); });
  rejects([&] { discrete_self_energy({1, {0.}, {{1., {1.e-40,1.e-11,1.e-11,1.}}}}); });
  rejects([&] { discrete_self_energy({1, {0.}, {{1., {1.e-40,1.e-20,0.,1.}}}}); });
  rejects([&] { discrete_self_energy(atom, Estimator::ifg_im); });
  rejects([&] { discrete_self_energy(atom, Estimator::ifg_crossover); });
  rejects([&] { discrete_self_energy(atom).evaluate(0.); });

  // Equal electron densities with distinct Hartree shifts give the extra variance upon pooling.
  const CorrelatorSpectrum a{1, {0.}, {{1., {1.,0.,0.,0.}}}}, b{1, {2.}, {{1., {1.,2.,2.,4.}}}};
  SelfEnergyOptions options;
  options.order = ProcessingOrder::discrete_per_z;
  const auto separate = calculate_self_energy({a,b}, {}, options);
  check(separate.expansions.size() == 2, "lost twists");
  for (const auto &p : separate.expansions) check(p.poles.empty(), "spurious pole");
  options.order = ProcessingOrder::discrete_averaged;
  close(calculate_self_energy({a,b}, {}, options).expansions.at(0).evaluate(z)[0], 1.+1./(z-1.));
}

void weak_complex_pole() {
  // Both electrons have unit weight at energy 1. At zero energy only the
  // first orbital contributes, with electron and composite amplitudes f and a.
  const Complex a{.25,.5};
  Matrix background = Matrix::Zero(4,4);
  background.topLeftCorner(2,2).setIdentity();
  for (double g : {.25, 1.e-240, 1.e-317}) {
    const double f = std::sqrt(g), total = 1.+g;
    Matrix w = Matrix::Zero(4,4);
    w(0,0) = g;
    w(2,0) = f*a;
    w(0,2) = std::conj(w(2,0));
    w(2,2) = std::norm(a);
    const CorrelatorSpectrum s{2, FdmMatrix(4), {{0., flat(w)}, {1., flat(background)}}};
    for (auto method : {Estimator::ifg, Estimator::fg, Estimator::fg_right}) {
      const auto p = discrete_self_energy(s, method);
      check(p.poles.size() == 1, "weak complex pole count");
      close(p.poles[0].energy/g, 1./total);
      const auto residue = p.poles[0].weight[0];
      if (method == Estimator::ifg) close(residue, std::norm(a)/total);
      else close(residue/f, -(method == Estimator::fg ? a : std::conj(a))/(total*total));
    }
  }
}

void complex_broadening() {
  // F=0 and I=W/z with an imaginary off-diagonal residue. All four
  // orders must give H plus the same scalar retarded kernel times W.
  const Complex i{0., 1.};
  Matrix w = Matrix::Zero(4,4);
  w.topLeftCorner(2,2).setIdentity();
  w.bottomRightCorner(2,2) << 1., -i, i, 1.;
  const CorrelatorSpectrum s{2, {.1, .2*i, -.2*i, .3}, {{0., flat(w)}}};
  const std::vector<double> mesh{-1., -.4, -.1, .1, .4, 1.};
  SelfEnergyOptions opt;
  opt.broadening.kernel = NRG::Numerics::BroadeningKernel::gaussian;
  opt.broadening.alpha = .5;
  opt.broadening.temperature = .1;
  FdmMatrix reference;
  for (auto order : {ProcessingOrder::discrete_per_z, ProcessingOrder::discrete_averaged,
                     ProcessingOrder::continuous_per_z, ProcessingOrder::continuous_averaged}) {
    opt.order = order;
    const auto values = calculate_self_energy({s,s}, mesh, opt).values;
    if (reference.empty()) reference = values;
    for (std::size_t k = 0; k < mesh.size(); ++k) {
      const auto kernel = reference[4*k] - .1;
      close(kernel.imag(), -2*std::sqrt(std::numbers::pi)*std::exp(-4*mesh[k]*mesh[k]));
      close(values[4*k], .1 + kernel);
      close(values[4*k+1], .2*i - i*kernel);
      close(values[4*k+2], -.2*i + i*kernel);
      close(values[4*k+3], .3 + kernel);
    }
  }
}

void projection(int n) {
  // Independent dense projected resolvent, including coincident levels.
  std::mt19937 rng(7611+n);
  std::normal_distribution<double> normal;
  const int m = 7*n+2;
  Matrix factors(m, 2*n);
  for (int i = 0; i < factors.size(); ++i) factors.data()[i] = Complex{normal(rng),normal(rng)}/std::sqrt(2.*m);
  const Matrix q = factors.leftCols(n).householderQr().householderQ();
  factors.leftCols(n) = q.leftCols(n);
  const Matrix complement = q.rightCols(m-n);
  Eigen::VectorXd levels(m);
  for (int k = 0; k < m; ++k) levels[k] = (k < 3 ? 0. : k*0.13) - 0.57;
  const Matrix projected = complement.adjoint()*levels.asDiagonal()*complement;
  const Matrix amplitudes = complement.adjoint()*factors.rightCols(n);
  const Matrix h = 0.14*Matrix::Identity(n,n);
  for (int permutation = 0; permutation < 2; ++permutation) {
    Matrix basis = Matrix::Identity(n,n);
    if (permutation) basis = factors.topRightCorner(n,n).householderQr().householderQ();
    Matrix rotated = factors;
    rotated.leftCols(n) *= basis;
    rotated.rightCols(n) *= basis;
    CorrelatorSpectrum s{static_cast<unsigned>(n), flat(h), {}};
    for (int k = 0; k < m; ++k)
      s.poles.push_back({levels[k], flat(rotated.row(k).adjoint()*rotated.row(k))});
    for (auto method : {Estimator::ifg, Estimator::fg, Estimator::fg_right}) {
      const auto p = discrete_self_energy(s, method, 2);
      if (method == Estimator::ifg)
        for (const auto &pole : p.poles) {
          Matrix w = Eigen::Map<const Matrix>(pole.weight.data(), n, n);
          check((w-w.adjoint()).norm() < 1.e-12 && w.selfadjointView<Eigen::Lower>().eigenvalues().minCoeff() > -1.e-12,
                "noncausal matrix residue");
        }
      for (Complex z : {Complex{-.4,.1}, Complex{0.,.03}, Complex{.6,.19}, Complex{0.,15.}}) {
        const auto direct = evaluate_self_energy(s,z,method);
        const auto value = p.evaluate(z);
        for (std::size_t k = 0; k < value.size(); ++k) close(value[k], direct[k]);
        if (method == Estimator::ifg) {
          const Matrix lhs = z*Matrix::Identity(m-n,m-n)-projected;
          const auto reference = flat(h + basis.adjoint()*amplitudes.adjoint()*lhs.partialPivLu().solve(amplitudes)*basis);
          for (std::size_t k = 0; k < value.size(); ++k) close(value[k], reference[k]);
        }
      }
    }
  }
}
} // namespace

int main() {
  try {
    scalar();
    weak_complex_pole();
    complex_broadening();
    for (int n : {1,2,3}) projection(n);
  } catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
