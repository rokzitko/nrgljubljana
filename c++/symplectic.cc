#include "symplectic.hpp"

#include <Eigen/Core>
#include <Eigen/QR>
#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <bit>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>
#include <mutex>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace NRG::Symplectic {
namespace {

using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;
using Index = Eigen::Index;
using RowMajor = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

Weight shifted(Weight a, const Weight &b, const int sign = 1) {
  for (int i = 0; i < max_rank; ++i) a[i] += sign * b[i];
  return a;
}

class RootSystem {
 public:
  explicit RootSystem(const int rank) : rank(rank) {
    if (rank < 1 || rank > max_rank) throw std::invalid_argument("Symplectic rank must be between 1 and " + std::to_string(max_rank));
    for (int i = 0; i < rank; ++i) {
      rho[i] = rank - i;
      roots[i][i] = i + 1 == rank ? 2 : 1;
      if (i + 1 < rank) roots[i][i+1] = -1;
    }
    for (int a = 0; a <= rank; ++a) {
      for (unsigned bits = 0; bits < (1U << (2*rank)); ++bits) {
        const int n = std::popcount(bits);
        if (n != a && n != a-2) continue;
        Weight w{};
        for (int i = 0; i < rank; ++i)
          w[i] = int((bits >> i) & 1U) - int((bits >> (i+rank)) & 1U);
        weights[a][w] += n == a ? 1 : -1;
      }
      std::erase_if(weights[a], [](const auto &entry) { return entry.second == 0; });
    }
  }

  const int rank;
  Weight rho{};
  std::array<Weight, max_rank> roots{};
  std::array<Product, max_rank+1> weights;

  int coroot(const Weight &w, const int i) const {
    return i + 1 == rank ? w[i] : w[i] - w[i+1];
  }

  // Membership in the positive simple-root lattice.
  bool below(const Weight &w, const Weight &high) const {
    int sum = 0;
    for (int i = 0; i < rank; ++i) {
      sum += high[i] - w[i];
      if (sum < 0) return false;
    }
    return sum % 2 == 0;
  }

  static Weight dominant(Weight w) {
    for (auto &x : w) x = std::abs(x);
    std::sort(w.begin(), w.end(), std::greater<int>{});
    return w;
  }

  Product fuse(const Weight &high, const Product &other) const {
    std::map<Weight, std::int64_t> counts;
    for (const auto &[w, count] : other) {
      auto candidate = shifted(shifted(high, rho), w);
      int sign = 1;
      bool singular = false;
      for (int i = 0; i < rank; ++i) {
        if (candidate[i] == 0) singular = true;
        if (candidate[i] < 0) {
          sign = -sign;
          candidate[i] = -candidate[i];
        }
      }
      for (int i = 0; i < rank; ++i)
        for (int j = i+1; j < rank; ++j) {
          if (candidate[j] == candidate[i]) singular = true;
          if (candidate[j] > candidate[i]) {
            std::swap(candidate[i], candidate[j]);
            sign = -sign;
          }
        }
      if (!singular) counts[shifted(candidate, rho, -1)] += sign*count;
    }
    Product product;
    for (const auto &[w,count] : counts) {
      if (count < 0 || count > std::numeric_limits<int>::max()) throw std::overflow_error("Invalid symplectic fusion multiplicity");
      if (count) product.emplace(w,int(count));
    }
    return product;
  }

  size_t dimension(const Weight &high) const {
    using boost::multiprecision::cpp_int;
    cpp_int numerator = 1;
    cpp_int denominator = 1;
    const auto x = shifted(high, rho);
    for (int i = 0; i < rank; ++i) {
      numerator *= x[i];
      denominator *= rho[i];
      for (int j = i+1; j < rank; ++j) {
        numerator *= cpp_int(x[i]-x[j]) * (x[i]+x[j]);
        denominator *= (rho[i]-rho[j]) * (rho[i]+rho[j]);
      }
    }
    const cpp_int dim = numerator / denominator;
    if (dim <= 0 || dim > std::numeric_limits<size_t>::max())
      throw std::overflow_error("Symplectic irrep dimension exceeds the state count range");
    return dim.convert_to<size_t>();
  }
};

struct WeightSpace {
  Index dim = 0;
  // lower[i] maps from w + alpha_i to w.
  std::array<Matrix, max_rank> lower;
  std::vector<std::pair<int, Index>> pivots;
};

class Module {
 public:
  Module(const RootSystem &roots, const Weight &high) : roots(roots), high(high) { spaces[high].dim = 1; }
  const RootSystem &roots;
  const Weight high;

  // Only the operator's weight diagram is needed, never the full ancestor.
  Product character() {
    Product result{{high,1}};
    std::vector<Weight> queue{high};
    for (size_t j = 0; j < queue.size(); ++j)
      for (int i = 0; i < roots.rank; ++i) {
        const auto w = shifted(queue[j],roots.roots[i],-1);
        if (result.contains(w)) continue;
        const auto count = multiplicity(RootSystem::dominant(w));
        if (count > std::numeric_limits<int>::max()) throw std::overflow_error("Symplectic weight multiplicity exceeds label range");
        if (count) {
          result.emplace(w,int(count));
          queue.push_back(w);
        }
      }
    return result;
  }

  const WeightSpace &space(const Weight &w) {
    if (const auto it = spaces.find(w); it != spaces.end()) return it->second;
    const Index rank = multiplicity(RootSystem::dominant(w));
    if (!rank) return empty;
    std::array<const WeightSpace *, max_rank> above{};
    std::array<Index, max_rank+1> offsets{};
    for (int i = 0; i < roots.rank; ++i) {
      above[i] = &space(shifted(w, roots.roots[i]));
      offsets[i+1] = offsets[i] + above[i]->dim;
    }
    // F_i applied to the spaces above spans w. Its Gram matrix follows from
    // E_i = F_i^T and [E_i,F_j] = delta_ij H_i. No ambient representation
    // of the entire irrep is needed.
    const Index n = offsets[roots.rank];
    Matrix gram = Matrix::Zero(n,n);
    for (int i = 0; i < roots.rank; ++i) {
      if (!above[i]->dim) continue;
      for (int j = 0; j <= i; ++j) {
        if (!above[j]->dim) continue;
        auto block = gram.block(offsets[i], offsets[j], above[i]->dim, above[j]->dim);
        const auto &left = above[i]->lower[j];
        const auto &right = above[j]->lower[i];
        if (left.cols() != 0 && right.cols() != 0) block.noalias() = left * right.transpose();
        if (i == j) block.diagonal().array() += roots.coroot(shifted(w, roots.roots[i]), i);
        else gram.block(offsets[j], offsets[i], above[j]->dim, above[i]->dim) = block.transpose();
      }
    }
    if (n < rank) throw std::runtime_error("Missing symplectic lowering directions");

    WeightSpace result;
    // At large depth, accumulated roundoff in a null direction can exceed
    // the pivot tolerance. Stop at the exact weight multiplicity.
    Matrix factor(n,rank);
    Vector residual = gram.diagonal();
    const double tolerance = 1e-11 * std::max(1., residual.maxCoeff());
    for (Index l = 0; l < rank; ++l) {
      Index pivot = 0;
      const double value = residual.maxCoeff(&pivot);
      if (value <= tolerance) throw std::runtime_error("Rank-deficient symplectic weight space");
      Vector col = gram.col(pivot);
      if (l) col.noalias() -= factor.leftCols(l) * factor.row(pivot).head(l).transpose();
      col /= std::sqrt(value);
      for (const auto &[root, index] : result.pivots) col(offsets[root]+index) = 0;
      col(pivot) = std::sqrt(value);
      factor.col(l) = col;
      residual.array() -= col.array().square();
      const int root = int(std::upper_bound(offsets.begin(), offsets.begin()+roots.rank+1, pivot)-offsets.begin())-1;
      result.pivots.emplace_back(root, pivot-offsets[root]);
      ++result.dim;
    }
    if (residual.cwiseAbs().maxCoeff() > 100*tolerance)
      throw std::runtime_error("Inconsistent Gram factorization in a symplectic weight space");
    for (int i = 0; i < roots.rank; ++i)
      result.lower[i] = factor.block(offsets[i], 0, above[i]->dim, result.dim).transpose();
    return spaces.emplace(w, std::move(result)).first->second;
  }

 private:
  // Freudenthal recursion on dominant representatives of Weyl orbits.
  // The positive roots of C_k are 2 e_i and e_i +/- e_j for i < j.
  Index multiplicity(const Weight &w) {
    if (w == high) return 1;
    if (!roots.below(w,high)) return 0;
    if (const auto it = multiplicities.find(w); it != multiplicities.end()) return it->second;
    using boost::multiprecision::cpp_int;
    cpp_int numerator = 0, denominator = 0;
    for (int i = 0; i < roots.rank; ++i) {
      denominator += (high[i]-w[i]) * (cpp_int(high[i])+w[i]+2*roots.rho[i]);
      for (int j = i; j < roots.rank; ++j)
        for (const int sign : {-1,1}) {
          if (i == j && sign < 0) continue;
          auto v = w;
          while (true) {
            ++v[i];
            v[j] += sign;
            const auto m = multiplicity(RootSystem::dominant(v));
            if (!m) break;
            numerator += 2 * cpp_int(m) * (v[i]+sign*v[j]);
          }
        }
    }
    if (denominator <= 0 || numerator <= 0 || numerator % denominator != 0 || numerator / denominator > std::numeric_limits<Index>::max())
      throw std::runtime_error("Invalid symplectic weight multiplicity");
    return multiplicities.emplace(w, (numerator/denominator).convert_to<Index>()).first->second;
  }

  std::map<Weight, Index> multiplicities;
  std::map<Weight, WeightSpace> spaces;
  const WeightSpace empty;
};

struct ProductBlock {
  Index offset;
  Index left;
  Index right;
};

struct ProductSpace {
  Index dim = 0;
  std::map<Weight, ProductBlock> blocks;
};

struct Embedding {
  ProductSpace product;
  // One column per weight state, with consecutive column groups for copies.
  Matrix values;
};

class Intertwiner {
 public:
  Intertwiner(Module &left, Module &right, Module &out, const Product &right_weights, const int copies)
    : left(left), right(right), out(out), right_weights(right_weights), copies(copies) {}

  const Embedding &at(const Weight &w) {
    if (const auto it = embeddings.find(w); it != embeddings.end()) return it->second;
    const auto &space = out.space(w);
    if (space.dim == 0) return empty;
    auto basis = product(w);
    if (left.high == Weight{} || right.high == Weight{}) {
      Matrix values = Matrix::Identity(space.dim,space.dim);
      return embeddings.emplace(w, Embedding{std::move(basis), std::move(values)}).first->second;
    }
    if (w == out.high) {
      Matrix values = highest(w, basis);
      return embeddings.emplace(w, Embedding{std::move(basis), std::move(values)}).first->second;
    }
    Matrix values(basis.dim, space.dim*copies);
    Matrix upper(space.dim, space.dim);
    for (Index p = 0; p < space.dim; ++p) {
      const auto [i, pivot] = space.pivots[p];
      const auto higher = shifted(w, out.roots.roots[i]);
      const auto &source = at(higher);
      const auto high_dim = out.space(higher).dim;
      upper.col(p) = space.lower[i].col(pivot);
      for (int c = 0; c < copies; ++c)
        values.col(c*space.dim+p) = lower(higher, source.product, basis, i, source.values.col(c*high_dim+pivot));
    }
    for (int c = 0; c < copies; ++c) {
      auto block = values.middleCols(c*space.dim, space.dim);
      block = upper.transpose().triangularView<Eigen::Lower>().solve(block.transpose()).transpose().eval();
    }
    return embeddings.emplace(w, Embedding{std::move(basis), std::move(values)}).first->second;
  }

  // Within a product block the right weight-state index varies fastest.
  Matrix component(const Weight &w, const Weight &u, const Index state = 0, const int copy = 0) {
    const auto &data = at(w);
    const auto it = data.product.blocks.find(u);
    if (it == data.product.blocks.end()) return {};
    const auto &block = it->second;
    if (state < 0 || state >= block.right || copy < 0 || copy >= copies) throw std::out_of_range("Invalid symplectic tensor component");
    const Index dim = data.values.cols()/copies;
    const auto columns = data.values.middleCols(copy*dim,dim);
    if (block.right == 1) return columns.middleRows(block.offset,block.left).transpose();
    Matrix result(dim,block.left);
    for (Index j = 0; j < block.left; ++j) result.col(j) = columns.row(block.offset+j*block.right+state).transpose();
    return result;
  }

 private:
  Module &left, &right, &out;
  const Product &right_weights;
  const int copies;
  std::map<Weight, Embedding> embeddings;
  const Embedding empty;

  ProductSpace product(const Weight &w) {
    ProductSpace basis;
    for (const auto &[v, dim] : right_weights) {
      const Index n = left.space(shifted(w, v, -1)).dim;
      if (n) {
        basis.blocks.emplace(v, ProductBlock{basis.dim, n, dim});
        basis.dim += n*dim;
      }
    }
    return basis;
  }

  Vector lower(const Weight &high, const ProductSpace &above, const ProductSpace &below, const int i,
               const Eigen::Ref<const Vector> &v) {
    Vector result = Vector::Zero(below.dim);
    const auto &root = out.roots.roots[i];
    const auto w = shifted(high, root, -1);
    for (const auto &[local_weight, src] : above.blocks) {
      const Eigen::Map<const RowMajor> source(v.data()+src.offset, src.left, src.right);
      if (const auto it = below.blocks.find(local_weight); it != below.blocks.end()) {
        const auto &dest = it->second;
        const auto &f = left.space(shifted(w, local_weight, -1)).lower[i];
        Eigen::Map<RowMajor>(result.data()+dest.offset, dest.left, dest.right).noalias() += f * source;
      }
      const auto next = shifted(local_weight, root, -1);
      if (const auto it = below.blocks.find(next); it != below.blocks.end()) {
        const auto &dest = it->second;
        const auto &f = right.space(next).lower[i];
        Eigen::Map<RowMajor>(result.data()+dest.offset, dest.left, dest.right).noalias() += source * f.transpose();
      }
    }
    return result;
  }

  Matrix highest_candidates(const Weight &w, const ProductSpace &basis) {
    // A highest vector is fixed by its component on the highest parent
    // weight. At every lower parent weight, annihilation by the simple
    // raising operators fixes its coordinates along the lowering pivots.
    // Complete this triangular system before testing the remaining equations.
    const auto head = basis.blocks.find(shifted(w,left.high,-1));
    if (head == basis.blocks.end() || head->second.right < copies)
      throw std::runtime_error("Missing leading components for symplectic highest-weight vectors");
    const Index n = head->second.right;
    Matrix vectors = Matrix::Zero(basis.dim,n);
    vectors.middleRows(head->second.offset,n).setIdentity();
    for (const auto &[v, block] : basis.blocks) {
      if (v == head->first) continue;
      const auto &parent = left.space(shifted(w,v,-1));
      Matrix lhs(block.left,block.left);
      Matrix rhs = Matrix::Zero(block.left,block.right*n);
      for (Index p = 0; p < block.left; ++p) {
        const auto [i, pivot] = parent.pivots[p];
        lhs.row(p) = parent.lower[i].col(pivot).transpose();
        // Each simple root is lexicographically positive, so the source block
        // with local weight v-alpha_i has already been completed.
        const auto prev = shifted(v,out.roots.roots[i],-1);
        if (const auto it = basis.blocks.find(prev); it != basis.blocks.end()) {
          const auto &src = it->second;
          const auto &f = right.space(prev).lower[i];
          for (Index c = 0; c < n; ++c) {
            const Eigen::Map<const RowMajor> source(vectors.col(c).data()+src.offset,src.left,src.right);
            rhs.block(p,c*block.right,1,block.right).noalias() = -source.row(pivot)*f;
          }
        }
      }
      lhs.triangularView<Eigen::Lower>().solveInPlace(rhs);
      for (Index c = 0; c < n; ++c)
        Eigen::Map<RowMajor>(vectors.col(c).data()+block.offset,block.left,block.right) = rhs.middleCols(c*block.right,block.right);
    }
    Eigen::HouseholderQR<Matrix> span(vectors);
    return span.householderQ()*Matrix::Identity(basis.dim,n);
  }

  Matrix raising_residual(const Weight &w, const ProductSpace &basis, const Matrix &vectors) {
    std::array<ProductSpace, max_rank> above;
    Index n = 0;
    for (int i = 0; i < out.roots.rank; ++i) {
      above[i] = product(shifted(w,out.roots.roots[i]));
      n += above[i].dim;
    }
    Matrix residual = Matrix::Zero(n,vectors.cols());
    Index offset = 0;
    for (int i = 0; i < out.roots.rank; ++i) {
      for (const auto &[v, block] : basis.blocks) {
        for (Index c = 0; c < vectors.cols(); ++c) {
          const Eigen::Map<const RowMajor> source(vectors.col(c).data()+block.offset,block.left,block.right);
          if (const auto it = above[i].blocks.find(v); it != above[i].blocks.end()) {
            const auto &dest = it->second;
            const auto &f = left.space(shifted(w,v,-1)).lower[i];
            Eigen::Map<RowMajor>(residual.col(c).data()+offset+dest.offset,dest.left,dest.right).noalias() += f.transpose()*source;
          }
          if (const auto it = above[i].blocks.find(shifted(v,out.roots.roots[i])); it != above[i].blocks.end()) {
            const auto &dest = it->second;
            const auto &f = right.space(v).lower[i];
            Eigen::Map<RowMajor>(residual.col(c).data()+offset+dest.offset,dest.left,dest.right).noalias() += source*f;
          }
        }
      }
      offset += above[i].dim;
    }
    return residual;
  }

  Matrix highest(const Weight &w, const ProductSpace &basis) {
    if (basis.dim == 1 && copies == 1) return Matrix::Ones(1,1);
    Matrix kernel = highest_candidates(w,basis);
    const Matrix residual = raising_residual(w,basis,kernel);
    if (residual.rows()) {
      Eigen::ColPivHouseholderQR<Matrix> qr(residual.transpose());
      qr.setThreshold(qr.maxPivot() == 0. ? 1. : 1e-9/qr.maxPivot());
      if (kernel.cols()-qr.rank() != copies)
        throw std::runtime_error("Symplectic highest-weight nullity disagrees with the tensor product multiplicity");
      Matrix axes = Matrix::Zero(kernel.cols(),copies);
      axes.bottomRows(copies).setIdentity();
      kernel = (kernel*(qr.householderQ()*axes)).eval();
    } else if (kernel.cols() != copies) {
      throw std::runtime_error("Missing symplectic highest-weight constraints");
    }
    // Project coordinate axes onto the kernel in a fixed order to determine
    // the sign and basis of each copy independently of the QR gauge.
    Matrix canonical(basis.dim, copies);
    int count = 0;
    for (Index j = 0; j < basis.dim && count < copies; ++j) {
      Vector v = kernel * kernel.row(j).transpose();
      if (count) v.noalias() -= canonical.leftCols(count) * (canonical.leftCols(count).transpose() * v).eval();
      const double norm = v.norm();
      if (norm > 1e-9) canonical.col(count++) = v / norm;
    }
    if (count != copies) throw std::runtime_error("Could not fix the symplectic multiplicity basis");
    return canonical;
  }
};

Eigen::Map<const RowMajor> as_matrix(const Eigen::Ref<const Vector> &v, const ProductBlock &block) {
  return {v.data()+block.offset, block.left, block.right};
}

} // namespace

Weight fundamental_weight(const int a) {
  if (a < 0 || a > max_rank) throw std::invalid_argument("Invalid symplectic fundamental degree");
  Weight w{};
  std::fill_n(w.begin(), a, 1);
  return w;
}

Weight from_dynkin(const Weight &labels, const int rank) {
  if (rank < 1 || rank > max_rank) throw std::invalid_argument("Invalid symplectic rank");
  Weight w{};
  int value = 0;
  for (int i = rank-1; i >= 0; --i) {
    if (labels[i] < 0 || labels[i] > std::numeric_limits<int>::max()/32-value)
      throw std::invalid_argument("Invalid symplectic Dynkin labels");
    value += labels[i];
    w[i] = value;
  }
  return w;
}

std::vector<int> parse_groups(const std::string_view text, const size_t channels) {
  std::istringstream input{std::string(text)};
  std::vector<int> groups;
  int total = 0;
  while (input >> std::ws && !input.eof()) {
    int rank;
    if (!(input >> rank) || rank < 1 || rank > max_rank-total ||
        (!input.eof() && !std::isspace(input.peek())))
      throw std::invalid_argument("Expected space-separated positive symplectic group sizes with total at most six");
    groups.push_back(rank);
    total += rank;
  }
  if (!total || size_t(total) != channels) throw std::invalid_argument("Symplectic groups must sum to channels");
  return groups;
}

size_t fundamental_group(const Weight &weight, const std::vector<int> &groups) {
  size_t offset = 0;
  for (size_t g = 0; g < groups.size(); ++g) {
    Weight w{};
    w.at(offset) = 1;
    if (w == weight) return g;
    offset += groups[g];
  }
  throw std::invalid_argument("Expected a fundamental of one symplectic group");
}

bool valid_name(const std::string_view name) {
  return !name.empty() && name.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_") == std::string_view::npos;
}

int fermion_sign(const Weight &weight) {
  return std::accumulate(weight.begin(), weight.end(), 0) % 2 == 0 ? 1 : -1;
}

struct Coefficients::Impl {
  explicit Impl(const int rank) : roots(rank) {}
  RootSystem roots;
  std::mutex mutex;
  std::map<Weight, size_t> dimensions;
  std::map<Weight, Product> characters;
  std::map<std::pair<Weight, Weight>, Product> products;
  std::map<Weight, Module> modules;
  std::map<std::tuple<Weight, Weight, Weight>, Intertwiner> tensors;
  std::map<std::tuple<Weight, Branch, Branch>, double> hopping;
  std::map<std::tuple<Weight, Weight, Branch, Branch>, double> ends, propagated;
  std::map<std::tuple<Weight, Weight, Branch, Branch, Weight, int, int>, double> general;
  std::map<std::pair<int,int>, double> local;
  double recoupling_seconds = 0.;

  template<typename F>
  double time_recoupling(F operation) {
    const auto start = std::chrono::steady_clock::now();
    const double value = operation();
    recoupling_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return value;
  }

  const Product &character(const Weight &op) {
    if (op[0] <= 1) return roots.weights.at(std::accumulate(op.begin(),op.end(),0));
    if (const auto it = characters.find(op); it != characters.end()) return it->second;
    return characters.emplace(op,module(op).character()).first->second;
  }

  const Product &fuse(const Weight &w, const Weight &op) {
    const auto key = std::pair{w,op};
    if (const auto it = products.find(key); it != products.end()) return it->second;
    for (const auto &high : {w,op}) {
      int previous = std::numeric_limits<int>::max()/32;
      for (int i = 0; i < max_rank; ++i) {
        if (high[i] < 0 || high[i] > previous || (i >= roots.rank && high[i] != 0))
          throw std::invalid_argument("Invalid symplectic highest weight in fusion");
        previous = high[i];
      }
    }
    if (w == Weight{}) return products.emplace(key,Product{{op,1}}).first->second;
    return products.emplace(key, roots.fuse(w,character(op))).first->second;
  }

  Module &module(const Weight &w) { return modules.try_emplace(w, roots, w).first->second; }

  Intertwiner &tensor(const Weight &left, const int a, const Weight &out) {
    return tensor(left,fundamental_weight(a),out);
  }

  Intertwiner &tensor(const Weight &left, const Weight &op, const Weight &out) {
    const auto key = std::tuple{left,op,out};
    if (const auto it = tensors.find(key); it != tensors.end()) return it->second;
    const auto &product = fuse(left,op);
    const auto copies = product.find(out);
    if (copies == product.end()) throw std::logic_error("Forbidden symplectic tensor product");
    return tensors.try_emplace(key, module(left), module(op), module(out), character(op), copies->second).first->second;
  }

  double hop(const Weight &child, const Branch &bra, const Branch &ket, const Weight &op = Weight{1},
             const int ancestor_copy = 0, const int site_copy = 0) {
    const auto &a = tensor(bra.ancestor, bra.local, child).at(child);
    const auto &b = tensor(ket.ancestor, ket.local, child).at(child);
    auto &old = tensor(ket.ancestor, op, bra.ancestor);
    auto &site = tensor(fundamental_weight(bra.local), op, fundamental_weight(ket.local));
    double factor = 0;
    for (const auto &[u,count] : character(op))
      for (const auto &[v, kb] : b.product.blocks) {
        const auto it = a.product.blocks.find(shifted(v, u, -1));
        if (it == a.product.blocks.end()) continue;
        const auto &ka = it->second;
        const auto A = as_matrix(a.values.col(bra.copy), ka);
        const auto B = as_matrix(b.values.col(ket.copy), kb);
        for (int c = 0; c < count; ++c) {
          const Matrix x = old.component(shifted(child, it->first, -1), u, c, ancestor_copy);
          const Matrix y = site.component(v, u, c, site_copy);
          if (x.size() && y.size()) factor += (A.array() * (x * B * y).array()).sum();
        }
      }
    return factor;
  }

  double recouple(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in, const bool on_site,
                  const Weight &mu = Weight{1}, const int new_copy = 0, const int old_copy = 0) {
    const auto &a = tensor(out.ancestor, out.local, bra).at(bra);
    auto &ket_tensor = tensor(in.ancestor, in.local, ket);
    auto &cg = tensor(ket, mu, bra);
    auto &op = on_site ? tensor(fundamental_weight(in.local), mu, fundamental_weight(out.local)) : tensor(in.ancestor, mu, out.ancestor);
    double factor = 0;
    for (const auto &[u,count] : character(mu)) for (int c = 0; c < count; ++c) {
      const Matrix projection = cg.component(bra, u, c, new_copy);
      if (!projection.size()) continue;
      const auto &b = ket_tensor.at(shifted(bra, u, -1));
      const auto dim = projection.cols();
      const Vector reduced = b.values.middleCols(in.copy*dim, dim) * projection.transpose();
      for (const auto &[v, kb] : b.product.blocks) {
        const auto it = a.product.blocks.find(on_site ? shifted(v, u) : v);
        if (it == a.product.blocks.end()) continue;
        const Matrix y = op.component(on_site ? it->first : shifted(bra,v,-1), u, c, old_copy);
        if (!y.size()) continue;
        const auto A = as_matrix(a.values.col(out.copy), it->second);
        const auto B = as_matrix(reduced, kb);
        if (on_site) factor += (A.array() * (B * y.transpose()).array()).sum();
        else factor += (A.array() * (y * B).array()).sum();
      }
    }
    return factor;
  }
};

Coefficients::Coefficients(const int rank) : impl(std::make_unique<Impl>(rank)) {}
Coefficients::~Coefficients() = default;

size_t Coefficients::dimension(const Weight &weight) const {
  std::lock_guard lock(impl->mutex);
  if (const auto it = impl->dimensions.find(weight); it != impl->dimensions.end()) return it->second;
  return impl->dimensions.emplace(weight, impl->roots.dimension(weight)).first->second;
}

Product Coefficients::fuse(const Weight &weight, const int local) const {
  if (local > impl->roots.rank) throw std::invalid_argument("Invalid symplectic shell degree");
  return fuse(weight,fundamental_weight(local));
}

Product Coefficients::fuse(const Weight &weight, const Weight &tensor) const {
  std::lock_guard lock(impl->mutex);
  return impl->fuse(weight,tensor);
}

double Coefficients::contract(const Weight &child, const Branch &bra, const Branch &ket, const Weight &tensor,
                              const int ancestor_copy, const int site_copy) const {
  std::lock_guard lock(impl->mutex);
  return impl->time_recoupling([&] { return impl->hop(child,bra,ket,tensor,ancestor_copy,site_copy); });
}

double Coefficients::hopping(const Weight &child, const Branch &bra, const Branch &ket) const {
  std::lock_guard lock(impl->mutex);
  const auto key = std::tuple{child,bra,ket};
  if (const auto it = impl->hopping.find(key); it != impl->hopping.end()) return it->second;
  return impl->hopping.emplace(key, impl->time_recoupling([&] { return impl->hop(child,bra,ket); })).first->second;
}

double Coefficients::end(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in) const {
  std::lock_guard lock(impl->mutex);
  const auto key = std::tuple{bra,ket,out,in};
  if (const auto it = impl->ends.find(key); it != impl->ends.end()) return it->second;
  return impl->ends.emplace(key, impl->time_recoupling([&] { return impl->recouple(bra,ket,out,in,true); })).first->second;
}

double Coefficients::propagate(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in) const {
  std::lock_guard lock(impl->mutex);
  const auto key = std::tuple{bra,ket,out,in};
  if (const auto it = impl->propagated.find(key); it != impl->propagated.end()) return it->second;
  return impl->propagated.emplace(key, impl->time_recoupling([&] { return impl->recouple(bra,ket,out,in,false); })).first->second;
}

double Coefficients::propagate(const Weight &bra, const Weight &ket, const Branch &out, const Branch &in, const Weight &tensor,
                               const int new_copy, const int old_copy) const {
  std::lock_guard lock(impl->mutex);
  const auto key = std::tuple{bra,ket,out,in,tensor,new_copy,old_copy};
  if (const auto it = impl->general.find(key); it != impl->general.end()) return it->second;
  return impl->general.emplace(key, impl->time_recoupling([&] { return impl->recouple(bra,ket,out,in,false,tensor,new_copy,old_copy); })).first->second;
}

double Coefficients::compose(const Weight &bra, const Weight &mid, const Weight &ket,
                             const TensorLeg a, const TensorLeg b, const TensorLeg c, const int coupling) const {
  std::lock_guard lock(impl->mutex);
  auto &left = impl->tensor(mid,a.weight,bra);
  auto &right = impl->tensor(ket,b.weight,mid);
  auto &pair = impl->tensor(a.weight,b.weight,c.weight);
  auto &result = impl->tensor(ket,c.weight,bra);
  // Project the product on the highest bra. The target CG row has norm
  // one after summing over ket states and all weight states of C.
  double sum = 0.;
  for (const auto &[u,x] : left.at(bra).product.blocks) {
    const auto m = shifted(bra,u,-1);
    for (const auto &[v,y] : right.at(m).product.blocks) {
      const auto w = shifted(u,v);
      if (!result.at(bra).product.blocks.contains(w)) continue;
      for (Index j = 0; j < y.right; ++j) {
        const Matrix cg = pair.component(w,v,j,coupling);
        if (!cg.size()) continue;
        const Matrix b_j = right.component(m,v,j,b.copy);
        for (Index i = 0; i < x.right; ++i) {
          const Matrix ab = left.component(bra,u,i,a.copy) * b_j;
          for (Index t = 0; t < cg.rows(); ++t)
            sum += cg(t,i) * (ab.array() * result.component(bra,w,t,c.copy).array()).sum();
        }
      }
    }
  }
  return sum;
}

double Coefficients::local_creation(const int bra, const int ket) const {
  std::lock_guard lock(impl->mutex);
  const auto key = std::pair{bra,ket};
  if (const auto it = impl->local.find(key); it != impl->local.end()) return it->second;
  const bool raises = bra == ket+1;
  if (!raises && bra != ket-1) return 0;
  Weight component{};
  component[raises ? ket : ket-1] = raises ? 1 : -1;
  const auto out = fundamental_weight(bra);
  const auto cg = impl->tensor(fundamental_weight(ket), 1, out).component(out, component);
  if (cg.rows() != 1 || cg.cols() != 1 || std::abs(cg(0,0)) < 1e-12)
    throw std::logic_error("Invalid symplectic local-fermion normalization");
  // The primitive highest state occupies the first ket modes. The negative
  // fundamental component has the sign obtained by simple lowering from e_1.
  const int exponent = ket + (raises ? 0 : impl->roots.rank-ket);
  const double sign = exponent % 2 == 0 ? 1 : -1;
  const double value = sign / cg(0,0);
  return impl->local.emplace(key, value).first->second;
}

void Coefficients::release_weight_spaces() const {
  std::lock_guard lock(impl->mutex);
  impl->tensors.clear();
  impl->modules.clear();
}

Statistics Coefficients::statistics() const {
  std::lock_guard lock(impl->mutex);
  size_t largest = 0;
  for (const auto &entry : impl->dimensions) largest = std::max(largest,entry.second);
  return {impl->recoupling_seconds,impl->hopping.size(),impl->ends.size(),largest};
}

} // namespace NRG::Symplectic
