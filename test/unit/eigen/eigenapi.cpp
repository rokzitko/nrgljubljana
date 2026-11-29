#include <string>
#include <algorithm>
#include <range/v3/algorithm/equal.hpp>
#include <boost/range/irange.hpp>
#include <sstream>
#include <cmath>
#include <cstddef>
#include <exception>
#include <fstream>
#include <gtest/gtest.h>
#include <filesystem>
#include <ios>
#include <memory>
#include <ostream>
#include <utility>
#include <vector>

#include "compare.hpp"
#include "test_common.hpp"
#include <traits.hpp>
#include <eigen.hpp>

using namespace NRG;

TEST(RawEigen, constructor) { // NOLINT
  {
    NRG::RawEigen<double> e;
    EXPECT_EQ(e.getnrcomputed(), 0);
    EXPECT_EQ(e.getdim(), 0);
  }
  {
    NRG::RawEigen<double> e(2,3);
    EXPECT_EQ(e.getnrcomputed(), 2);
    EXPECT_EQ(e.getdim(), 3);
  }
}

TEST(Eigen, get) { // NOLINT
  NRG::Eigen<double> e(5,8);
  e.truncate_prepare(2);
  EXPECT_EQ(e.getnrcomputed(), 5);
  EXPECT_EQ(e.getdim(), 8);
  EXPECT_EQ(e.getnrall(), 5);
  EXPECT_EQ(e.getnrkept(), 2);
  EXPECT_EQ(e.getnrdiscarded(), 3);
  EXPECT_TRUE(ranges::equal(e.all(), range0(5)));
  EXPECT_TRUE(ranges::equal(e.kept(), range0(2)));
  EXPECT_TRUE(ranges::equal(e.discarded(), boost::irange(2, 5)));
  EXPECT_EQ(e.getnrstored(), 5);
  EXPECT_TRUE(ranges::equal(e.stored(), range0(5)));
}

using EVEC = evec_traits<double>;

TEST(Eigen, diagonal) { // NOLINT
  NRG::Eigen<double> e(3,3);
  EVEC v = { 1.0, 2.0, 3.0 };
  e.diagonal(v);
  EXPECT_DOUBLE_EQ(e.values.rel(0), 1.0);
  EXPECT_EQ(e.getdim(), 3U);
  EXPECT_EQ(e.vectors.M(), 3U);
  EXPECT_EQ(e.vectors.dim(), 3U);
  const auto m = e.vectors.get();
  EXPECT_DOUBLE_EQ(m(0,0), 1.0); // identity matrix
  EXPECT_DOUBLE_EQ(m(0,1), 0.0);
  EXPECT_DOUBLE_EQ(m(1,1), 1.0);
  EXPECT_DOUBLE_EQ(m(2,2), 1.0);
}

TEST(Eigen, constructor_diagonal) { // NOLINT
  EVEC v = { 1.0, 2.0, 3.0 };
  NRG::Eigen<double> e(v, 1.0);
  EXPECT_DOUBLE_EQ(e.values.rel(0), 1.0);
  const auto m = e.vectors.get();
  EXPECT_DOUBLE_EQ(m(0,0), 1.0); // identity matrix
  EXPECT_DOUBLE_EQ(m(0,1), 0.0);
  EXPECT_DOUBLE_EQ(m(1,1), 1.0);
  EXPECT_DOUBLE_EQ(m(2,2), 1.0);
  EXPECT_DOUBLE_EQ(e.values.rel_zero(0), 1.0);
  e.set_shift_Egs(1.0);
  EXPECT_DOUBLE_EQ(e.values.rel_zero(0), 0.0);
  // todo: check scales, etc.
}

TEST(Eigen, io) { // NOLINT
  NRG::Eigen<double> e(2,2);
  EVEC v1 = { 1.0, 2.0 };
  EVEC v2 = { 3.0, 4.0 };
  e.diagonal(v1);
  EXPECT_DOUBLE_EQ(e.values.rel(0), 1.0);
  std::ostringstream oss;
  boost::archive::binary_oarchive oa(oss);
  e.save(oa);
  e.diagonal(v2);
  EXPECT_DOUBLE_EQ(e.values.rel(0), 3.0);
  std::istringstream iss(oss.str());
  boost::archive::binary_iarchive ia(iss);
  e.load(ia);
  EXPECT_DOUBLE_EQ(e.values.rel(0), 1.0); // original value
}

TEST(Eigen, hdf5io) { // NOLINT
  NRG::Eigen<double> e(2,2);
  EVEC v1 = { 1.0, 2.0 };
  e.diagonal(v1);
 // e.values.set_scale(1.0);
  auto h5 = H5Easy::File("Eigen.h5", H5Easy::File::Overwrite);
  e.h5save(h5, "test");
}

TEST(Eigen, reconstructs_discarded_vectors_for_output) { // NOLINT
  NRG::Eigen<double> e(2, 3);
  EigenMatrix<double> first(2, 1);
  first << 1.0, 0.0;
  EigenMatrix<double> empty(2, 0);
  EigenMatrix<double> last(2, 2);
  last << 0.0, 0.0,
          1.0, 0.0;
  e.U.resize(3);
  e.U.set(0, std::move(first));
  e.U.set(1, std::move(empty));
  e.U.set(2, std::move(last));
  e.vectors.shrink();

  std::ostringstream output;
  e.dump_vectors(output);
  EXPECT_NE(output.str().find("vec(0)=[1, 0, 0] norm-1=0"), std::string::npos);
  EXPECT_NE(output.str().find("vec(1)=[0, 1, 0] norm-1=0"), std::string::npos);

  {
    auto h5 = H5Easy::File("Eigen-reconstructed.h5", H5Easy::File::Overwrite);
    e.h5save(h5, "test");
    const auto reconstructed = H5Easy::load<EigenMatrix<double>>(h5, "test/matrix");
    EigenMatrix<double> expected(2, 3);
    expected << 1.0, 0.0, 0.0,
                0.0, 1.0, 0.0;
    MATRIX_DOUBLE_EQ(reconstructed, expected);
  }
  std::filesystem::remove("Eigen-reconstructed.h5");
}

TEST(io, read_std_vector) { // NOLINT
  std::string data = "5 1 2 3 4 5";
  std::istringstream ss(data);
  auto vec = read_std_vector<double>(ss);
  std::vector<double> ref(5);
  ref[0] = 1; ref[1] = 2; ref[2] = 3; ref[3] = 4; ref[4] = 5;
  VECTOR_EQ(vec, ref);
}

TEST(Diag, save_uses_temporary_file) { // NOLINT
  Params P;
  DiagInfo<double> diag;
  diag[Invar()] = NRG::Eigen<double>(std::vector<double>{1.0}, 1.0);

  const auto fn = P.workdir->unitaryfn(0);
  diag.save(0, P, 1.25);

  EXPECT_TRUE(std::filesystem::exists(fn));
  EXPECT_FALSE(std::filesystem::exists(fn + ".tmp"));
}

TEST(Diag, load_preserves_corrupt_file_on_failure) { // NOLINT
  Params P;
  const auto fn = P.workdir->unitaryfn(0);
  std::ofstream(fn, std::ios::binary | std::ios::out) << "bad";

  DiagInfo<double> diag;
  EXPECT_THROW(diag.load(0, P, true), std::exception);
  EXPECT_TRUE(std::filesystem::exists(fn));
}

TEST(Diag, load_does_not_mutate_existing_data_on_failure) { // NOLINT
  Params P;
  const auto fn = P.workdir->unitaryfn(0);
  std::ofstream(fn, std::ios::binary | std::ios::out) << "bad";

  DiagInfo<double> diag;
  diag[Invar()] = NRG::Eigen<double>(std::vector<double>{42.0}, 1.0);

  EXPECT_THROW(diag.load(0, P, false), std::exception);
  ASSERT_EQ(diag.size(), 1U);
  EXPECT_DOUBLE_EQ(diag.at(Invar()).values.rel(0), 42.0);
  EXPECT_TRUE(std::filesystem::exists(fn));
}

TEST(Diag, load_removes_file_after_success_when_requested) { // NOLINT
  Params P;
  DiagInfo<double> diag_out;
  diag_out[Invar()] = NRG::Eigen<double>(std::vector<double>{3.0}, 1.0);
  const auto fn = P.workdir->unitaryfn(0);
  diag_out.save(0, P, 1.25);

  DiagInfo<double> diag_in;
  diag_in.load(0, P, true);

  EXPECT_FALSE(std::filesystem::exists(fn));
  ASSERT_EQ(diag_in.size(), 1U);
  EXPECT_DOUBLE_EQ(diag_in.at(Invar()).values.rel(0), 3.0);
  EXPECT_TRUE(diag_in.loaded_from_checkpoint());
  EXPECT_DOUBLE_EQ(diag_in.checkpoint_Egs(), 1.25);
}

TEST(Diag, load_rejects_incompatible_checkpoint) { // NOLINT
  Params writer;
  writer.Nmax = 2;
  writer.checkpoint_data_fingerprint = 123;
  DiagInfo<double> diag;
  diag[Invar()] = NRG::Eigen<double>(std::vector<double>{3.0}, 1.0);
  diag.save(0, writer, 1.25);

  Params reader;
  reader.Nmax = 2;
  reader.workdir = std::make_unique<Workdir>(writer.workdir->get(), WorkdirMode::persistent_exact, true);

  EXPECT_THROW(DiagInfo<double>(0, reader), std::runtime_error);
  EXPECT_TRUE(std::filesystem::exists(writer.workdir->unitaryfn(0)));
}

TEST(Diag, rejects_legacy_unitary_before_reading_payload) {
  Params P;
  const auto fn = P.workdir->unitaryfn(0);
  {
    std::ofstream out(fn, std::ios::binary);
    out << unitary_checkpoint_magic;
    boost::archive::binary_oarchive archive(out);
    archive << std::uint32_t{1};
  }
  try {
    DiagInfo<double>().load(0, P, true);
    FAIL() << "Accepted a v1 unitary";
  } catch (const std::runtime_error &e) {
    EXPECT_NE(std::string(e.what()).find("fresh checkpoint directory"), std::string::npos);
  }
  EXPECT_TRUE(std::filesystem::exists(fn));
}

TEST(Diag, generation_is_published_only_after_successful_rename) {
  Params P;
  P.Ninit = 2;
  P.Nmax = 4;
  P.resume = true;
  P.checkpoint_generations.resize(P.Nmax);
  DiagInfo<double> diag;
  const auto fn = P.workdir->unitaryfn(2);
  std::filesystem::create_directory(fn); // cannot atomically rename a regular file over it
  EXPECT_THROW(diag.save(2, P, 0.0), std::filesystem::filesystem_error);
  EXPECT_TRUE(P.checkpoint_generations.at(2).is_nil());
  EXPECT_FALSE(std::filesystem::exists(fn + ".tmp"));
  std::filesystem::remove(fn);
  diag.save(2, P, 0.0);
  EXPECT_FALSE(P.checkpoint_generations.at(2).is_nil());
  diag.save(3, P, 0.0);
  EXPECT_NE(P.checkpoint_generations.at(2), P.checkpoint_tip());
  EXPECT_NO_THROW(diag.load(3, P));
  P.checkpoint_generations.at(3) = P.checkpoint_generations.at(2);
  EXPECT_THROW(diag.load(3, P), std::runtime_error);
}

template<typename T>
auto range_size(T t)
{
  size_t ctr = 0;
  for([[maybe_unused]] const auto &x: t) ctr++;
  return ctr;
}

TEST(Diag, constructor) { // NOLINT
  std::string data =
    "0 1\n"
    "2 1 2\n"
    "1 2\n"
    "3 4 5 6\n";
  std::istringstream ss(data);
  Params P;
  auto Sym = setup_Sym<double>(P); // need working Invar
  P.absolute = true; // disable any energy rescaling
  DiagInfo<double> diag(ss, 2, P);
  EXPECT_EQ(diag.size(), 2);
  EXPECT_EQ(range_size(diag.subspaces()), 2);
  EXPECT_EQ(range_size(diag.eigs()), 2);
  EXPECT_DOUBLE_EQ(diag.find_Egs(), 1.0);
//  std::vector ref_energies = { 1.0, 2.0, 4.0, 5.0, 6.0 };
//  EXPECT_EQ(diag.sorted_energies_rel(), ref_energies);
  EXPECT_EQ(diag.size_subspace(Invar(0,1)), 2);
  EXPECT_EQ(diag.size_subspace(Invar(1,2)), 3);
  EXPECT_EQ(diag.size_subspace(Invar(0,0)), 0);
  EXPECT_EQ(diag.dims(Invar(0,1),Invar(1,2)), std::make_pair(2ul,3ul));
  EXPECT_EQ(diag.count_states(Sym->multfnc()), 2*1+3*2); // multiplicity!
  EXPECT_DOUBLE_EQ(diag.trace([](const auto x){ return 1; }, 1.0, Sym->multfnc()), 
                       std::exp(-1.0)+std::exp(-2.0)+2*std::exp(-4.0)+2*std::exp(-5.0)+2*std::exp(-6.0));
//  diag.save(3, P);
}

int main(int argc, char **argv) {
   ::testing::InitGoogleTest(&argc, argv);
   return RUN_ALL_TESTS(); // NOLINT
}
