#include <string>
#include <sstream>
#include <iostream>
#include <ostream>
#include <utility>
#include <vector>
#include <gtest/gtest.h>

#include "test_common.hpp"
#include <invar.hpp>
#include <subspaces.hpp>
#include <core.hpp>

using namespace NRG;

TEST(Subspaces, SubspaceStructure) { // NOLINT
  Params P;
  auto SymSP = setup_Sym<double>(P);
  auto &Sym = *SymSP;
  auto diag = setup_diag(P, Sym);
  SubspaceStructure substruct{diag, Sym};
  substruct.dump();
  EXPECT_EQ(substruct.at_or_null(Invar(0,2)).total(), 5);
  EXPECT_EQ(substruct.at_or_null(Invar(0,0)).total(), 0);
}

TEST(Subspaces, SubspaceDimensions) { // NOLINT
  Params P;
  auto SymSP = setup_Sym<double>(P);
  auto &Sym = *SymSP;
  auto diag = setup_diag3(P, Sym);
  Invar I(2,1);
  InvarVec ancestors = { Invar(0,1), Invar(1,2), Invar(2,1) }; // dims 2,3,4
  SubspaceDimensions sd(I, ancestors, diag, Sym, true); // true = ignore triangle inequality
  sd.dump();
  EXPECT_EQ(sd.combs(), 3);
  EXPECT_EQ(sd.rmax(0), 2);
  EXPECT_EQ(sd.rmax(1), 3);
  EXPECT_EQ(sd.rmax(2), 4);
  EXPECT_EQ(sd[0], 2);
  EXPECT_EQ(sd[1], 3);
  EXPECT_EQ(sd[2], 4);
  EXPECT_EQ(sd.exists(0), true);
  EXPECT_EQ(sd.exists(1), true);
  EXPECT_EQ(sd.exists(2), true);
  EXPECT_EQ(sd.offset(0), 0);
  EXPECT_EQ(sd.offset(1), 2);
  EXPECT_EQ(sd.offset(2), 5);
  EXPECT_EQ(sd.chunk(1), std::make_pair(0ul,2ul)); // first=first element, second=length
  EXPECT_EQ(sd.chunk(2), std::make_pair(2ul,3ul));
  EXPECT_EQ(sd.chunk(3), std::make_pair(5ul,4ul));
  EXPECT_EQ(sd.total(), 9);
}

TEST(Subspaces, TaskOrder) { // NOLINT
  SubspaceStructure substruct;
  const Invar a(0, 1), b(1, 2), c(2, 1), empty(3, 2);
  substruct[a].append({a, 0, 0}, 2);
  substruct[b].append({a, 0, 0}, 3);
  substruct[c].append({a, 0, 0}, 2);
  substruct[empty].append({a, 0, 0}, 0);
  const TaskList tasklist{substruct, false};
  const std::vector<std::pair<size_t, Invar>> expected{{3, b}, {2, c}, {2, a}};
  EXPECT_EQ(tasklist.get(), expected);
}

TEST(Subspaces, EmptyTaskListVerboseStats) { // NOLINT
  SubspaceStructure substruct;
  std::ostringstream ss;
  TaskList tasklist{substruct, true, ss};
  EXPECT_TRUE(tasklist.get().empty());
  EXPECT_EQ(ss.str(), "Stats: nr=0 min=0 max=0\n");
}

int main(int argc, char **argv) {
   ::testing::InitGoogleTest(&argc, argv);
   return RUN_ALL_TESTS(); // NOLINT
}
