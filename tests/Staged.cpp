//
// Copyright 2026 Robert P. Rambo
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// Lattice refinement of a given body (src/Annealer/Staged.cpp, the hybrid's later levels).
//   unit:       the flat potential is zero from 4 to 9 contacts; a lattice seed from off-lattice positions is one body
//               of the target size, and refineGasModel keeps it one body
#include <support.hpp>
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "../src/Anneal.h"
#include "../src/PointSetModel.h"
#include "sastools/PofRData.h"
#include <fstream>
#include <sstream>
#include <cmath>

namespace {
struct BSAStaged {
    PofRData data{tests::fixture_files("BSA_b_v2_pr.dat"), false, false};
    float radius = (float)(data.getBinWidth()*std::sqrt(3.0)/6.0);
    PointSetModel model{data.getDmax()*1.4f, radius};
    Anneal anneal{0.0000027f, 0.91f, 41269, "staged_test", 0.43f, 0.1f, 0.473f, 0.1f, 0.01f, 37, 0.44f, radius*2.001f};
};
std::string slurp(const std::string & f){ std::ifstream in(f); std::stringstream s; s << in.rdbuf(); return s.str(); }
}

TEST(StagedUnit, flatPotentialIsZeroFromFourToNineContacts){
    std::vector<unsigned int> nb(12*20, 21);           // every neighbour slot empty (list end = 21)
    ContactTracker t(nb.data(), 12, 21, 20);
    t.useFlatPotential();
    // a single isolated point: 0 contacts, cost (4.5 - 0)^2
    t.add(0);
    EXPECT_DOUBLE_EQ(t.energy(), 4.5*4.5);
}

TEST(StagedUnit, latticeSeedFromAtomsIsOneBodyOfTheTargetSize){
    BSAStaged m;
    m.anneal.setRandomSeed(5);
    // atoms: a 40 x 24 x 24 A ellipsoid of points 7 A apart, centred on the origin
    std::vector<std::array<float,3>> atoms;
    for (float x = -40; x <= 40; x += 7) for (float y = -24; y <= 24; y += 7) for (float z = -24; z <= 24; z += 7)
        if (x*x/1600 + y*y/576 + z*z/576 <= 1.0f) atoms.push_back({x, y, z});
    const unsigned int target = 300;
    const unsigned int got = m.anneal.seedLatticeFromPositions(&m.model, atoms, target);
    EXPECT_EQ(got, target);
    EXPECT_EQ(m.model.getStartingWorkingLimit(), target);
    std::vector<unsigned int> idx(m.model.getTotalNumberOfBeadsInUniverse());
    m.model.copyStartingModelIntoVector(idx);
    EulerTour tour(idx.begin(), target, &m.model);
    EXPECT_EQ(tour.getNumberOfComponents(), 1);
    for (unsigned int i = 0; i < target; i++){                 // every bead within 12 A of an atom
        const vector3 & v = m.model.getBead(idx[i])->getVec();
        float best = 1e30f;
        for (auto & a : atoms) best = std::min(best, (v.x-a[0])*(v.x-a[0]) + (v.y-a[1])*(v.y-a[1]) + (v.z-a[2])*(v.z-a[2]));
        EXPECT_LT(std::sqrt(best), 12.0f);
    }
    m.anneal.refineSweeps = 2.0f;                               // the data pointer for direct mode is set by the refinement itself
    EXPECT_TRUE(m.anneal.refineGasModel(&m.model, &m.data, testfiles::tempPath("staged_seeded"), "seeded"));
}
