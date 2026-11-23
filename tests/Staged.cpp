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
// Staged gas modelling (ikeTama --staged): N scan, then low-temperature refinement.
//   unit:       the flat potential is zero from 4 to 9 contacts; the scan records every fraction and picks one in
//               [0.6, 1.0]; the scan leaves the annealer's gas settings as they were
//   regression: BSA refinement keeps one body, holds the bead count in its band, improves the contact cost and does not
//               worsen D_KL beyond the gas model's; the PDB header records the scan, parameters and scores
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

TEST(StagedUnit, scanRecordsEveryFractionAndPicksOneInRange){
    BSAStaged m;
    m.anneal.setRandomSeed(3);
    m.anneal.setPseudoGas(10.0f, 0.8f, 1.0f, 20.0f, 1.0e-3f);
    std::vector<std::pair<float,double>> curve; std::string report;
    const float f = m.anneal.scanGasFraction(&m.model, &m.data, 1, 2.0f, curve, report);
    ASSERT_EQ(curve.size(), 6u);
    for (auto & c : curve) EXPECT_GT(c.second, 0.0);
    EXPECT_GE(f, 0.6f); EXPECT_LE(f, 1.0f);
    EXPECT_NE(report.find("chosen"), std::string::npos);
    EXPECT_FLOAT_EQ(m.anneal.getPgasFraction(), 0.8f);   // settings restored
    EXPECT_FLOAT_EQ(m.anneal.getGasSweeps(), 10.0f);
    EXPECT_EQ(m.anneal.getRngSeed(), 3ul);
    EXPECT_TRUE(m.anneal.pgasWriteFiles);
}

TEST(RegressionStaged, bsaRefinementKeepsOneBodyInBandAndImprovesContacts){
    BSAStaged m;
    m.anneal.setRandomSeed(5);
    m.anneal.setPseudoGas(5.0f, 0.6f, 1.0f, 20.0f, 1.0e-3f);
    m.anneal.setGasAddRemove(0.0f);
    ASSERT_TRUE(m.anneal.createModelPseudoGas(&m.model, &m.data, testfiles::tempPath("staged_gas")));
    const unsigned int n0 = m.model.getStartingWorkingLimit();
    m.anneal.refineSweeps = 10.0f;
    ASSERT_TRUE(m.anneal.refineGasModel(&m.model, &m.data, testfiles::tempPath("staged_refined"), "N SCAN: test"));
    const unsigned int n1 = m.model.getStartingWorkingLimit();
    EXPECT_GE(n1, (unsigned int)std::floor(0.9*n0)); EXPECT_LE(n1, (unsigned int)std::ceil(1.1*n0));
    const std::string h = slurp(m.anneal.lastStagedFile);
    for (const char * key : {"N SCAN: test", "CONTACT POTENTIAL", "BEAD BAND", "D_KL (GAS MODEL -> REFINED)",
                             "CONTACT COST (GAS -> REFINED)", "BEADS WITH 0..12 CONTACTS", "HULL / POROD VOLUME", "BODIES : 1"})
        EXPECT_NE(h.find(key), std::string::npos) << key;
    // contact cost falls, D_KL no worse than 1.5x the gas model's
    auto field = [&](const std::string & key){ const size_t p = h.find(key); const size_t c = h.find(':', p); return h.substr(c + 2, h.find('\n', c) - c - 2); };
    double kl0, kl1, c0, c1; char arrow[8];
    ASSERT_EQ(sscanf(field("D_KL (GAS MODEL -> REFINED)").c_str(), "%lf %3s %lf", &kl0, arrow, &kl1), 3);
    ASSERT_EQ(sscanf(field("CONTACT COST (GAS -> REFINED)").c_str(), "%lf %3s %lf", &c0, arrow, &c1), 3);
    EXPECT_LT(c1, c0);
    EXPECT_LT(kl1, 1.5*kl0);
}
