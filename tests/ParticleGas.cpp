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
// Off-lattice particle gas (src/ParticleGas.cpp, ikeTama --particleGas).
//   unit:       the incremental P(r) histogram and contact count equal a full recount after a run (all move kinds,
//               including cluster moves and add/remove); the reported D_KL is that of the written particles
//   regression: 25 bp DNA condenses into one rod of all particles that fits P(r), with the hull held to the restraint;
//               a seed reproduces its model; the PDB header records parameters and scores
#include "gtest/gtest.h"
#include <support.hpp>
#include "TestFiles.h"
#include "../src/ParticleGas.h"
#include "sastools/PofRData.h"
#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>

namespace {
ParticleGasParams quick(unsigned long seed){
    ParticleGasParams p; p.seed = seed; p.verbose = false;
    p.sweeps = 300.0f; p.lowTSweeps = 30.0f;   // DNA (114 particles): about 2 s
    return p;
}
double dataScore(PofRData & data, const ParticleGasResult & r){
    // P(r) histogram of the result's particles, binned by PofRData itself
    std::vector<unsigned int> h(r.bins, 0);
    for (size_t i = 0; i < r.positions.size(); i++)
        for (size_t j = i+1; j < r.positions.size(); j++){
            const float dx = r.positions[i][0]-r.positions[j][0], dy = r.positions[i][1]-r.positions[j][1], dz = r.positions[i][2]-r.positions[j][2];
            h[data.convertToBin(std::sqrt(dx*dx + dy*dy + dz*dz))]++;
        }
    return data.getScore(h);
}
}

TEST(ParticleGasUnit, incrementalHistogramAndContactsEqualARecount){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    ParticleGasParams p = quick(11);
    p.addRemove = 0.02f; p.contactKT = 0.1f; p.balance = 2.0f;   // exercise add/remove and the attraction too
    ParticleGas gas(&data, p);
    const ParticleGasResult r = gas.run();
    EXPECT_EQ(r.histogramMismatch, 0);
    EXPECT_EQ(r.contactMismatch, 0);
    EXPECT_NEAR(dataScore(data, r), r.kl, 1e-12 + 1e-6*r.kl);
}

TEST(RegressionParticleGas, dnaCondensesIntoOneRodOfAllParticles){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    ParticleGas gas(&data, quick(3));
    const ParticleGasResult r = gas.run();
    EXPECT_EQ(r.clusters, 1u);
    EXPECT_EQ(r.finalN, r.startN);                       // nothing trimmed
    EXPECT_EQ(r.startN, 114u);                           // Porod volume / bead volume
    EXPECT_NEAR(r.rg, data.getRg(), 0.03*data.getRg());  // 26.15 A
    EXPECT_LT(r.kl, 1e-6);                               // full-length runs: ~3e-9
    EXPECT_LT(r.hullOverPorod, 1.36);                    // restraint above 1.3 x Porod
    // a rod: principal extents ~ 90 x 30 x 22 A at full length (B-DNA 86 x 20 x 21); width well below length
    double c[3] = {0,0,0}; for (auto & q : r.positions) for (int k = 0; k < 3; k++) c[k] += q[k];
    for (double & v : c) v /= r.positions.size();
    double cov[3][3] = {{0}};
    for (auto & q : r.positions) for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) cov[a][b] += (q[a]-c[a])*(q[b]-c[b]);
    const double tr = cov[0][0] + cov[1][1] + cov[2][2];
    double maxVar = 0; for (int a = 0; a < 3; a++) maxVar = std::max(maxVar, cov[a][a]);
    EXPECT_GT(maxVar/tr, 0.5);                           // not exact principal axes, but a rod puts most variance on one axis
}

TEST(RegressionParticleGas, sameSeedSameModel){
    PofRData a(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false), b(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    ParticleGas ga(&a, quick(5)), gb(&b, quick(5));
    const ParticleGasResult ra = ga.run(), rb = gb.run();
    ASSERT_EQ(ra.positions.size(), rb.positions.size());
    for (size_t i = 0; i < ra.positions.size(); i++) for (int k = 0; k < 3; k++) EXPECT_EQ(ra.positions[i][k], rb.positions[i][k]);
    EXPECT_DOUBLE_EQ(ra.kl, rb.kl);
}

TEST(RegressionParticleGas, pdbHeaderRecordsParametersAndScores){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    ParticleGas gas(&data, quick(7));
    const ParticleGasResult r = gas.run();
    const std::string f = testfiles::tempPath("pg_header.pdb");
    ParticleGas::writePDB(r, f, "test");
    std::ifstream in(f); std::stringstream ss; ss << in.rdbuf(); const std::string t = ss.str();
    for (const char * key : {"P(r) FILE", "SEED", "STARTING PARTICLES", "COOLING MOVES", "TEMPERATURE END", "CLUSTER PENALTY",
                             "HULL RESTRAINT", "ADD/REMOVE", "D_KL", "MODEL Rg", "HULL / POROD VOLUME", "PARTICLES IN MODEL"})
        EXPECT_NE(t.find(key), std::string::npos) << key;
    size_t atoms = 0, pos = 0; while ((pos = t.find("\nATOM", pos)) != std::string::npos){ atoms++; pos++; }
    EXPECT_EQ(atoms, r.positions.size());
}
