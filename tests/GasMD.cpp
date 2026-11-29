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
// Velocity gas (src/GasMD.cpp, ikeTama --gasMD).
//   unit:       the data, Lennard-Jones and hull forces are minus the gradients of their energies (finite
//               differences); the smoothed score tracks ikeTama's hard-binned score
//   regression: BSA condenses from a gas into one body (hull restrained, then released, refined with add/remove) with the
//               data's Rg; a seed reproduces its model
#include "gtest/gtest.h"
#include <support.hpp>
#include "TestFiles.h"
#include "../src/GasMD.h"
#include "sastools/PofRData.h"
#include <random>
#include <cmath>

namespace {
// a loose random blob of the gas's atoms (about the size of the particle), atoms at least 0.9 s apart
std::vector<double> blob(GasMD & gas, double radius, unsigned long seed){
    std::mt19937 gen(seed); std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<double> xyz; const double min2 = 0.81*gas.getS()*gas.getS();
    while (xyz.size() < 3*(size_t)gas.atoms()){
        double a, b, c; do { a = u(gen); b = u(gen); c = u(gen); } while (a*a + b*b + c*c > 1.0);
        a *= radius; b *= radius; c *= radius;
        bool ok = true;
        for (size_t j = 0; j < xyz.size() && ok; j += 3){ const double dx = a-xyz[j], dy = b-xyz[j+1], dz = c-xyz[j+2]; ok = dx*dx+dy*dy+dz*dz >= min2; }
        if (ok){ xyz.push_back(a); xyz.push_back(b); xyz.push_back(c); }
    }
    return xyz;
}
GasMDParams quick(unsigned long seed){
    GasMDParams p; p.seed = seed; p.verbose = false; p.coolSteps = 6000; p.holdSteps = 1500;
    p.fraction = 0.6f;                                      // fixed here, so the tests do not move with the default
    return p;
}
}

TEST(GasMDUnit, forcesAreMinusTheEnergyGradients){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMD gas(&data, quick(5));
    std::vector<double> xyz = blob(gas, 0.45*data.getDmax(), 17);
    gas.setPositions(xyz);
    std::vector<double> fD(xyz.size(), 0.0), fP(xyz.size(), 0.0);
    gas.dataEnergy(&fD); gas.pairEnergy(&fP);
    const double h = 1e-4;
    int checked = 0;
    for (size_t k = 0; k < xyz.size(); k += 7){
        auto at = [&](double delta, bool data){ std::vector<double> y = xyz; y[k] += delta; gas.setPositions(y);
            return data ? gas.dataEnergy(nullptr) : gas.pairEnergy(nullptr); };
        const double gD = -(at(h, true) - at(-h, true))/(2*h);
        const double gP = -(at(h, false) - at(-h, false))/(2*h);
        EXPECT_NEAR(fD[k], gD, 1e-3*std::max(1.0, std::abs(gD))) << "data force, coordinate " << k;
        EXPECT_NEAR(fP[k], gP, 1e-3*std::max(1.0, std::abs(gP))) << "pair force, coordinate " << k;
        checked++;
    }
    EXPECT_GT(checked, 20);
}

TEST(GasMDUnit, hullForceIsMinusTheHullEnergyGradient){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMD gas(&data, quick(5));
    std::vector<double> xyz = blob(gas, 0.5*data.getDmax(), 23);       // larger than the cap: the restraint is active
    gas.setPositions(xyz);
    std::vector<double> f(xyz.size(), 0.0);
    const double e = gas.hullEnergy(&f, 10.0);
    ASSERT_GT(e, 0.0);
    const double h = 1e-4; int moved = 0;
    for (size_t k = 0; k < xyz.size(); k++){
        if (f[k] == 0.0) continue;                                // interior atoms feel nothing
        std::vector<double> y = xyz; y[k] += h; gas.setPositions(y); const double ep = gas.hullEnergy(nullptr, 10.0);
        y[k] -= 2*h; gas.setPositions(y); const double em = gas.hullEnergy(nullptr, 10.0);
        EXPECT_NEAR(f[k], -(ep - em)/(2*h), 1e-4*std::max(1.0, std::abs(f[k]))) << "coordinate " << k;
        moved++;
    }
    EXPECT_GT(moved, 12);
}

TEST(GasMDUnit, coordinationForceIsMinusItsEnergyGradient){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(5); p.coordWeight = 1.5f; p.coordMin = 4.0f; p.coordMax = 7.0f;
    GasMD gas(&data, p);
    std::vector<double> xyz = blob(gas, 0.35*data.getDmax(), 31);
    gas.setPositions(xyz);
    std::vector<double> f(xyz.size(), 0.0);
    ASSERT_GT(gas.coordEnergy(&f), 0.0);
    const double h = 1e-5; int checked = 0;
    for (size_t k = 0; k < xyz.size(); k += 5){
        std::vector<double> y = xyz; y[k] += h; gas.setPositions(y); const double ep = gas.coordEnergy(nullptr);
        y[k] -= 2*h; gas.setPositions(y); const double em = gas.coordEnergy(nullptr);
        EXPECT_NEAR(f[k], -(ep - em)/(2*h), 1e-4*std::max(1.0, std::abs(f[k]))) << "coordinate " << k;
        checked++;
    }
    EXPECT_GT(checked, 20);
}

TEST(GasMDUnit, smoothScoreTracksTheHardScore){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMD gas(&data, quick(5));
    gas.setPositions(blob(gas, 0.45*data.getDmax(), 3));
    const double hard = gas.hardScore(), smooth = gas.smoothScore();
    EXPECT_GT(hard, 0.0);
    EXPECT_NEAR(std::log10(smooth), std::log10(hard), 0.5);    // same score, histograms differ only by the bin sharing
}

TEST(RegressionGasMD, bsaCondensesIntoOneBodyWithTheDataRg){
    PofRData data(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    GasMDParams p = quick(1); p.coolSteps = 8000; p.holdSteps = 1000; p.quenchSteps = 300;   // 463 atoms: a few seconds
    GasMD gas(&data, p);
    const GasMDResult r = gas.run();
    EXPECT_EQ(r.clusters, 1u);
    EXPECT_NEAR((double)r.finalN, (double)r.startN, 0.1*r.startN);   // one body, atoms within the add/remove band
    EXPECT_GE(r.releasedAt, 0.0);                               // the hull restraint was released
    EXPECT_LT(r.hullOverPorod, 1.3);
    EXPECT_NEAR(r.rg, data.getRg(), 0.03*data.getRg());        // 28.05 A
    EXPECT_LT(r.score, 1e-4);                                  // the gas starts near 1e-2
    EXPECT_GT(r.contactsPerAtom, 6.0);                         // condensed, not a cloud
}

TEST(RegressionGasMD, sameSeedSameModel){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(9); p.coolSteps = 1500; p.holdSteps = 300; p.quenchSteps = 100;
    GasMD a(&data, p), b(&data, p);
    const GasMDResult ra = a.run(), rb = b.run();
    ASSERT_EQ(ra.positions.size(), rb.positions.size());
    for (size_t i = 0; i < ra.positions.size(); i++)
        for (int k = 0; k < 3; k++) EXPECT_NEAR(ra.positions[i][k], rb.positions[i][k], 1e-3);
}
