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
    GasMDParams p; p.seed = seed; p.verbose = false; p.rescale = false;   // fixed pair size (the tests predate the rescaling default)
    p.coolSteps = 6000; p.holdSteps = 1500;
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

TEST(GasMDUnit, splineKernelDataForceIsMinusTheDataEnergyGradient){
    // the B-spline kernel: the data force is the exact gradient, and the smoothed score still tracks the hard one
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(5); p.kernel = 2;
    GasMD gas(&data, p);
    std::vector<double> xyz = blob(gas, 0.45*data.getDmax(), 17);
    gas.setPositions(xyz);
    std::vector<double> fD(xyz.size(), 0.0);
    gas.dataEnergy(&fD);
    const double h = 1e-4; int checked = 0;
    for (size_t k = 0; k < xyz.size(); k += 7){
        std::vector<double> y = xyz; y[k] += h; gas.setPositions(y); const double ep = gas.dataEnergy(nullptr);
        y[k] -= 2*h; gas.setPositions(y); const double em = gas.dataEnergy(nullptr);
        const double g = -(ep - em)/(2*h);
        EXPECT_NEAR(fD[k], g, 1e-3*std::max(1.0, std::abs(g))) << "coordinate " << k;
        checked++;
    }
    EXPECT_GT(checked, 20);
    gas.setPositions(xyz);
    EXPECT_NEAR(std::log10(gas.smoothScore()), std::log10(gas.hardScore()), 0.5);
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

TEST(GasMDUnit, transitionIsHalfwayDownTheDropInLogS){
    // a synthetic cooling trace: log10 S at -2 in the gas, a drop to -6 between steps 4000 and 5000, noise of 0.3
    GasMDResult r; std::mt19937 gen(3); std::normal_distribution<double> g(0.0, 0.3);
    for (unsigned long st = 0; st < 20000; st += 20){
        const double T = 2.0*std::pow(0.025, st/20000.0);
        const double l = st < 4000 ? -2.0 : (st < 5000 ? -2.0 - 4.0*(st - 4000)/1000.0 : -6.0);
        r.trace.push_back({(double)st, T, std::pow(10.0, l + g(gen))});
    }
    const GasMDTransition t = GasMD::transition(r);
    ASSERT_TRUE(t.found);
    EXPECT_NEAR(t.logHigh, -2.0, 0.2);
    EXPECT_NEAR(t.logLow, -6.0, 0.3);
    EXPECT_NEAR((double)t.step, 4500.0, 150.0);                 // halfway down: log10 S = -4
    EXPECT_NEAR(t.T, 2.0*std::pow(0.025, 4500/20000.0), 0.05);

    GasMDResult flat;                                           // no drop: no transition
    for (unsigned long st = 0; st < 20000; st += 20) flat.trace.push_back({(double)st, 1.0, std::pow(10.0, -3.0 + g(gen))});
    EXPECT_FALSE(GasMD::transition(flat).found);
}

TEST(RegressionGasMD, transitionHoldPausesTheCoolingClock){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(9); p.coolSteps = 1500; p.holdSteps = 300; p.quenchSteps = 100;
    GasMDParams pp = p; pp.pilot = true;
    GasMD pilotGas(&data, pp);
    const GasMDResult pilot = pilotGas.run();
    EXPECT_EQ(pilot.trace.size(), 1500u/20);                    // the pilot stops after the cooling
    p.transHold = 600; p.transT = 1.0f;                         // given: no pilot inside condense
    const GasMDResult r = GasMD::condense(&data, p);
    EXPECT_FLOAT_EQ((float)r.transT, 1.0f);
    EXPECT_NEAR((double)r.transStep, 1500.0*std::log(0.5)/std::log(0.025), 1.0);
    EXPECT_EQ(r.trace.size(), (1500u + 600u)/20);               // the cooling is longer by the hold
    // the same trajectory up to the hold, then 600 steps at the hold temperature
    for (size_t i = 0; i < r.trace.size(); i++){
        const double st = r.trace[i][0];
        if (st < r.transStep){ ASSERT_LT(i, pilot.trace.size()); EXPECT_DOUBLE_EQ(r.trace[i][2], pilot.trace[i][2]); EXPECT_DOUBLE_EQ(r.trace[i][1], pilot.trace[i][1]); }
        else if (st < r.transStep + 600) EXPECT_NEAR(r.trace[i][1], r.trace[r.transStep/20 + 1][1], 1e-12);
    }
}
