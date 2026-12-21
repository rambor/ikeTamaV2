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
// GasMD (src/GasMD.cpp, the off-lattice stage of ikeTama --gasMD).
//   unit:       the data force and the pair force (hard core + library histogram) are minus the gradients of their
//               energies (finite differences), with one and two bead sizes; the smoothed score tracks ikeTama's score
//   regression: from a loose blob BSA settles into one body of all beads with the data's Rg; a seed reproduces its model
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
    return p;
}
}

TEST(GasMDUnit, targetIsSharedBetweenBinsAsThePairsAre){
    // pairs of random points in a ball: plain bins + fine curve, shared, against the pairs counted one by one
    std::mt19937 gen(7); std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<std::array<double,3>> P;
    while (P.size() < 2000){ std::array<double,3> a = {u(gen), u(gen), u(gen)}; if (a[0]*a[0]+a[1]*a[1]+a[2]*a[2] <= 1.0) P.push_back({40*a[0], 40*a[1], 40*a[2]}); }
    const double w = 5.0, fine = 0.25; const int nb = 16;
    std::vector<double> plain(nb, 0.0), shared(nb + 1, 0.0), h(nb*20, 0.0); double pairs = 0;
    for (size_t i = 0; i < P.size(); i++) for (size_t j = i + 1; j < P.size(); j++){
        const double d = std::sqrt(std::pow(P[i][0]-P[j][0],2) + std::pow(P[i][1]-P[j][1],2) + std::pow(P[i][2]-P[j][2],2));
        plain[(int)(d/w)] += 1; h[(int)(d/fine)] += 1; pairs += 1;
        const double q = d/w - 0.5; const int k = (int)std::floor(q);
        if (k < 0) shared[0] += 1; else { shared[k] += 1.0 - (q - k); shared[k + 1] += q - k; }
    }
    std::vector<std::pair<double,double>> curve = {{0.0, 0.0}};
    for (size_t k = 0; k < h.size(); k++) curve.emplace_back((k + 0.5)*fine, h[k]);
    for (double & v : plain) v /= pairs;
    const std::vector<double> t = GasMD::shareTarget(plain, w, curve);
    double sum = 0; for (double v : t) sum += v;
    EXPECT_NEAR(sum, 1.0, 1e-9);
    for (int k = 0; k <= nb; k++) EXPECT_NEAR(t[k], shared[k]/pairs, 5e-4) << k;
}

TEST(GasMDUnit, pairForcesAreMinusTheEnergyGradientForOneAndTwoSizes){   // and with the contact target
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    for (int c = 0; c < 4; c++){                                       // one and two sizes, without and with the contact target
        const float ratio = c % 2 ? 0.8f : 1.0f;
        GasMDParams p = quick(5); p.sizeRatio = ratio; p.contacts = c >= 2;
        GasMD gas(&data, p);
        std::vector<double> xyz = blob(gas, (p.contacts ? 0.22 : 0.45)*data.getDmax(), 19);   // compact: beads in contact
        gas.setPositions(xyz);
        std::vector<double> fP(xyz.size(), 0.0), fD(xyz.size(), 0.0);
        EXPECT_GT(gas.pairEnergy(&fP), 0.0);
        gas.dataEnergy(&fD);
        for (size_t k = 0; k < xyz.size(); k += 7){
            auto at = [&](double delta, bool data){ std::vector<double> y = xyz; y[k] += delta; gas.setPositions(y);
                return data ? gas.dataEnergy(nullptr) : gas.pairEnergy(nullptr); };
            const double g = -(at(1e-5, false) - at(-1e-5, false))/2e-5, gD = -(at(1e-4, true) - at(-1e-4, true))/2e-4;
            EXPECT_NEAR(fP[k], g, 1e-3*std::max(1.0, std::abs(g))) << "pair, ratio " << ratio << ", contacts " << p.contacts << ", coordinate " << k;
            EXPECT_NEAR(fD[k], gD, 1e-3*std::max(1.0, std::abs(gD))) << "data, ratio " << ratio << ", coordinate " << k;
        }
    }
}

TEST(GasMDUnit, fastDataPassesMatchTheScalarPass){              // float, vectorised histogram and data forces
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    for (float ratio : {1.0f, 0.8f}){
        GasMDParams p = quick(5); p.sizeRatio = ratio;
        GasMD gas(&data, p);
        std::vector<double> xyz = blob(gas, 0.3*data.getDmax(), 23);
        gas.setPositions(xyz);
        std::vector<double> fRef(xyz.size(), 0.0), fFast(xyz.size(), 0.0);
        const std::vector<double> h = gas.referenceHistogram(&fRef);
        gas.fastDataForces(&fFast);
        EXPECT_NEAR(gas.smoothScore()/gas.referenceScore(), 1.0, 1e-4);
        double fmax = 0; for (double f : fRef) fmax = std::max(fmax, std::abs(f));
        for (size_t k = 0; k < xyz.size(); k++) EXPECT_NEAR(fFast[k], fRef[k], 1e-4*fmax) << "ratio " << ratio << ", coordinate " << k;
    }
}

TEST(GasMDUnit, emptyBinsUpToDmaxCostEnergyAndPullOutwards){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMD gas(&data, quick(5));
    std::vector<double> xyz = blob(gas, 0.33*data.getDmax(), 23);      // too compact: the bins near dmax are empty
    gas.setPositions(xyz);
    std::vector<double> fD(xyz.size(), 0.0);
    const double e = gas.dataEnergy(&fD);
    GasMDParams none = quick(5); none.emptyWeight = 0.0f;
    GasMD bare(&data, none); bare.setPositions(xyz);
    EXPECT_GT(e - bare.dataEnergy(nullptr), 100.0*gas.atoms());        // at least one empty bin, weight 100 x N
    const double h = 1e-4;                                             // the force is still minus the gradient
    for (size_t k = 0; k < xyz.size(); k += 11){
        auto at = [&](double d){ std::vector<double> y = xyz; y[k] += d; gas.setPositions(y); return gas.dataEnergy(nullptr); };
        const double g = -(at(h) - at(-h))/(2*h);
        EXPECT_NEAR(fD[k], g, 1e-3*std::max(1.0, std::abs(g))) << "coordinate " << k;
    }
}

TEST(GasMDUnit, startsFromTheGivenBody){
    PofRData data(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    GasMDParams p = quick(3); p.T0 = 0.6f; p.coolSteps = 1500; p.holdSteps = 300;
    GasMD probe(&data, p);
    const std::vector<double> xyz = blob(probe, 0.3*data.getDmax(), 4);
    for (unsigned int i = 0; i + 20 < probe.atoms(); i++) p.start.push_back({(float)xyz[3*i], (float)xyz[3*i+1], (float)xyz[3*i+2]});
    GasMD gas(&data, p);                                               // 20 atoms short: they are added next to the body
    const GasMDResult r = gas.run();
    EXPECT_EQ(r.startN, probe.atoms());
    EXPECT_EQ(r.emptyBins, 0u);
}

TEST(GasMDUnit, smoothScoreTracksTheHardScore){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(5); p.divergence = "squared";              // the squared sum is ikeTama's score on the smoothed histogram (KL is another scale)
    GasMD gas(&data, p);
    gas.setPositions(blob(gas, 0.55*data.getDmax(), 3));            // reaches dmax: no empty bin (the hard score adds a penalty)
    const double hard = gas.hardScore(), smooth = gas.smoothScore();
    EXPECT_GT(hard, 0.0);
    EXPECT_NEAR(std::log10(smooth), std::log10(hard), 0.5);    // same score, histograms differ only by the bin sharing
}

namespace {
std::vector<std::array<float,3>> startBody(PofRData & data, const GasMDParams & p, double radius, unsigned long seed){
    GasMD probe(&data, p);
    const std::vector<double> xyz = blob(probe, radius, seed);
    std::vector<std::array<float,3>> b;
    for (unsigned int i = 0; i < probe.atoms(); i++) b.push_back({(float)xyz[3*i], (float)xyz[3*i+1], (float)xyz[3*i+2]});
    return b;
}
}

TEST(RegressionGasMD, bsaSettlesIntoOneBodyWithTheDataRg){
    PofRData data(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    GasMDParams p = quick(1); p.coolSteps = 8000; p.holdSteps = 1000;
    p.start = startBody(data, p, 0.3*data.getDmax(), 4);              // a loose blob in place of the lattice model
    GasMD gas(&data, p);
    const GasMDResult r = gas.run();
    EXPECT_EQ(r.clusters, 1u);
    EXPECT_EQ(r.finalN, r.startN);
    EXPECT_NEAR(r.rg, data.getRg(), 0.03*data.getRg());        // 28.05 A
    EXPECT_LT(r.score, 2e-4);
    EXPECT_EQ(r.emptyBins, 0u);                                // every bin up to dmax holds distances
    EXPECT_GT(r.startMedianRho, 0.0);
}

TEST(RegressionGasMD, sameSeedSameModel){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(9); p.coolSteps = 1500; p.holdSteps = 300;
    p.start = startBody(data, p, 0.3*data.getDmax(), 4);
    GasMD a(&data, p), b(&data, p);
    const GasMDResult ra = a.run(), rb = b.run();
    ASSERT_EQ(ra.positions.size(), rb.positions.size());
    for (size_t i = 0; i < ra.positions.size(); i++)
        for (int k = 0; k < 3; k++) EXPECT_NEAR(ra.positions[i][k], rb.positions[i][k], 1e-3);
}
