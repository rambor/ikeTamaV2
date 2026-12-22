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
//               free N keeps its limits and per-bead arrays; the last-bin push and removal veto; the dmax spring's force
//               and anchors; option checks
//   regression: from a loose blob BSA settles into one body of all beads with the data's Rg; a seed reproduces its model;
//               DNA free N at floor 0.4 keeps the last bin (6 seeds); the dmax spring holds its pair near dmax
#include "gtest/gtest.h"
#include <support.hpp>
#include "TestFiles.h"
#include "../src/GasMD.h"
#include "sastools/PofRData.h"
#include <random>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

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

TEST(GasMDUnit, forcesWithTheSquaredScoreAndTheGaussianHistogram){   // the other score and the other density target
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(5); p.divergence = "squared"; p.histogram = "gaussian";
    GasMD gas(&data, p);
    std::vector<double> xyz = blob(gas, 0.45*data.getDmax(), 19);
    gas.setPositions(xyz);
    std::vector<double> fP(xyz.size(), 0.0), fD(xyz.size(), 0.0);
    gas.pairEnergy(&fP); gas.dataEnergy(&fD);
    for (size_t k = 0; k < xyz.size(); k += 7){
        auto at = [&](double delta, bool data){ std::vector<double> y = xyz; y[k] += delta; gas.setPositions(y);
            return data ? gas.dataEnergy(nullptr) : gas.pairEnergy(nullptr); };
        const double g = -(at(1e-5, false) - at(-1e-5, false))/2e-5, gD = -(at(1e-4, true) - at(-1e-4, true))/2e-4;
        EXPECT_NEAR(fP[k], g, 1e-3*std::max(1.0, std::abs(g))) << "pair, coordinate " << k;
        EXPECT_NEAR(fD[k], gD, 1e-3*std::max(1.0, std::abs(gD))) << "data, coordinate " << k;
    }
}

TEST(GasMDUnit, badOptionsThrow){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(1); p.divergence = "chi2";
    EXPECT_THROW(GasMD(&data, p), std::invalid_argument);
    p = quick(1); p.histogram = "flat";
    EXPECT_THROW(GasMD(&data, p), std::invalid_argument);
    for (auto lim : {std::make_pair(0.0f, 1.2f), std::make_pair(1.1f, 1.2f), std::make_pair(0.6f, 0.9f)}){
        p = quick(1); p.freeN = true; p.nMin = lim.first; p.nMax = lim.second;
        EXPECT_THROW(GasMD(&data, p), std::invalid_argument) << lim.first << " " << lim.second;
    }
    p = quick(1); p.nMin = 0.0f;                                   // the limits are not read with a fixed count
    EXPECT_NO_THROW(GasMD(&data, p));
    GasMD noStart(&data, quick(1));
    EXPECT_THROW(noStart.run(), std::invalid_argument);            // no lattice model
}

TEST(GasMDFreeN, trialsKeepTheCountWithinTheLimitsAndTheBeadsConsistent){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(5); p.sizeRatio = 0.8f; p.contacts = true; p.freeN = true; p.nMin = 0.6f; p.nMax = 1.2f;
    GasMD gas(&data, p);
    const unsigned int n0 = gas.atoms();
    EXPECT_EQ(gas.minAtoms(), (unsigned int)std::lround(0.6*n0));
    EXPECT_EQ(gas.maxAtoms(), (unsigned int)std::lround(1.2*n0));
    gas.setPositions(blob(gas, 0.3*data.getDmax(), 23));
    unsigned int lo = n0, hi = n0;
    for (int t = 0; t < 300; t++){                                 // hot: most trials are taken
        gas.tryBeadChanges(50.0);
        lo = std::min(lo, gas.atoms()); hi = std::max(hi, gas.atoms());
        ASSERT_GE(gas.atoms(), gas.minAtoms()); ASSERT_LE(gas.atoms(), gas.maxAtoms());
    }
    EXPECT_LT(lo, n0); EXPECT_GT(hi, n0);                          // beads were removed and added
    const double big = (double)gas.largeBeads()/gas.atoms();       // additions keep the mix of two sizes near one half
    EXPECT_GT(big, 0.3); EXPECT_LT(big, 0.7);
    // every per-bead array follows the count: the forces of the changed model are still minus the energy gradient
    const std::vector<double> xyz = gas.positions();
    ASSERT_EQ(xyz.size(), 3*(size_t)gas.atoms());
    std::vector<double> fP(xyz.size(), 0.0), fD(xyz.size(), 0.0);
    gas.pairEnergy(&fP); gas.dataEnergy(&fD);
    for (size_t k = 0; k < xyz.size(); k += 5){
        auto at = [&](double delta, bool data){ std::vector<double> y = xyz; y[k] += delta; gas.setPositions(y);
            return data ? gas.dataEnergy(nullptr) : gas.pairEnergy(nullptr); };
        const double g = -(at(1e-5, false) - at(-1e-5, false))/2e-5, gD = -(at(1e-4, true) - at(-1e-4, true))/2e-4;
        EXPECT_NEAR(fP[k], g, 1e-3*std::max(1.0, std::abs(g))) << "pair, coordinate " << k;
        EXPECT_NEAR(fD[k], gD, 1e-3*std::max(1.0, std::abs(gD))) << "data, coordinate " << k;
    }
}

TEST(GasMDFreeN, fixedCountNeverChanges){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMD gas(&data, quick(5));                                    // freeN off: the limits are the count itself
    const unsigned int n0 = gas.atoms();
    EXPECT_EQ(gas.minAtoms(), n0); EXPECT_EQ(gas.maxAtoms(), n0);
    gas.setPositions(blob(gas, 0.3*data.getDmax(), 23));
    for (int t = 0; t < 50; t++) gas.tryBeadChanges(50.0);
    EXPECT_EQ(gas.atoms(), n0);
}

namespace {
// a compact blob, then bead 0 moved out along x so that every pair longer than the last-bin reach contains it
std::vector<double> blobWithOneFarBead(GasMD & gas, double radius, double out){
    std::vector<double> xyz = blob(gas, radius, 31);
    xyz[0] = out; xyz[1] = 0.0; xyz[2] = 0.0;
    return xyz;
}
}

TEST(GasMDLastBin, theLongestPairIsPushedApartWhenShort){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(5);
    GasMD gas(&data, p);
    ASSERT_GT(gas.lastBinReach(), 0.5*data.getDmax());
    gas.setPositions(blob(gas, 0.3*data.getDmax(), 23));            // longest pair about 0.6 dmax: far short of the last bin
    unsigned int a, b; const double d = gas.longestPair(a, b);
    ASSERT_LT(d, gas.lastBinReach());
    std::vector<double> f(3*(size_t)gas.atoms(), 0.0);
    EXPECT_TRUE(gas.reachPush(f));
    const std::vector<double> & x = gas.positions();
    double along = 0, mag = 0, other = 0;
    for (int k = 0; k < 3; k++){ along += f[3*a+k]*(x[3*a+k] - x[3*b+k])/d; mag += f[3*a+k]*f[3*a+k]; EXPECT_NEAR(f[3*a+k], -f[3*b+k], 1e-12); }
    for (unsigned int i = 0; i < gas.atoms(); i++) if (i != a && i != b) for (int k = 0; k < 3; k++) other += std::abs(f[3*i+k]);
    EXPECT_NEAR(along, 2.0*p.maxDataForce/gas.getS(), 1e-9);       // outwards, at full strength (more than 0.1 w short)
    EXPECT_NEAR(std::sqrt(mag), along, 1e-9);                      // along the pair
    EXPECT_EQ(other, 0.0);                                         // on the two ends only
    // every pair of the far bead at least 0.5 w beyond the reach: no push
    gas.setPositions(blobWithOneFarBead(gas, 0.25*data.getDmax(), gas.lastBinReach() + 0.25*data.getDmax() + 0.5*data.getBinWidth()));
    ASSERT_GT(gas.longestPair(a, b), gas.lastBinReach() + 0.1*data.getBinWidth());
    std::vector<double> g(3*(size_t)gas.atoms(), 0.0);
    EXPECT_FALSE(gas.reachPush(g));
    for (double q : g) EXPECT_EQ(q, 0.0);
}

TEST(GasMDLastBin, theLastBeadBeyondTheReachIsNotRemoved){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMD gas(&data, quick(5));
    const double out = gas.lastBinReach() + 0.25*data.getDmax() + 0.5*data.getBinWidth();
    gas.setPositions(blobWithOneFarBead(gas, 0.25*data.getDmax(), out));
    unsigned int a, b; ASSERT_GT(gas.longestPair(a, b), gas.lastBinReach());
    ASSERT_TRUE(a == 0 || b == 0);
    EXPECT_FALSE(gas.removalKeepsReach(0));                        // every pair beyond the reach ends on bead 0
    for (unsigned int i = 1; i < gas.atoms(); i += 9) EXPECT_TRUE(gas.removalKeepsReach(i)) << i;
    gas.setPositions(blob(gas, 0.25*data.getDmax(), 23));           // no pair beyond the reach: nothing to keep
    EXPECT_TRUE(gas.removalKeepsReach(0));
}

TEST(GasMDSpring, forceIsMinusTheGradientAndTheAnchorsAreTheFarthestPair){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(5); p.anchor = 20.0f;
    GasMD gas(&data, p);
    std::vector<double> xyz = blob(gas, 0.3*data.getDmax(), 23);
    gas.setPositions(xyz); gas.pickAnchors();
    const unsigned int A = gas.anchorA(), B = gas.anchorB();
    auto dist = [&](unsigned int i, unsigned int j){ double q = 0; for (int k = 0; k < 3; k++) q += std::pow(xyz[3*i+k]-xyz[3*j+k], 2); return std::sqrt(q); };
    for (unsigned int i = 0; i < gas.atoms(); i++) for (unsigned int j = i + 1; j < gas.atoms(); j++) ASSERT_LE(dist(i, j), dist(A, B) + 1e-12);
    std::vector<double> f(xyz.size(), 0.0);
    const double e = gas.springEnergy(&f);
    const double k = 20.0/(gas.getS()*gas.getS()), d = dist(A, B);
    EXPECT_NEAR(e, k*(d - data.getDmax())*(d - data.getDmax()), 1e-6*e);
    for (unsigned int c : {3*A, 3*A + 1, 3*A + 2, 3*B, 3*B + 1, 3*B + 2}){
        auto at = [&](double delta){ std::vector<double> y = xyz; y[c] += delta; gas.setPositions(y); return gas.springEnergy(nullptr); };
        const double g = -(at(1e-5) - at(-1e-5))/2e-5;
        EXPECT_NEAR(f[c], g, 1e-4*std::max(1.0, std::abs(g))) << "coordinate " << c;
    }
    GasMD off(&data, quick(5)); off.setPositions(xyz); off.pickAnchors();
    std::vector<double> z(xyz.size(), 0.0);
    EXPECT_EQ(off.springEnergy(&z), 0.0);                          // anchor 0: no spring
    for (double q : z) EXPECT_EQ(q, 0.0);
}

TEST(RegressionGasMD, dnaFreeNAtTheLowestFloorKeepsEveryBin){   // the Dec 21 failure: free N, floor 0.4, last bin empty
    // without the last-bin check seed 3 ends with the last bin empty (at 4 threads; the runs depend on the thread count)
#ifdef _OPENMP
    const int threads = omp_get_max_threads(); omp_set_num_threads(4);
#endif
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    for (unsigned long seed = 1; seed <= 6; seed++){
        GasMDParams p = quick(seed); p.sizeRatio = 0.8f; p.contacts = true; p.freeN = true; p.nMin = 0.4f;
        p.start = startBody(data, p, 0.3*data.getDmax(), 4);
        GasMD gas(&data, p);
        const GasMDResult r = gas.run();
        EXPECT_EQ(r.emptyBins, 0u) << "seed " << seed;
        EXPECT_GT(r.longestPair, r.lastBinReach) << "seed " << seed;
        EXPECT_GE(r.finalN, gas.minAtoms()) << "seed " << seed;
        EXPECT_LT(r.finalN, r.startN) << "seed " << seed;          // the count moved
        EXPECT_EQ(r.clusters, 1u) << "seed " << seed;
    }
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
}

TEST(RegressionGasMD, dmaxSpringHoldsItsPairNearDmax){
    PofRData data(tests::fixture_files("DNA_25bp_v1_pr.dat"), false, false);
    GasMDParams p = quick(13); p.sizeRatio = 0.8f; p.contacts = true; p.anchor = 20.0f;
    p.start = startBody(data, p, 0.3*data.getDmax(), 4);
    GasMD gas(&data, p);
    const GasMDResult r = gas.run();
    EXPECT_NEAR(r.anchorDistance, data.getDmax(), 0.05*data.getDmax());
    EXPECT_EQ(r.emptyBins, 0u);
}
