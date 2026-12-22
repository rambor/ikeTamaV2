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
// Data input to densrefine: I(q) rebinning and the free set (makeData, rebinForShannon), and the P(r) target bins
// (binIketama, setPrTarget with PofRData::convertToBin as in DensityMapper::refineModelDensity).
#include <support.hpp>
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "../src/DensityRefiner.h"
#include "sastools/PofRData.h"
#include <cmath>
#include <fstream>
#include <limits>

using namespace testfiles;

namespace densrefine {
struct DensityRefinerTestAccess {           // friend of Refiner
    static const std::vector<double> & shellD(const Refiner &r){ return r.shellD; }
    static const std::vector<int> & shellBin(const Refiner &r){ return r.shellBin; }
    static const std::vector<double> & prTarget(const Refiner &r){ return r.prTarget; }
    static double spacing(const Refiner &r){ return r.a; }
};
}
using densrefine::DensityRefinerTestAccess;

namespace {
std::vector<densrefine::V3> readBeads(const std::string &fn){
    std::vector<densrefine::V3> b; std::ifstream f(fn); std::string l;
    while (std::getline(f, l)) if (l.rfind("ATOM", 0) == 0) b.push_back({std::atof(l.substr(30,8).c_str()), std::atof(l.substr(38,8).c_str()), std::atof(l.substr(46,8).c_str())});
    return b;
}
}

// ---------------------------------------------------------------- makeData
TEST(DensrefineData, rebinAveragesGroupsAndPropagatesErrors){
    std::vector<double> q, I, s;
    for (int i=0; i<12; i++){ q.push_back(0.01*(i+1)); I.push_back(100.0 - i); s.push_back(1.0 + 0.1*i); }
    const densrefine::Data D = densrefine::makeData(q, I, s, 3);
    ASSERT_EQ(D.q.size(), 4u);
    for (int g=0; g<4; g++){
        double mq=0, mI=0, v=0; for (int k=0; k<3; k++){ mq += q[3*g+k]; mI += I[3*g+k]; v += s[3*g+k]*s[3*g+k]; }
        EXPECT_NEAR(D.q[g], mq/3, 1e-12); EXPECT_NEAR(D.I[g], mI/3, 1e-12); EXPECT_NEAR(D.s[g], std::sqrt(v)/3, 1e-12);
    }
}

TEST(DensrefineData, alternatePointsAreFree){
    std::vector<double> q, I, s; for (int i=0; i<40; i++){ q.push_back(0.005*(i+1)); I.push_back(1); s.push_back(0.1); }
    const densrefine::Data D = densrefine::makeData(q, I, s, 1);
    ASSERT_EQ(D.q.size(), 40u);
    for (size_t i=0; i<D.q.size(); i++) EXPECT_EQ((int)D.isFree[i], (int)(i % 2));
    EXPECT_EQ(D.freeCount(), 20u);
}

TEST(DensrefineData, badPointsAreDropped){
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> q{0.0, -0.01, 0.01, 0.02, 0.03, 0.04}, I{1, 1, 1, nan, 1, 1}, s{1, 1, 0.0, 1, 1, 1};
    const densrefine::Data D = densrefine::makeData(q, I, s, 1);   // q <= 0, sigma <= 0, I not finite
    ASSERT_EQ(D.q.size(), 2u);
    EXPECT_DOUBLE_EQ(D.q[0], 0.03); EXPECT_DOUBLE_EQ(D.q[1], 0.04);
}

TEST(DensrefineData, rebinForShannonLeavesTheRequestedPointsPerChannel){
    // BSA_b_v2: 1227 points, q 0.0158-0.3497, dmax 88 -> 10 channels; 6 per channel -> about 60 points
    const auto rows = dataRows(tests::fixture_files("BSA_b_v2_sx.dat"));
    std::vector<double> q, I, s; for (auto &r : rows){ q.push_back(r[0]); I.push_back(r[1]); s.push_back(r[2]); }
    const int rebin = densrefine::rebinForShannon(q, 88.0, 6);
    const double channels = std::ceil((q.back()-q.front())*88.0/M_PI);
    EXPECT_EQ(rebin, (int)std::floor(q.size()/(6*channels)));
    const densrefine::Data D = densrefine::makeData(q, I, s, rebin);
    EXPECT_NEAR((double)D.q.size()/channels, 6.0, 1.0);
    EXPECT_EQ(densrefine::rebinForShannon(q, 88.0, 0), 0);            // 0 = the ~150 point default
    EXPECT_EQ(densrefine::rebinForShannon(q, 0.0, 6), 0);
}

// ---------------------------------------------------------------- P(r) bins
TEST(DensrefinePr, binIketamaMatchesPofRDataConvertToBin){
    PofRData pr(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    const double w = pr.getBinWidth(), a = 2*w*std::sqrt(3.0)/6.0;
    for (int k=1; k<3*40*40; k++){                                     // HCP lattice distances, d^2 = a^2 k / 3
        const double d = a*std::sqrt(k/3.0); if (d > 1.2*pr.getNSDmax()) break;
        EXPECT_EQ(densrefine::binIketama(d, w), (int)pr.convertToBin((float)d)) << "d = " << d;
    }
    for (int k=1; k<=10; k++) EXPECT_EQ(densrefine::binIketama(k*w, w), k-1);   // upper edges
}

TEST(DensrefinePr, targetBinsOfTheRefinerFollowThePofRFile){
    // as DensityMapper::refineModelDensity: lattice 2 x EDGE RADIUS, prob from PofRData, bins from convertToBin
    PofRData pr(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    const auto beads = readBeads(tests::fixture_files("BSA_b_v2_aligned_set.pdb")); ASSERT_GT(beads.size(), 1000u);
    std::vector<double> q, I, s; for (int i=0; i<60; i++){ q.push_back(0.02 + 0.0055*i); I.push_back(std::exp(-q.back()*q.back()*28.0*28.0/3)); s.push_back(0.01); }
    densrefine::Options o; o.spacing = 2*2.559; o.massKDa = 66.4; o.verbose = false; o.lambdas = {10};
    densrefine::Refiner R(beads, densrefine::makeData(q, I, s, 1), o);
    std::vector<double> prob; for (unsigned b=0; b<pr.getNumberOfProbabilityBins(); b++) prob.push_back(pr.getProbabilityPerBin(b));
    R.setPrTarget(prob, [&pr](double d){ return (int)pr.convertToBin((float)d); });
    const auto &D = DensityRefinerTestAccess::shellD(R); const auto &B = DensityRefinerTestAccess::shellBin(R);
    const int n = (int)prob.size(); ASSERT_EQ(B.size(), D.size());
    int inside = 0, beyond = 0;
    for (size_t k=1; k<D.size(); k++){
        const int expect = std::min((int)pr.convertToBin((float)D[k]), n);
        EXPECT_EQ(B[k], expect) << "shell " << k << " d = " << D[k];
        (B[k] < n ? inside : beyond)++;
    }
    EXPECT_GT(inside, 50); EXPECT_GT(beyond, 0);                       // the support reaches past the bins
    const auto &T = DensityRefinerTestAccess::prTarget(R); double tot = 0; for (double v : T) tot += v;
    EXPECT_NEAR(tot, 1.0, 1e-6);
    EXPECT_NEAR(DensityRefinerTestAccess::spacing(R), 2*pr.getBinWidth()*std::sqrt(3.0)/6.0, 2e-3);   // lattice = bead lattice
}

TEST(DensrefinePr, badTargetThrows){
    const auto beads = readBeads(tests::fixture_files("BSA_b_v2_aligned_set.pdb"));
    std::vector<double> q, I, s; for (int i=0; i<60; i++){ q.push_back(0.02 + 0.0055*i); I.push_back(1.0/(1+i)); s.push_back(0.01); }
    densrefine::Options o; o.spacing = 2*2.559; o.massKDa = 66.4; o.verbose = false; o.lambdas = {10};
    densrefine::Refiner R(beads, densrefine::makeData(q, I, s, 1), o);
    auto bin = [](double d){ return densrefine::binIketama(d, 8.8646); };
    EXPECT_THROW(R.setPrTarget({0.5, 0.5}, bin), std::invalid_argument);           // fewer than 3 bins
    EXPECT_THROW(R.setPrTarget({0.0, 0.0, 0.0, 0.0}, bin), std::invalid_argument); // nothing to normalise
}

TEST(DensrefineOptions, refinerRejectsMissingInputs){
    const auto beads = readBeads(tests::fixture_files("BSA_b_v2_aligned_set.pdb"));
    std::vector<double> q, I, s; for (int i=0; i<60; i++){ q.push_back(0.02 + 0.0055*i); I.push_back(1.0/(1+i)); s.push_back(0.01); }
    const densrefine::Data D = densrefine::makeData(q, I, s, 1);
    densrefine::Options o; o.spacing = 2*2.559; o.verbose = false;
    o.massKDa = 0;  EXPECT_THROW(densrefine::Refiner(beads, D, o), std::invalid_argument);    // mass required
    o.massKDa = 66.4;
    EXPECT_THROW(densrefine::Refiner({}, D, o), std::invalid_argument);                       // no beads
    EXPECT_THROW(densrefine::Refiner(beads, densrefine::makeData({0.1,0.2}, {1,1}, {1,1}, 1), o), std::invalid_argument);   // < 10 q
}

TEST(DensrefineOptions, hydrationContrastFromElectronDensities){
    // mass map: eta = 0.03 / (0.535/(0.73*1.66054) - 0.334) * 3 / (a sqrt(2/3)) = 0.201 for a = 5.118 A
    const auto beads = readBeads(tests::fixture_files("BSA_b_v2_aligned_set.pdb"));
    std::vector<double> q, I, s; for (int i=0; i<60; i++){ q.push_back(0.02 + 0.0055*i); I.push_back(1.0/(1+i)); s.push_back(0.01); }
    densrefine::Options o; o.spacing = 2*2.559; o.massKDa = 66.4; o.verbose = false; o.shellContrast = 0.03; o.lambdas = {10}; o.sweeps = 1;
    densrefine::Refiner R(beads, densrefine::makeData(q, I, s, 1), o);
    R.run();
    const double rhoP = 0.535/(0.73*1.66054), eta = 0.03/(rhoP - 0.334)*3.0/(2*2.559*std::sqrt(2.0/3.0));
    EXPECT_NEAR(R.hydrationContrast(), eta, 1e-9);
    EXPECT_NEAR(R.hydrationContrast(), 0.201, 2e-3);
}

TEST(DensrefineLambda, limitIsTheOldRuleAboveOneAndNotSmallerBelow){
    using densrefine::Refiner;
    for (double mn : {1.0, 1.7, 4.0}) EXPECT_NEAR(Refiner::selectionLimit(mn, 50), mn*(1.0 + 2.0*std::sqrt(2.0/50)), 1e-12);
    EXPECT_NEAR(Refiner::selectionLimit(0.005, 50), 0.005 + 2.0*std::sqrt(2.0/50), 1e-12);   // noise as at chi2 = 1
    EXPECT_NEAR(Refiner::selectionLimit(2.0, 0), 2.0*(1.0 + 2.0*std::sqrt(2.0)), 1e-12);      // no free points: N_free taken as 1
}

TEST(DensrefineLambda, choosesTheLargestLambdaWithinNoiseEvenWhenAllChi2AreSmall){
    using densrefine::Refiner;
    const std::vector<double> lambdas = {0, 1, 3, 10, 30, 100};
    // dsDNA, Dec 21: every chi2 far below 1; the old rule (min x (1 + ...)) kept only lambda 0, a scattered map
    const std::vector<double> dna = {0.005, 0.006, 0.012, 0.028, 0.044, 0.9};
    EXPECT_EQ(Refiner::chooseLambda(lambdas, dna, 60), 4u);        // limit 0.005 + 0.37: lambda 30
    // chi2 about 1: the larger lambdas fit worse than the noise allows
    const std::vector<double> bsa = {1.02, 1.00, 1.01, 1.05, 1.9, 3.5};
    EXPECT_EQ(Refiner::chooseLambda(lambdas, bsa, 60), 3u);        // limit 1.37: lambda 10
    EXPECT_EQ(Refiner::chooseLambda({}, {}, 60), 0u);
    EXPECT_EQ(Refiner::chooseLambda({10, 3}, {0.5, 0.5}, 60), 0u); // the largest lambda, not the last listed
}
