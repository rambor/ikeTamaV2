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
// Gas-phase initial model (Annealer/GasPhase.cpp) and the P(r) updates it relies on.
//   unit:       addToPr / removeFromPr give the same model P(r) with stored bins and with bins computed on the fly
//               (direct mode, universes too large to store the bins, e.g. 30S at qmax 0.316)
//   regression: a short gas phase on BSA_b returns one body of the Porod-volume bead count, fits the data, and is
//               reproducible for a given seed
#include <support.hpp>
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "../src/Anneal.h"
#include "../src/PointSetModel.h"
#include "sastools/PofRData.h"
#include <algorithm>
#include <numeric>
#include <random>
#include <functional>
#include <cfloat>

namespace {
struct BSAModel {
    PofRData data{tests::fixture_files("BSA_b_v2_pr.dat"), false, false};
    float radius = (float)(data.getBinWidth()*std::sqrt(3.0)/6.0);
    PointSetModel model{data.getDmax()*1.4f, radius};
    Anneal anneal{0.0000027f, 0.91f, 41269, "gas_test", 0.43f, 0.1f, 0.473f, 0.1f, 0.01f, 37, 0.44f, radius*2.001f};
};
}

TEST(GasPhaseUnit, removeAndAddMatchStoredAndDirectBins){
    BSAModel m;
    m.anneal.fillPrBinsAndAssignTotalBin(&m.model, &m.data);           // stored bins (BSA universe is small)
    unsigned short int * pBin = m.model.getPointerToBins(); ASSERT_NE(pBin, nullptr);
    const unsigned int N = m.model.getTotalNumberOfBeadsInUniverse(), nb = m.anneal.getMaxBin();
    std::vector<unsigned int> beads(N); std::iota(beads.begin(), beads.end(), 0u);
    std::mt19937 gen(5); std::shuffle(beads.begin(), beads.end(), gen);
    unsigned int wl = 300; std::sort(beads.begin(), beads.begin() + wl);
    std::vector<unsigned int> stored(nb), direct(nb);
    m.anneal.calculateModelPrDistribution(&beads, &stored, wl, N, &m.model); direct = stored;
    for (int t = 0; t < 40; t++){
        // remove a random bead (it is still in the sorted prefix), as GasPhase/SinglePhase do
        const unsigned int r = gen() % wl, x = beads[r];
        m.anneal.removeFromPr(x, beads, wl, pBin, N, stored);
        m.anneal.removeFromPr(x, beads, wl, nullptr, N, direct);
        ASSERT_EQ(stored, direct) << "remove " << t;
        beads.erase(beads.begin() + r); beads.push_back(x); wl--;
        // add a free point (inserted into the sorted prefix first)
        const unsigned int k = wl + gen() % (N - wl), y = beads[k];
        beads.erase(beads.begin() + k); beads.insert(std::lower_bound(beads.begin(), beads.begin() + wl, y), y); wl++;
        m.anneal.addToPr(y, beads, wl, pBin, N, stored);
        m.anneal.addToPr(y, beads, wl, nullptr, N, direct);
        ASSERT_EQ(stored, direct) << "add " << t;
    }
    std::vector<unsigned int> full(nb);
    m.anneal.calculateModelPrDistribution(&beads, &full, wl, N, &m.model);
    EXPECT_EQ(stored, full) << "incremental updates == full recount";
}

namespace {
struct GasResult { bool ok = false; unsigned int beads = 0, bodies = 0; double kl = 0; std::vector<unsigned int> set; };
GasResult runGas(unsigned long seed){
    BSAModel m; m.anneal.setRandomSeed(seed); m.anneal.setGasPhase(5.0f, 3.0f);      // short: about 4 s
    GasResult r; r.ok = m.anneal.createInitialModelGasPhase(&m.model, &m.data, testfiles::tempPath("gas_test_initial"));
    r.beads = m.model.getStartingWorkingLimit();
    std::vector<unsigned int> idx(m.model.getTotalNumberOfBeadsInUniverse()); m.model.copyStartingModelIntoVector(idx);
    std::sort(idx.begin(), idx.begin() + r.beads);
    r.set.assign(idx.begin(), idx.begin() + r.beads);
    EulerTour tour(idx.begin(), r.beads, &m.model); r.bodies = tour.getNumberOfComponents();
    std::vector<unsigned int> bins(m.anneal.getMaxBin());
    m.anneal.calculateModelPrDistribution(&idx, &bins, r.beads, m.model.getTotalNumberOfBeadsInUniverse(), &m.model);
    r.kl = m.data.getScore(bins);
    return r;
}
}

TEST(RegressionGasPhase, bsaGivesOneBodyOfThePorodBeadCount){
    const GasResult r = runGas(1);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.bodies, 1u);
    // N fixed by the Porod volume (gasAddRemove = 0): 1.05 V / (4/3 pi (r sqrt(7)/2)^3) = 810 for BSA_b_v2
    PofRData data(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    const double rl = data.getBinWidth()*std::sqrt(3.0)/6.0*std::sqrt(7.0)/2.0;
    EXPECT_EQ(r.beads, (unsigned int)std::round((unsigned int)(1.05*data.getVolume())/(4.0/3.0*M_PI*rl*rl*rl)));
    EXPECT_LT(r.kl, 3e-6);                      // CVX initial models of BSA_b: 0.9-1.6 x 10^-6
}

TEST(RegressionGasPhase, sameSeedSameModel){
    const GasResult a = runGas(7), b = runGas(7);
    EXPECT_EQ(a.set, b.set);
    EXPECT_DOUBLE_EQ(a.kl, b.kl);
}

TEST(GasPhaseUnit, gridNeighbourListsEqualAllPairs){
    // PointSetModel::populateNeighborsFromGrid replaced the all-pairs loops: same lists, same (ascending) order
    BSAModel m;
    const unsigned int N = m.model.getTotalNumberOfBeadsInUniverse(), K = m.model.getSizeOfNeighborhood(), limit = m.model.getNeighborLimit();
    const float cut = 2.001f*m.radius;
    auto bruteForce = [&](const std::function<bool(float)> & isNeighbor){
        std::vector<unsigned int> lists((size_t)K*N, limit);
        for (unsigned int n = 0; n < N; n++){ unsigned int c = 0;
            for (unsigned int k = 0; k < N; k++){ if (k == n) continue;
                if (isNeighbor((m.model.getBead(n)->getVec() - m.model.getBead(k)->getVec()).length()) && c < K) lists[(size_t)K*n + c++] = k; } }
        return lists;
    };
    auto current = [&](){ const unsigned int * p = m.model.getDirectPointerToNeighborhood(); return std::vector<unsigned int>(p, p + (size_t)K*N); };
    const std::function<bool(float)> stored = [&](float d){ return d < cut; };
    EXPECT_EQ(current(), bruteForce(stored)) << "lists built by the constructor (stored-bins test d < cut-off)";
    const std::function<bool(float)> direct = [&](float d){ return d <= cut || std::abs(1.0f - d/cut) < 100*FLT_EPSILON; };
    m.model.populateNeighborsFromGrid(direct, true);
    EXPECT_EQ(current(), bruteForce(direct)) << "direct-mode test (d <= cut-off, with tolerance)";
}

// ------------------------------------------------------------------------ pseudo-gas model (ikeTama --pgas)
namespace {
GasResult runPseudoGas(unsigned long seed, float addRemove){
    BSAModel m; m.anneal.setRandomSeed(seed);
    m.anneal.setPseudoGas(5.0f, 0.8f, 1.0f, 20.0f, 1.0e-3f);   // short: a few seconds
    m.anneal.setPseudoGasPolish(1.0f);
    m.anneal.setGasAddRemove(addRemove);
    GasResult r; r.ok = m.anneal.createModelPseudoGas(&m.model, &m.data, testfiles::tempPath("pgas_test"));
    r.beads = m.model.getStartingWorkingLimit();
    std::vector<unsigned int> idx(m.model.getTotalNumberOfBeadsInUniverse()); m.model.copyStartingModelIntoVector(idx);
    std::sort(idx.begin(), idx.begin() + r.beads);
    r.set.assign(idx.begin(), idx.begin() + r.beads);
    EulerTour tour(idx.begin(), r.beads, &m.model); r.bodies = tour.getNumberOfComponents();
    std::vector<unsigned int> bins(m.anneal.getMaxBin());
    m.anneal.calculateModelPrDistribution(&idx, &bins, r.beads, m.model.getTotalNumberOfBeadsInUniverse(), &m.model);
    r.kl = m.data.getScore(bins);
    return r;
}
double porodBeads(double fraction){
    PofRData data(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    const double rl = data.getBinWidth()*std::sqrt(3.0)/6.0*std::sqrt(7.0)/2.0;
    return fraction*data.getVolume()/(4.0/3.0*M_PI*rl*rl*rl);
}
}

TEST(RegressionPseudoGas, bsaCondensesIntoOneBodyThatFitsTheData){
    const GasResult r = runPseudoGas(1, 0.01f);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.bodies, 1u);
    EXPECT_GE(r.beads, (unsigned int)std::floor(porodBeads(0.61)));    // add/remove keeps N within 0.61 - 1.05 x Porod
    EXPECT_LE(r.beads, (unsigned int)std::ceil(porodBeads(1.05)));
    EXPECT_LT(r.kl, 3e-6);                      // full-length runs of BSA_b: 5 - 8 x 10^-7
}

TEST(RegressionPseudoGas, hullIsHeldNearTheRestraintOnThePorodVolume){
    BSAModel m; m.anneal.setRandomSeed(2);
    m.anneal.setPseudoGas(5.0f, 0.8f, 1.0f, 20.0f, 1.0e-3f); m.anneal.setPseudoGasPolish(1.0f); m.anneal.setGasAddRemove(0.01f);
    m.anneal.setPseudoGasHull(1.1f, 5.0f);                 // tighter than the default 1.3 so that it binds on BSA
    m.anneal.setPseudoGasHullRelease(1.0f, 1.0f);          // keep the restraint to the end (default: released after condensation)
    ASSERT_TRUE(m.anneal.createModelPseudoGas(&m.model, &m.data, testfiles::tempPath("pgas_hull")));
    const unsigned int wl = m.model.getStartingWorkingLimit();
    std::vector<unsigned int> idx(m.model.getTotalNumberOfBeadsInUniverse()); m.model.copyStartingModelIntoVector(idx);
    char flags[] = "qhull FA";
    const float v = m.anneal.calculateCVXHULLVolume(flags, &idx, wl, &m.model);
    EXPECT_LT(v/m.data.getVolume(), 1.2f);      // without the restraint BSA_b models reach ~1.35 V_Porod
}

TEST(RegressionPseudoGas, withoutAddRemoveTheBeadCountStaysAtEightyPercentOfPorod){
    const GasResult r = runPseudoGas(3, 0.0f);
    EXPECT_EQ(r.bodies, 1u);
    // all beads end in one body (BSA condenses completely), so none are dropped
    EXPECT_EQ(r.beads, (unsigned int)std::round(porodBeads(0.8)));
}

TEST(RegressionPseudoGas, sameSeedSameModel){
    const GasResult a = runPseudoGas(7, 0.01f), b = runPseudoGas(7, 0.01f);
    EXPECT_EQ(a.set, b.set);
    EXPECT_DOUBLE_EQ(a.kl, b.kl);
}

TEST(RegressionPseudoGas, hullRestraintIsReleasedAfterCondensation){
    // same tight cap, released (default factor 0): the body condenses as one and the hull may then relax past the cap
    BSAModel m; m.anneal.setRandomSeed(2);
    m.anneal.setPseudoGas(5.0f, 0.8f, 1.0f, 20.0f, 1.0e-3f); m.anneal.setPseudoGasPolish(1.0f); m.anneal.setGasAddRemove(0.01f);
    m.anneal.setPseudoGasHull(1.1f, 5.0f);
    m.anneal.setPseudoGasHullRelease(0.0f, 0.7f);
    testing::internal::CaptureStdout();
    const bool ok = m.anneal.createModelPseudoGas(&m.model, &m.data, testfiles::tempPath("pgas_release"));
    const std::string out = testing::internal::GetCapturedStdout();
    EXPECT_TRUE(ok);
    EXPECT_NE(out.find("HULL RELEASED"), std::string::npos);
}
