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
// Regression: densrefine on BSA_b (SCATTER files -> PofRData/IofQData -> Refiner -> maps), the volume map and the
// mass map (66.4 kDa, hydration shell 0.03 e/A^3), following DensityMapper::refineModelDensity.
// Fixture BSA_b_v2_aligned_set.pdb is a stand-in aligned set whose KDE reproduces the densrefine start map of the
// BSA_b runs. All I(q) points are used (setAllDataToWorkingSet) so that the run is deterministic.
// Reference (sweeps 30, seed 1): see the limits below; crystal (4F5S) Rg on the same lattice 27.0-27.1 A.
#include <support.hpp>
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "../src/DensityRefiner.h"
#include "sastools/IofQData.h"
#include "sastools/PofRData.h"
#include <cmath>
#include <cstring>
#include <fstream>
#include <iterator>
#include <memory>

using namespace testfiles;

namespace {
struct DensrefineRun { densrefine::LambdaResult chosen; double eta = 0, target = 0; std::string prefix; };

DensrefineRun refine(double massKDa, double shellContrast, const std::string &prefix){
    PofRData pr(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    IofQData iq(tests::fixture_files("BSA_b_v2_sx.dat"), false); iq.extractData(); iq.setAllDataToWorkingSet();
    std::vector<double> q, I, s; for (auto &d : iq.getWorkingSet()){ q.push_back(d.getQ()); I.push_back(d.getI()); s.push_back(d.getSigma()); }
    std::vector<densrefine::V3> beads; { std::ifstream f(tests::fixture_files("BSA_b_v2_aligned_set.pdb")); std::string l;
        while (std::getline(f, l)) if (l.rfind("ATOM", 0) == 0) beads.push_back({std::atof(l.substr(30,8).c_str()), std::atof(l.substr(38,8).c_str()), std::atof(l.substr(46,8).c_str())}); }
    densrefine::Options o; o.spacing = 2*2.559; o.massKDa = massKDa; o.shellContrast = shellContrast; o.sweeps = 30; o.seed = 1; o.verbose = false;
    densrefine::Refiner R(beads, densrefine::makeData(q, I, s, densrefine::rebinForShannon(q, pr.getDmax(), o.pointsPerShannon)), o);
    std::vector<double> prob; for (unsigned b=0; b<pr.getNumberOfProbabilityBins(); b++) prob.push_back(pr.getProbabilityPerBin(b));
    R.setPrTarget(prob, [&pr](double d){ return (int)pr.convertToBin((float)d); });
    R.run(); R.write(tempPath(prefix));
    DensrefineRun r; r.chosen = R.chosen(); r.eta = R.hydrationContrast(); r.prefix = tempPath(prefix);
    r.target = o.specvol*1.66054*massKDa*1000.0/(std::pow(o.spacing, 3)/std::sqrt(2.0));
    return r;
}

int countAtoms(const std::string &fn){ std::ifstream f(fn); std::string l; int n = 0; while (std::getline(f, l)) if (l.rfind("ATOM", 0) == 0) n++; return n; }

void expectValidMRC(const std::string &fn, double voxel){
    std::ifstream f(fn, std::ios::binary); ASSERT_TRUE(f.good()) << fn;
    std::vector<unsigned char> b{std::istreambuf_iterator<char>(f), {}}; ASSERT_GE(b.size(), 1024u);
    auto I = [&](int w){ int32_t v; std::memcpy(&v, &b[4*(w-1)], 4); return v; };
    auto F = [&](int w){ float v; std::memcpy(&v, &b[4*(w-1)], 4); return v; };
    EXPECT_EQ(b.size(), 1024u + 4u*(size_t)I(1)*I(2)*I(3)) << fn;
    EXPECT_EQ(I(4), 2); EXPECT_EQ(std::string((const char*)&b[208], 4), "MAP ");
    EXPECT_NEAR(F(11)/I(8), voxel, 1e-3);
    for (int k=0; k<3; k++) EXPECT_NEAR(F(50+k), I(5+k)*voxel, 1e-2);
    EXPECT_GT(F(21), 0.0f);                                           // some density
}
}

class RegressionDensrefineBSA : public ::testing::Test {
protected:
    static std::unique_ptr<DensrefineRun> volume, mass;
    static void SetUpTestSuite(){
        PofRData pr(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
        volume.reset(new DensrefineRun(refine(pr.getVolume()/1600.0, 0.0, "reg_volume")));     // main.cpp: kDa = Porod / 1600
        mass.reset(new DensrefineRun(refine(66.4, 0.03, "reg_mass")));
    }
};
std::unique_ptr<DensrefineRun> RegressionDensrefineBSA::volume, RegressionDensrefineBSA::mass;

TEST_F(RegressionDensrefineBSA, volumeMapFitsAndKeepsTheSAXSRg){
    EXPECT_EQ(volume->eta, 0.0);                                     // scanned: hydrated prior -> no shell
    EXPECT_LT(volume->chosen.chiF, 8.0);
    EXPECT_GT(volume->chosen.dw, 0.5);
    EXPECT_NEAR(volume->chosen.rg, 28.1, 0.6);                       // REAL Rg 28.05
}

TEST_F(RegressionDensrefineBSA, massMapFitsAsWellWithAProteinRg){
    EXPECT_NEAR(mass->eta, 0.201, 2e-3);
    EXPECT_LT(mass->chosen.chiF, 8.0);
    EXPECT_LT(mass->chosen.chiF, 1.5*volume->chosen.chiF);           // a rigid protein: one state explains I(q)
    EXPECT_GT(mass->chosen.rg, 25.0);
    EXPECT_LT(mass->chosen.rg, volume->chosen.rg - 1.0);             // dry protein inside its hydration shell
}

TEST_F(RegressionDensrefineBSA, outputsAreWritten){
    const double voxel = 2.559;                                      // a/2
    for (const DensrefineRun *r : {volume.get(), mass.get()}){
        expectValidMRC(r->prefix + "_map.mrc", voxel);
        expectValidMRC(r->prefix + "_start_map.mrc", voxel);
        EXPECT_NEAR(countAtoms(r->prefix + "_beads.pdb"), r->target, 1.0) << "bead model = dry volume";
        EXPECT_GT(countAtoms(r->prefix + "_density.pdb"), countAtoms(r->prefix + "_beads.pdb"));
        const auto fit = dataRows(r->prefix + "_fit.dat"); EXPECT_GT(fit.size(), 40u);
        for (auto &row : fit) ASSERT_EQ(row.size(), 5u);
    }
    EXPECT_NEAR(countAtoms(mass->prefix + "_beads.pdb"), 849, 1.0);   // 80,490 A^3 / 94.8 A^3
}
