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
// Data input: I(q) (_sx.dat) files from SCATTER as Iketama reads them (SASTools IofQData), as used by --cemap:
//   IofQData(sx, false); extractData(); makeWorkingSet(); getWorkingSet() / getWorkingSetSmoothed()
// Tests named DISABLED_* document present behaviour that densrefine depends on and that should change; enable
// them when IofQData is fixed (see the notes on each).
#include <support.hpp>
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "sastools/IofQData.h"
#include "sastools/PofRData.h"
#include <algorithm>
#include <cmath>
#include <set>

using namespace testfiles;

namespace {
IofQData loadIq(const std::string &path){ IofQData d(path, false); d.extractData(); return d; }
}

class IofQBSAv2 : public ::testing::Test {
protected:
    std::string path = tests::fixture_files("BSA_b_v2_sx.dat");
    IofQData iq = loadIq(path);
    std::vector<std::vector<double>> rows = dataRows(path);
};

TEST_F(IofQBSAv2, readsEveryDataLine){
    ASSERT_EQ(rows.size(), 1227u);
    EXPECT_EQ(iq.getTotal(), 1227u);
    for (unsigned i : {0u, 1u, 600u, 1226u}){
        EXPECT_FLOAT_EQ(iq.getXDataAt(i), (float)rows[i][0]);
        EXPECT_FLOAT_EQ(iq.getYDataAt(i), (float)rows[i][1]);
        EXPECT_FLOAT_EQ(iq.getSigmaAt(i), (float)rows[i][2]);
    }
}

TEST_F(IofQBSAv2, qRangeAndDmax){
    EXPECT_FLOAT_EQ(iq.getQmin(), (float)rows.front()[0]);
    EXPECT_FLOAT_EQ(iq.getQmax(), (float)rows.back()[0]);       // qmax = last q, not the header QMAX
    EXPECT_NEAR(iq.getDmax(), 88.0, 1e-4);
    EXPECT_FALSE(iq.getIsPr());
}

TEST_F(IofQBSAv2, workingSetIsASortedSubsetOfTheData){
    iq.makeWorkingSet();
    const auto &ws = iq.getWorkingSet(); const auto &sm = iq.getWorkingSetSmoothed();
    ASSERT_FALSE(ws.empty());
    ASSERT_EQ(ws.size(), sm.size());
    EXPECT_EQ(iq.getTotalInWorkingSet(), ws.size());
    EXPECT_LE(ws.size(), rows.size());
    for (size_t i=0; i<ws.size(); i++){
        const auto idx = ws[i].getIndex(); ASSERT_LT(idx, rows.size());
        if (i) { EXPECT_GT(ws[i].getQ(), ws[i-1].getQ()); }
        EXPECT_FLOAT_EQ(ws[i].getQ(), (float)rows[idx][0]);
        EXPECT_FLOAT_EQ(ws[i].getI(), (float)rows[idx][1]);
        EXPECT_FLOAT_EQ(ws[i].getSigma(), (float)rows[idx][2]);
        // the smoothed set: same q and sigma, I = 4th column (I_calc from the P(r) fit)
        EXPECT_FLOAT_EQ(sm[i].getQ(), ws[i].getQ());
        EXPECT_FLOAT_EQ(sm[i].getSigma(), ws[i].getSigma());
        EXPECT_FLOAT_EQ(sm[i].getI(), (float)rows[idx][3]);
    }
}

TEST_F(IofQBSAv2, workingSetSamplesEveryShannonChannel){
    iq.makeWorkingSet();
    const double dq = M_PI/iq.getDmax(); const int channels = (int)std::ceil(iq.getQmax()*iq.getDmax()/M_PI);
    std::set<int> seen; for (auto &d : iq.getWorkingSet()) seen.insert((int)std::lround(d.getQ()/dq));
    for (int c=1; c<channels; c++) EXPECT_TRUE(seen.count(c)) << "Shannon channel " << c << " (q = " << c*dq << ") has no working point";
}

TEST_F(IofQBSAv2, allDataAsWorkingSet){
    iq.setAllDataToWorkingSet();
    EXPECT_EQ(iq.getWorkingSet().size(), 1227u);
    EXPECT_FLOAT_EQ(iq.getWorkingSetSmoothed()[17].getI(), (float)rows[17][3]);
}

TEST_F(IofQBSAv2, matchesItsPofRFile){
    // the _sx and _pr files of one SCATTER run describe the same particle
    PofRData pr(tests::fixture_files("BSA_b_v2_pr.dat"), false, false);
    EXPECT_NEAR(iq.getDmax(), pr.getDmax(), 1e-4);
    EXPECT_NEAR(iq.getQmax(), pr.getQmax(), 0.02*pr.getQmax());   // last q (0.3497) vs header QMAX (0.3544)
}

// ---------------------------------------------------------------- synthetic files
TEST(IofQLabels, summaryLinesDoNotReplaceDmax){
    IqSpec s = sphereIq(); s.summaryLines = true;
    IofQData iq = loadIq(writeIq("summary_sx.dat", s));
    EXPECT_NEAR(iq.getDmax(), 60.0, 1e-4);
    EXPECT_NEAR(iq.getQmax(), s.q.back(), 1e-6);
    EXPECT_EQ(iq.getTotal(), s.q.size());
}

TEST(IofQColumns, missingFourthColumnUsesTheMeasuredIntensity){
    IqSpec s = sphereIq(50);
    std::ofstream f(tempPath("three_col_sx.dat"));
    f << "REMARK 265                          DMAX : 60.0 (Angstroms) \n";
    for (size_t i=0; i<s.q.size(); i++) f << s.q[i] << "\t" << s.I[i] << "\t" << s.s[i] << "\n";
    f.close();
    IofQData iq = loadIq(tempPath("three_col_sx.dat")); iq.setAllDataToWorkingSet();
    ASSERT_EQ(iq.getWorkingSetSmoothed().size(), 50u);
    for (size_t i=0; i<50; i++) EXPECT_FLOAT_EQ(iq.getWorkingSetSmoothed()[i].getI(), iq.getWorkingSet()[i].getI());
}

// ---------------------------------------------------------------- working set, copies and moves
TEST(IofQWorkingSet, sameSeedSameWorkingSet){
    // --cemap seeds the working set (densrefine::Options::seed), so densrefine sees the same I(q) points every run
    IofQData a = loadIq(tests::fixture_files("BSA_b_v2_sx.dat")), b = loadIq(tests::fixture_files("BSA_b_v2_sx.dat"));
    a.setSeed(1); b.setSeed(1); a.makeWorkingSet(); b.makeWorkingSet();
    ASSERT_EQ(a.getWorkingSet().size(), b.getWorkingSet().size());
    for (size_t i=0; i<a.getWorkingSet().size(); i++) EXPECT_EQ(a.getWorkingSet()[i].getIndex(), b.getWorkingSet()[i].getIndex());
    IofQData c = loadIq(tests::fixture_files("BSA_b_v2_sx.dat")); c.setSeed(2); c.makeWorkingSet();
    bool differs = c.getWorkingSet().size() != a.getWorkingSet().size();
    for (size_t i=0; !differs && i<c.getWorkingSet().size(); i++) differs = c.getWorkingSet()[i].getIndex() != a.getWorkingSet()[i].getIndex();
    EXPECT_TRUE(differs) << "a different seed should give a different subset";
}

TEST(IofQWorkingSet, noDmaxIsAnErrorUntilDmaxIsSet){
    IqSpec s = sphereIq(); s.writeDmax = false;
    IofQData iq = loadIq(writeIq("no_dmax_sx.dat", s));
    EXPECT_EQ(iq.getDmax(), 0.0);
    EXPECT_THROW(iq.makeWorkingSet(), std::invalid_argument);       // was: an empty working set
    iq.setDmax(60.0f); iq.setSeed(1); iq.makeWorkingSet();          // main.cpp --cemap: dmax from the P(r) file
    EXPECT_FALSE(iq.getWorkingSet().empty());
}

TEST(IofQWorkingSet, missingOrEmptyFileThrows){
    EXPECT_THROW(loadIq(tempPath("no_such_sx.dat")), std::invalid_argument);
    { std::ofstream f(tempPath("empty_sx.dat")); f << "REMARK 265 DMAX : 60.0\n"; }
    EXPECT_THROW(loadIq(tempPath("empty_sx.dat")), std::invalid_argument);
}

TEST(IofQCopy, moveKeepsEverything){
    IofQData a = loadIq(tests::fixture_files("BSA_b_v2_sx.dat")); a.setSeed(3); a.makeWorkingSet();
    const float rg = a.getRg(), sig = a.getRgSigma(); const size_t n = a.getWorkingSet().size();
    ASSERT_GT(sig, 0.0f);
    IofQData b = std::move(a);
    EXPECT_FLOAT_EQ(b.getRg(), rg); EXPECT_FLOAT_EQ(b.getRgSigma(), sig);     // move assignment set rg_sigma = rg
    EXPECT_EQ(b.getWorkingSet().size(), n); EXPECT_EQ(b.getFilename(), "BSA_b_v2_sx.dat");
}

TEST(IofQCopy, copiesOwnTheirFileAndScore){
    // a member-wise copy shared FileClass and Score with the original and both destructors deleted them
    auto *a = new IofQData(tests::fixture_files("BSA_b_v2_sx.dat"), false); a->extractData(); a->setSeed(1); a->makeWorkingSet();
    a->setScoringFunction(12);
    IofQData copy(*a); IofQData assigned; assigned = *a;
    IofQData *cloned = a->clone();
    delete a;                                                         // the copies must still be usable
    EXPECT_EQ(copy.getFilename(), "BSA_b_v2_sx.dat"); EXPECT_EQ(assigned.getFilename(), "BSA_b_v2_sx.dat");
    EXPECT_EQ(cloned->getFilename(), "BSA_b_v2_sx.dat");
    EXPECT_EQ(copy.getWorkingSet().size(), assigned.getWorkingSet().size());
    delete cloned;                                                    // (run under -fsanitize=address: no double free)
}
