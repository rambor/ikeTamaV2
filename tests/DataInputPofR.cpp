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
// Data input: P(r) files from SCATTER as Iketama reads them (SASTools PofRData).
//   - header values, Shannon bins and bin width (the bead lattice is binWidth*sqrt(3)/6)
//   - label matching (summary lines, lower case, CRLF), units, unbinned P(r), errors
//   - distance -> bin conversion used for every model P(r)
#include <support.hpp>
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "sastools/PofRData.h"
#include <cmath>
#include <numeric>
#include <algorithm>
#include <stdexcept>

using namespace testfiles;

namespace {
PofRData load(const std::string &path, bool nm = false){ return PofRData(path, nm, false); }   // no _norm.txt
double sumProb(PofRData &d){ double s = 0; for (unsigned i=0; i<d.getNumberOfProbabilityBins(); i++) s += d.getProbabilityPerBin(i); return s; }
PrSpec bsaSpec(){ PrSpec s; s.heights = bsaHeights(); for (int i=0; i<=30; i++) s.curve.push_back({3.1*i, i < 29 ? 1e-3*std::sin(M_PI*i/29.0) : 0.0}); return s; }
}

// ---------------------------------------------------------------- current SCATTER file (fixture BSA_b_v2_pr.dat)
class PofRBSAv2 : public ::testing::Test {
protected:
    std::string path = tests::fixture_files("BSA_b_v2_pr.dat");
    PofRData pr = load(path);
};

TEST_F(PofRBSAv2, headerValues){
    EXPECT_NEAR(pr.getDmax(), 88.0, 1e-4);
    EXPECT_NEAR(pr.getQmax(), 0.354396, 1e-6);
    EXPECT_NEAR(pr.getVolume(), 125381, 0.5);
    EXPECT_NEAR(pr.getRg(), 28.05, 1e-3);
    EXPECT_NEAR(pr.getIzero(), 6.289, 1e-4);
    EXPECT_NEAR(pr.getRave(), 36.684, 1e-3);
    EXPECT_TRUE(pr.getIsPr());
    EXPECT_EQ(pr.getTotal(), 30u);                          // r, P(r) data lines
}

TEST_F(PofRBSAv2, binWidthIsPiOverQmaxAndMatchesHeader){
    EXPECT_NEAR(pr.getBinWidth(), M_PI/0.354396, 1e-3);
    EXPECT_NEAR(pr.getBinWidth(), headerValue(path, "BIN WIDTH (delta r)"), 1e-3);
    EXPECT_NEAR(pr.getHeaderBinWidth(), 8.8646, 1e-4);
}

TEST_F(PofRBSAv2, shannonBinsComeFromTheFile){
    EXPECT_EQ(pr.getTotalNumberBins(), 10u);
    EXPECT_EQ(pr.getShannonBins(), 10u);
    EXPECT_EQ(pr.getNumberOfProbabilityBins(), 10u);
    const double ns = pr.getDmax()*pr.getQmax()/M_PI;      // 9.93
    EXPECT_TRUE(pr.getShannonBins() == (unsigned)std::floor(ns) || pr.getShannonBins() == (unsigned)std::ceil(ns));
    EXPECT_NEAR(pr.getNSDmax(), 10*pr.getBinWidth(), 1e-3);  // distance covered by the bins
    EXPECT_GE(pr.getNSDmax(), pr.getDmax());
}

TEST_F(PofRBSAv2, probabilitiesAreNormalizedBinHeights){
    const auto h = binHeights(path); ASSERT_EQ(h.size(), 10u);
    const double tot = std::accumulate(h.begin(), h.end(), 0.0);
    EXPECT_NEAR(sumProb(pr), 1.0, 1e-5);
    for (unsigned i=0; i<10; i++) EXPECT_NEAR(pr.getProbabilityPerBin(i), h[i]/tot, 1e-6) << "bin " << i;
    for (unsigned i=0; i<10; i++) EXPECT_FLOAT_EQ(pr.getProbabilityPerBin()[i], pr.getProbabilityPerBin(i));
}

TEST_F(PofRBSAv2, beadRadiusUsedByIketama){
    // main.cpp: bead_radius = binWidth*sqrt(3)/6, lattice spacing 2r (refined_density_beads.pdb: EDGE RADIUS 2.559)
    EXPECT_NEAR(pr.getBinWidth()*std::sqrt(3.0)/6.0, 2.559, 1e-3);
}

TEST_F(PofRBSAv2, copyAndMoveKeepEverything){
    PofRData copy(pr);
    EXPECT_EQ(copy.getDmax(), pr.getDmax()); EXPECT_EQ(copy.getQmax(), pr.getQmax());
    EXPECT_EQ(copy.getBinWidth(), pr.getBinWidth()); EXPECT_EQ(copy.getShannonBins(), pr.getShannonBins());
    EXPECT_EQ(copy.getHeaderBinWidth(), pr.getHeaderBinWidth());
    for (unsigned i=0; i<10; i++) EXPECT_EQ(copy.getProbabilityPerBin(i), pr.getProbabilityPerBin(i));
    PofRData moved(std::move(copy));
    EXPECT_EQ(moved.getRg(), pr.getRg()); EXPECT_EQ(moved.getRgSigma(), pr.getRgSigma());
    EXPECT_EQ(moved.getNumberOfProbabilityBins(), 10u); EXPECT_EQ(moved.getBinWidth(), pr.getBinWidth());
    PofRData assigned = load(tests::fixture_files("BSA_b_v1_pr.dat")); assigned = pr;
    EXPECT_EQ(assigned.getDmax(), pr.getDmax()); EXPECT_EQ(assigned.getBinWidth(), pr.getBinWidth());
}

// ---------------------------------------------------------------- older SCATTER files
TEST(PofRLegacy, bsaV1FloorBinsAtPiOverQmax){
    // dmax 90.5, qmax 0.370884: dmax*qmax/pi = 10.68, SCATTER wrote 10 bins of pi/qmax = 8.4706 A
    const std::string path = tests::fixture_files("BSA_b_v1_pr.dat"); PofRData pr = load(path);
    EXPECT_NEAR(pr.getDmax(), 90.5, 1e-4);
    EXPECT_EQ(pr.getShannonBins(), 10u);
    EXPECT_NEAR(pr.getBinWidth(), 8.4706, 1e-3);
    EXPECT_NEAR(pr.getBinWidth(), M_PI/pr.getQmax(), 1e-3);
}

TEST(PofRLegacy, ribosome30SUsesTheBinWidthInTheHeader){
    // old SCATTER: 19 bins of dmax/19 = 12.7895 A (pi/qmax would be 14.28 A and put every distance in the wrong bin)
    const std::string path = tests::fixture_files("30S_0p22_pr.dat"); PofRData pr = load(path);
    EXPECT_NEAR(pr.getDmax(), 243, 1e-4);
    EXPECT_NEAR(pr.getQmax(), 0.22, 1e-6);
    EXPECT_EQ(pr.getShannonBins(), 19u);
    EXPECT_NEAR(pr.getBinWidth(), 12.7895, 1e-3);
    EXPECT_NEAR(pr.getNSDmax(), 243, 0.01);
    EXPECT_NEAR(pr.getRave(), 85.892, 0.001);
    EXPECT_NEAR(sumProb(pr), 1.0, 1e-5);
}

TEST(PofRLegacy, ribosome30SLowerCaseLabels){
    // 30S_case_pr.dat: "REAL rg", "bin_2" ... ; same numbers as 30S_0p22_pr.dat where the bins are present
    PofRData a = load(tests::fixture_files("30S_0p22_pr.dat")), b = load(tests::fixture_files("30S_case_pr.dat"));
    EXPECT_EQ(a.getDmax(), b.getDmax()); EXPECT_EQ(a.getQmax(), b.getQmax());
    EXPECT_NEAR(b.getRg(), 66.43, 1e-3);
    EXPECT_EQ(a.getBinWidth(), b.getBinWidth());
}

// ---------------------------------------------------------------- label matching
TEST(PofRLabels, summaryLinesDoNotReplaceDmaxOrQmax){
    // SHANNON NUMBER (QMAX*DMAX/PI) : 9.93 and BIN WIDTH (PI/QMAX) : 8.8646 once set dmax = 9.93 and qmax = 8.86
    for (int where=0; where<2; where++){
        PrSpec s = bsaSpec(); (where ? s.summaryAfter : s.summaryBefore) = true;
        PofRData pr = load(writePr(where ? "summary_after_pr.dat" : "summary_before_pr.dat", s));
        EXPECT_NEAR(pr.getDmax(), 88.0, 1e-4) << (where ? "after" : "before");
        EXPECT_NEAR(pr.getQmax(), 0.354396, 1e-6);
        EXPECT_NEAR(pr.getBinWidth(), 8.8646, 1e-3);
        EXPECT_EQ(pr.getShannonBins(), 10u);
    }
}

TEST(PofRLabels, lowerCaseLabels){
    PrSpec s = bsaSpec(); s.lowercase = true;
    PofRData pr = load(writePr("lowercase_pr.dat", s));
    EXPECT_NEAR(pr.getDmax(), 88.0, 1e-4); EXPECT_NEAR(pr.getQmax(), 0.354396, 1e-6);
    EXPECT_EQ(pr.getShannonBins(), 10u); EXPECT_NEAR(pr.getRg(), 28.05, 1e-3);
}

TEST(PofRLabels, windowsLineEndings){
    PrSpec s = bsaSpec(); PofRData a = load(writePr("lf_pr.dat", s));
    s.crlf = true;        PofRData b = load(writePr("crlf_pr.dat", s));
    EXPECT_EQ(a.getDmax(), b.getDmax()); EXPECT_EQ(a.getQmax(), b.getQmax()); EXPECT_EQ(a.getBinWidth(), b.getBinWidth());
    EXPECT_EQ(a.getTotal(), b.getTotal()); EXPECT_EQ(a.getShannonBins(), b.getShannonBins());
    for (unsigned i=0; i<10; i++) EXPECT_FLOAT_EQ(a.getProbabilityPerBin(i), b.getProbabilityPerBin(i));
}

TEST(PofRLabels, noHeaderBinWidthFallsBackToPiOverQmax){
    PrSpec s = bsaSpec(); s.headerWidth = 0;
    PofRData pr = load(writePr("no_delta_r_pr.dat", s));
    EXPECT_EQ(pr.getHeaderBinWidth(), 0.0f);
    EXPECT_NEAR(pr.getBinWidth(), M_PI/0.354396, 1e-4);
}

TEST(PofRLabels, floorAndCeilBinCounts){
    // dmax*qmax/pi = 9.93: SCATTER may write 9 (floor) or 10 (ceil) bins; the count is taken from the file
    for (int n : {9, 10}){
        PrSpec s = bsaSpec(); s.heights.resize(n);
        PofRData pr = load(writePr("bins" + std::to_string(n) + "_pr.dat", s));
        EXPECT_EQ(pr.getShannonBins(), (unsigned)n); EXPECT_NEAR(sumProb(pr), 1.0, 1e-5);
        EXPECT_NEAR(pr.getNSDmax(), n*pr.getBinWidth(), 1e-3);
    }
}

TEST(PofRUnits, nanometreFileConvertsToAngstrom){
    PrSpec s = bsaSpec(); s.dmax /= 10; s.qmax *= 10; s.headerWidth /= 10; s.rg /= 10; s.rave /= 10; s.volume /= 1000;
    for (auto &p : s.curve) p.first /= 10;
    PofRData nm = load(writePr("nm_pr.dat", s), true), A = load(writePr("A_pr.dat", bsaSpec()));
    EXPECT_NEAR(nm.getDmax(), A.getDmax(), 1e-3);
    EXPECT_NEAR(nm.getQmax(), A.getQmax(), 1e-6);
    EXPECT_NEAR(nm.getBinWidth(), A.getBinWidth(), 1e-3);
    EXPECT_NEAR(nm.getRg(), A.getRg(), 1e-3);
    EXPECT_NEAR(nm.getVolume(), A.getVolume(), 1.0);
    EXPECT_NEAR(nm.getXDataAt(5), A.getXDataAt(5), 1e-3);
    for (unsigned i=0; i<10; i++) EXPECT_NEAR(nm.getProbabilityPerBin(i), A.getProbabilityPerBin(i), 1e-6);
}

// ---------------------------------------------------------------- P(r) without BIN lines: Shannon binning by Iketama
TEST(PofRUnbinned, sphereBinsAreExactIntegrals){
    const double R = 30, qmax = 0.30;                       // dmax 60: dmax*qmax/pi = 5.73 -> 6 bins of pi/qmax
    PrSpec s; s.dmax = 2*R; s.qmax = qmax; s.headerWidth = 0;
    for (int i=0; i<=240; i++){ const double r = 0.25*i; s.curve.push_back({r, spherePr(r, R)}); }
    PofRData pr = load(writePr("sphere_pr.dat", s));
    const double w = M_PI/qmax;
    ASSERT_EQ(pr.getShannonBins(), 6u);
    EXPECT_NEAR(pr.getBinWidth(), w, 1e-4);
    EXPECT_EQ(pr.getTotalNumberBins(), 0u);
    double tot = spherePrIntegral(0, 2*R, R);
    for (unsigned i=0; i<6; i++) EXPECT_NEAR(pr.getProbabilityPerBin(i), spherePrIntegral(i*w, (i+1)*w, R)/tot, 2e-4) << "bin " << i;
    EXPECT_NEAR(sumProb(pr), 1.0, 1e-5);
}

TEST(PofRUnbinned, unsortedDataGiveTheSameBins){
    const double R = 30; PrSpec s; s.dmax = 60; s.qmax = 0.3; s.headerWidth = 0;
    for (int i=0; i<=240; i++){ const double r = 0.25*i; s.curve.push_back({r, spherePr(r, R)}); }
    PofRData a = load(writePr("sorted_pr.dat", s));
    std::reverse(s.curve.begin(), s.curve.end());
    PofRData b = load(writePr("reversed_pr.dat", s));
    for (unsigned i=0; i<a.getNumberOfProbabilityBins(); i++) EXPECT_NEAR(a.getProbabilityPerBin(i), b.getProbabilityPerBin(i), 1e-6);
}

// ---------------------------------------------------------------- errors
TEST(PofRErrors, missingFileThrows){
    EXPECT_THROW(load(tempPath("does_not_exist_pr.dat")), std::invalid_argument);
}
TEST(PofRErrors, missingQmaxThrows){
    PrSpec s = bsaSpec(); s.writeQmax = false;
    EXPECT_THROW(load(writePr("no_qmax_pr.dat", s)), std::invalid_argument);
}
TEST(PofRErrors, missingDmaxThrows){
    PrSpec s = bsaSpec(); s.writeDmax = false;
    EXPECT_THROW(load(writePr("no_dmax_pr.dat", s)), std::invalid_argument);
}
TEST(PofRErrors, zeroOrNegativeBinHeightThrows){
    for (double bad : {0.0, -1e-4}){
        PrSpec s = bsaSpec(); s.heights[4] = bad;
        EXPECT_THROW(load(writePr("bad_bin_pr.dat", s)), std::invalid_argument) << bad;
    }
}
TEST(PofRErrors, tooFewShannonBinsThrows){
    // Iketama needs at least 4 Shannon bins: dmax*qmax/pi = 3.34 (4 bins) is accepted, 2.86 (3 bins) is not
    PrSpec ok; ok.dmax = 35; ok.qmax = 0.3; ok.headerWidth = 0;
    for (int i=0; i<=70; i++){ const double r = 0.5*i; ok.curve.push_back({r, spherePr(r, 17.5)}); }
    EXPECT_NO_THROW(load(writePr("four_bins_pr.dat", ok)));
    PrSpec s; s.dmax = 30; s.qmax = 0.3; s.headerWidth = 0;
    for (int i=0; i<=60; i++){ const double r = 0.5*i; s.curve.push_back({r, spherePr(r, 15.0)}); }
    EXPECT_THROW(load(writePr("few_bins_pr.dat", s)), std::invalid_argument);
}
TEST(PofRErrors, tooFewDataLinesThrows){
    PrSpec s = bsaSpec(); s.curve.resize(5);
    EXPECT_THROW(load(writePr("short_pr.dat", s)), std::invalid_argument);
}

// ---------------------------------------------------------------- distance -> bin (model P(r) of every bead model)
class PofRBins : public PofRBSAv2 {};

TEST_F(PofRBins, binEdgesFollowLowerExclusiveUpperInclusive){
    const float w = (float)pr.getBinWidth();
    EXPECT_EQ(pr.convertToBin(0.0f), 0);
    EXPECT_EQ(pr.convertToBin(0.01f), 0);
    for (int k=1; k<=10; k++){
        EXPECT_EQ(pr.convertToBin(k*w), k-1) << "upper edge of bin " << k-1;        // lower < d <= upper
        EXPECT_EQ(pr.convertToBin((k-0.5f)*w), k-1);
        EXPECT_EQ(pr.convertToBin(k*w + 1e-3f*w), k) << "just past edge " << k;
    }
    EXPECT_GE(pr.convertToBin(pr.getNSDmax() + 1.0f), 10);                          // beyond the bins
}

TEST_F(PofRBins, latticeDistancesBinTheSameWayInBothConverters){
    // HCP lattice of the bead models: d^2 = (a^2/3) k for integer k; both converters must agree
    const double a = 2*pr.getBinWidth()*std::sqrt(3.0)/6.0;
    int checked = 0;
    for (int k=1; k<=3*120*120/ (int)(a*a) + 3; k++){
        const float d = (float)(a*std::sqrt(k/3.0)); if (d > 1.3f*pr.getNSDmax()) break;
        EXPECT_EQ((unsigned)pr.convertToBin(d), pr.convertToBinUnsignedInt(d)) << "d = " << d; checked++;
    }
    EXPECT_GT(checked, 100);
}
