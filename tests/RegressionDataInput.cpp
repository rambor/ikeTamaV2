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
// Regression: every SCATTER P(r) fixture is self-consistent (header vs the P(r) curve vs the BIN lines) and PofRData
// reproduces it. Add a new pair of SCATTER files to the list to cover a new SCATTER version.
#include <support.hpp>
#include "gtest/gtest.h"
#include "TestFiles.h"
#include "sastools/PofRData.h"
#include <cmath>
#include <fstream>
#include <numeric>
#include <algorithm>
#include <filesystem>
#include <cctype>

using namespace testfiles;

namespace {
struct Curve { std::vector<double> r, P; };
Curve curveOf(const std::string &path){ Curve c; for (auto &row : dataRows(path)){ c.r.push_back(row[0]); c.P.push_back(row[1]); } return c; }
double trapz(const Curve &c, double a, double b){        // integral of the linearly interpolated P(r) over [a,b]
    double s = 0;
    for (size_t j=0; j+1<c.r.size(); j++){
        const double x0 = c.r[j], x1 = c.r[j+1]; if (x1 <= a || x0 >= b || x1 <= x0) continue;
        const double lo = std::max(a, x0), hi = std::min(b, x1), y0 = c.P[j], y1 = c.P[j+1];
        s += 0.5*((y0 + (y1-y0)*(lo-x0)/(x1-x0)) + (y0 + (y1-y0)*(hi-x0)/(x1-x0)))*(hi-lo);
    }
    return s;
}
double rgOf(const Curve &c){
    double n = 0, m = 0; for (size_t j=0; j+1<c.r.size(); j++){ const double dr = c.r[j+1]-c.r[j];
        n += 0.5*(c.P[j] + c.P[j+1])*dr; m += 0.5*(c.r[j]*c.r[j]*c.P[j] + c.r[j+1]*c.r[j+1]*c.P[j+1])*dr; }
    return std::sqrt(m/(2*n));
}
bool saysBinHeightIsMean(const std::string &path){
    std::ifstream f(path); std::string l; while (std::getline(f, l)) if (l.find("BIN HEIGHT IS THE MEAN") != std::string::npos) return true; return false;
}
}

class RegressionPofRFixtures : public ::testing::TestWithParam<std::string> {};

TEST_P(RegressionPofRFixtures, headerCurveAndBinsAgree){
    const std::string path = tests::fixture_files(GetParam());
    const Curve c = curveOf(path); ASSERT_GT(c.r.size(), 10u);
    const auto h = binHeights(path); ASSERT_GE(h.size(), 4u);
    const double w = headerValue(path, "BIN WIDTH (delta r)"), dmax = headerValue(path, " DMAX"), rg = headerValue(path, "REAL Rg");
    ASSERT_TRUE(std::isfinite(w) && std::isfinite(dmax) && std::isfinite(rg));
    EXPECT_LT(std::fabs(h.size()*w - dmax), w) << "the bins cover dmax to within one bin";
    EXPECT_NEAR(rgOf(c), rg, 0.01*rg) << "REAL Rg of the header vs the P(r) curve";
    if (saysBinHeightIsMean(path)){
        double sum = 0; for (double v : h) sum += v*w;
        const double inBins = trapz(c, 0, h.size()*w);
        EXPECT_NEAR(sum, inBins, 0.005*inBins) << "sum of height x width = integral of P(r) over the bins";
        const double hmax = *std::max_element(h.begin(), h.end());
        for (size_t i=0; i<h.size(); i++) EXPECT_NEAR(h[i], trapz(c, i*w, (i+1)*w)/w, 0.03*hmax) << "bin " << i+1 << " = mean of P(r)";
    }
}

TEST_P(RegressionPofRFixtures, pofrDataReproducesTheFile){
    const std::string path = tests::fixture_files(GetParam());
    PofRData pr(path, false, false);
    const auto h = binHeights(path); const double tot = std::accumulate(h.begin(), h.end(), 0.0);
    ASSERT_EQ(pr.getNumberOfProbabilityBins(), h.size());
    EXPECT_NEAR(pr.getBinWidth(), headerValue(path, "BIN WIDTH (delta r)"), 1e-3);
    EXPECT_NEAR(pr.getDmax(), headerValue(path, " DMAX"), 1e-3);
    EXPECT_NEAR(pr.getQmax(), headerValue(path, "QMAX"), 1e-6);
    EXPECT_NEAR(pr.getRg(), headerValue(path, "REAL Rg"), 1e-3);
    for (size_t i=0; i<h.size(); i++) EXPECT_NEAR(pr.getProbabilityPerBin((int)i), h[i]/tot, 1e-6);
    // model P(r) binning: the centre of each bin falls in that bin
    for (size_t i=0; i<h.size(); i++) EXPECT_EQ(pr.convertToBin((float)((i+0.5)*pr.getBinWidth())), (int)i);
}

// every SCATTER P(r) file in tests/fixtures (*_pr.dat with BIN lines and a BIN WIDTH (delta r) header): a new SCATTER
// file dropped into fixtures is checked without editing this list
static std::vector<std::string> scatterPrFixtures(){
    std::vector<std::string> names;
    const std::filesystem::path dir = std::filesystem::path(tests::fixture_files("BSA_b_v2_pr.dat")).parent_path();
    for (auto &e : std::filesystem::directory_iterator(dir)){
        const std::string n = e.path().filename().string();
        if (n.size() < 7 || n.compare(n.size()-7, 7, "_pr.dat") != 0) continue;
        if (binHeights(e.path().string()).size() >= 4 && std::isfinite(headerValue(e.path().string(), "BIN WIDTH (delta r)"))) names.push_back(n);
    }
    std::sort(names.begin(), names.end());
    return names;
}
static std::string fixtureName(const ::testing::TestParamInfo<std::string> &info){
    std::string n = info.param; for (auto &c : n) if (!std::isalnum((unsigned char)c)) c = '_'; return n;
}
INSTANTIATE_TEST_SUITE_P(SCATTER, RegressionPofRFixtures, ::testing::ValuesIn(scatterPrFixtures()), fixtureName);

TEST(RegressionPofRFixtureList, coversTheBSAFiles){
    const auto names = scatterPrFixtures();
    EXPECT_NE(std::find(names.begin(), names.end(), "BSA_b_v2_pr.dat"), names.end());
    EXPECT_GE(names.size(), 2u);
}
