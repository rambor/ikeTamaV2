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
// Helpers for the data-input tests: SCATTER-style P(r) and I(q) files written to the gtest temp directory, and
// small readers for the reference values in a SCATTER header.
#ifndef IKETAMA_TESTFILES_H
#define IKETAMA_TESTFILES_H

#include "gtest/gtest.h"
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace testfiles {

// the 30S ribosome P(r) used by the model/annealer/objective tests (tests/fixtures); change here when the file is
// replaced by one processed with a newer SCATTER
inline const char *ribosome30SPr(){ return "30S_A6_refined_pr.dat"; }

inline std::string tempPath(const std::string &name){
    std::string d = testing::TempDir(); if (!d.empty() && d.back() != '/') d += '/';
    return d + name;
}

// a SCATTER (REMARK 265) P(r) file
struct PrSpec {
    double dmax = 88.0, qmax = 0.354396;
    double headerWidth = M_PI/0.354396;              // BIN WIDTH (delta r); <= 0: no such line
    std::vector<double> heights;                     // BIN_i heights; empty = no BIN lines (unbinned file)
    std::vector<std::pair<double,double>> curve;     // r, P(r) data lines
    double volume = 125381, rg = 28.05, rgErr = 0.1, izero = 6.289, izeroErr = 0.01, rave = 36.684;
    bool summaryBefore = false, summaryAfter = false; // SCATTER summary lines (SHANNON NUMBER (QMAX*DMAX/PI) ...)
    bool lowercase = false, crlf = false, writeDmax = true, writeQmax = true;
};

inline std::string summaryBlock(const PrSpec &s){
    char b[512];
    snprintf(b, sizeof b,
             "REMARK 265   SHANNON NUMBER (QMAX*DMAX/PI) : %.2f \n"
             "REMARK 265         BIN WIDTH (PI/QMAX) : %.4f \n"
             "REMARK 265             SHANNON BIN WIDTH : %.4f \n"
             "REMARK 265                    TOTAL BINS : %zu \n",
             s.qmax*s.dmax/M_PI, M_PI/s.qmax, M_PI/s.qmax, s.heights.size());
    return b;
}

inline std::string writePr(const std::string &name, const PrSpec &s){
    std::ostringstream o; char b[256];
    o << "REMARK 265 EXPERIMENT TYPE : X-RAY SOLUTION SCATTERING\n";
    snprintf(b, sizeof b, "REMARK 265                     REAL I(0) : %.3E \n", s.izero); o << b;
    snprintf(b, sizeof b, "REMARK 265         REAL I(0) ERROR (+/-) : %.3E \n", s.izeroErr); o << b;
    snprintf(b, sizeof b, "REMARK 265                       REAL Rg : %.3E (Angstroms)\n", s.rg); o << b;
    snprintf(b, sizeof b, "REMARK 265           REAL Rg ERROR (+/-) : %.3E (Angstroms)\n", s.rgErr); o << b;
    snprintf(b, sizeof b, "REMARK 265                        VOLUME : %.7g (Angstroms^3) \n", s.volume); o << b;
    snprintf(b, sizeof b, "REMARK 265                      REAL <r> : %.3f (Angstroms)\n", s.rave); o << b;
    if (s.summaryBefore) o << summaryBlock(s);
    if (s.writeDmax){ snprintf(b, sizeof b, "REMARK 265                          DMAX : %.1f (Angstroms) \n", s.dmax); o << b; }
    if (s.writeQmax){ snprintf(b, sizeof b, "REMARK 265   RESOLUTION LIMIT       QMAX : %.6E (Angstroms^-1) \n", s.qmax); o << b; }
    snprintf(b, sizeof b, "REMARK 265   RESOLUTION LIMIT  BIN WIDTH : %.1f (Angstroms) \n", M_PI/s.qmax); o << b;
    if (s.headerWidth > 0){ snprintf(b, sizeof b, "REMARK 265           BIN WIDTH (delta r) : %.4f \n", s.headerWidth); o << b; }
    o << "REMARK 265 R-values REPRESENT THE MID-POINT OF EACH BIN (WIDTH PI/QMAX) \n";
    o << "REMARK 265 BIN HEIGHT IS THE MEAN OF P(R) OVER THE BIN (P = 0 BEYOND DMAX) \n";
    const double w = s.headerWidth > 0 ? s.headerWidth : M_PI/s.qmax;
    for (size_t i=0; i<s.heights.size(); i++){
        snprintf(b, sizeof b, "REMARK 265       BIN_%-3zu %14.3f : %.5E \n", i+1, (i+0.5)*w, s.heights[i]); o << b;
    }
    if (s.summaryAfter) o << summaryBlock(s);
    for (auto &p : s.curve){ snprintf(b, sizeof b, "%.4E\t%.5E\t 0.00 \n", p.first, p.second); o << b; }
    std::string text = o.str();
    if (s.lowercase){
        // labels in lower case: DMAX, QMAX, Rg, BIN_
        auto lower = [&](const std::string &from, const std::string &to){ size_t p = 0; while ((p = text.find(from, p)) != std::string::npos){ text.replace(p, from.size(), to); p += to.size(); } };
        lower(" DMAX :", " dmax :"); lower(" QMAX :", " qmax :"); lower("REAL Rg :", "REAL rg :"); lower("BIN_", "bin_");
    }
    if (s.crlf){ std::string t; for (char c : text){ if (c == '\n') t += '\r'; t += c; } text.swap(t); }
    const std::string path = tempPath(name);
    std::ofstream f(path, std::ios::binary); f << text;
    return path;
}

// the BIN heights of the BSA_b_v2 fixture (SCATTER, dmax 88, qmax 0.354396)
inline std::vector<double> bsaHeights(){
    return {9.58994E-04, 5.15213E-03, 9.56487E-03, 1.17417E-02, 1.16248E-02, 8.92175E-03, 5.31009E-03, 2.37420E-03, 7.55461E-04, 1.31575E-04};
}

// sphere of radius R: P(r) ~ r^2 (1 - 3r/(4R) + r^3/(16R^3)), r <= 2R
inline double spherePr(double r, double R){ if (r < 0 || r > 2*R) return 0; const double x = r/R; return r*r*(1 - 0.75*x + x*x*x/16); }
inline double spherePrIntegral(double a, double b, double R, int n = 4000){   // Simpson
    a = std::max(0.0, a); b = std::min(2*R, b); if (b <= a) return 0;
    const double hh = (b-a)/n; double s = spherePr(a,R) + spherePr(b,R);
    for (int i=1; i<n; i++) s += (i % 2 ? 4 : 2)*spherePr(a+i*hh, R);
    return s*hh/3;
}

// a SCATTER-style I(q) file: q I sigma I_calc
struct IqSpec {
    double dmax = 88.0, qmax = 0.3544;
    std::vector<double> q, I, s, Ic;
    bool writeDmax = true, summaryLines = false;
};
inline std::string writeIq(const std::string &name, const IqSpec &s){
    std::ofstream f(tempPath(name)); char b[256];
    f << "REMARK 265 EXPERIMENT TYPE : X-RAY SOLUTION SCATTERING\n";
    f << "REMARK 265                       RECI Rg : 2.830E+01 (Angstroms)\n";
    f << "REMARK 265           RECI Rg ERROR (+/-) : 2.813E-01 \n";
    f << "REMARK 265                     RECI I(0) : 6.398E+00 \n";
    f << "REMARK 265         RECI I(0) ERROR (+/-) : 1.269E-02 \n";
    if (s.summaryLines){ snprintf(b, sizeof b, "REMARK 265   SHANNON NUMBER (QMAX*DMAX/PI) : %.2f \nREMARK 265         BIN WIDTH (PI/QMAX) : %.4f \n", s.qmax*s.dmax/M_PI, M_PI/s.qmax); f << b; }
    if (s.writeDmax){ snprintf(b, sizeof b, "REMARK 265                          DMAX : %.1f (Angstroms) \n", s.dmax); f << b; }
    snprintf(b, sizeof b, "REMARK 265   RESOLUTION LIMIT       QMAX : %.6E (Angstroms^-1) \n", s.qmax); f << b;
    if (s.summaryLines) f << "REMARK 265 BIN HEIGHT IS THE MEAN OF P(R) OVER THE BIN (P = 0 BEYOND DMAX) \n";
    for (size_t i=0; i<s.q.size(); i++){ snprintf(b, sizeof b, "%.5E\t%.5E\t%.5E\t%.5E\n", s.q[i], s.I[i], s.s[i], s.Ic[i]); f << b; }
    return tempPath(name);
}
// smooth synthetic I(q): sphere-like Guinier decay, sigma 2%; I_calc = noise-free curve
inline IqSpec sphereIq(int n = 400, double qmin = 0.01, double qmax = 0.3544, double R = 30.0){
    IqSpec s; s.qmax = qmax; s.dmax = 2*R;
    for (int i=0; i<n; i++){
        const double q = qmin + (qmax-qmin)*i/(n-1), x = q*R, F = 3*(std::sin(x) - x*std::cos(x))/(x*x*x), I = 100*F*F + 0.01;
        const double noise = 0.02*I*std::sin(17.0*i);          // deterministic "noise"
        s.q.push_back(q); s.I.push_back(I + noise); s.s.push_back(0.02*I); s.Ic.push_back(I);
    }
    return s;
}

// value after "LABEL :" in a SCATTER header (first number), NAN if absent; labels match in any case (as PofRData)
inline double headerValue(const std::string &path, const std::string &label){
    auto upper = [](std::string t){ for (auto &ch : t) ch = (char)std::toupper((unsigned char)ch); return t; };
    const std::string want = upper(label);
    std::ifstream f(path); std::string l;
    while (std::getline(f, l)){
        const size_t c = l.find(':'); if (c == std::string::npos) continue;
        if (upper(l.substr(0, c)).find(want) == std::string::npos) continue;
        std::istringstream ss(l.substr(c+1)); double v; if (ss >> v) return v;
    }
    return NAN;
}
// data lines (two or more numbers, not starting with REMARK)
inline std::vector<std::vector<double>> dataRows(const std::string &path){
    std::ifstream f(path); std::string l; std::vector<std::vector<double>> rows;
    while (std::getline(f, l)){
        if (l.rfind("REMARK", 0) == 0 || l.empty() || l[0] == '#') continue;
        std::istringstream ss(l); std::vector<double> r; double v; while (ss >> v) r.push_back(v);
        if (r.size() >= 2) rows.push_back(r);
    }
    return rows;
}
// BIN_i heights from a P(r) file
inline std::vector<double> binHeights(const std::string &path){
    std::ifstream f(path); std::string l; std::vector<double> h;
    while (std::getline(f, l)){
        std::string u = l; for (auto &c : u) c = (char)std::toupper((unsigned char)c);
        if (u.find("BIN_") == std::string::npos) continue;
        const size_t c = l.rfind(':'); if (c == std::string::npos) continue;
        h.push_back(std::atof(l.substr(c+1).c_str()));
    }
    return h;
}

} // namespace testfiles
#endif //IKETAMA_TESTFILES_H
