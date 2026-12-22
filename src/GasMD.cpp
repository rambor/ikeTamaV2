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
#include <cstdlib>
#include "GasMD.h"
#include <sastools/PofRData.h>

#include <cmath>
#include <cfloat>
#include <cstdio>
#include <algorithm>
#include <chrono>
#include <fstream>
#include <numeric>
#include <functional>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
#include "GasMDHistogram.inc"
#include "GasMDContacts.inc"
inline unsigned int hardBin(double d, double invBin, unsigned int maxbin){
    // PofRData::convertToBin: lower < d <= upper, distances on a bin edge go to the lower bin
    const double r = d*invBin, f = std::floor(r);
    unsigned int b = (r - f <= 1000*FLT_EPSILON) ? (unsigned int)(f > 0 ? f - 1 : 0) : (unsigned int)f;
    return b < maxbin ? b : maxbin - 1;
}
}

GasMD::GasMD(PofRData *data, GasMDParams params) : pData(data), p(params), gen(params.seed) {
    binWidth = (float)pData->getBinWidth();
    invBin = 1.0f/binWidth;
    const double rLattice = std::getenv("GMD_HALFBIN") ? 0.495*binWidth                          // EXPERIMENT hook (GasMD.h): bead radius 1/2 bin width x 0.99
                                                       : binWidth*std::sqrt(3.0)/6.0;            // lattice bead radius
    const double rl = rLattice*std::sqrt(7.0)/2.0;                  // ikeTama bead volume convention
    const double vBead = 4.0/3.0*M_PI*rl*rl*rl;
    const double vp = pData->getVolume();
    n = (unsigned int)std::lround(p.fraction*vp/vBead);
    const bool two = p.sizeRatio > 0.0f && p.sizeRatio < 1.0f;
    if (two) n = (unsigned int)std::lround(2.0*n/(1.0 + std::pow((double)p.sizeRatio, -3.0)));   // same total bead volume
    if (vp <= 0 || n < 4) throw std::invalid_argument("GasMD: cannot size the model from the Porod volume");
    if (p.histogram != "library" && p.histogram != "gaussian" && p.histogram != "none")
        throw std::invalid_argument("GasMD: --gmdHist must be library, gaussian or none");
    d0 = (float)(2.0*rLattice);                                     // bead radius = bin width x sqrt(3)/6, as the lattice
    s = d0/(float)std::pow(2.0, 1.0/6.0);
    scale.assign(n, 1.0); vol.assign(n, 1.0);
    if (two){
        maxScale = 1.0/p.sizeRatio;
        std::vector<unsigned int> idx(n); std::iota(idx.begin(), idx.end(), 0u);
        std::mt19937_64 g(params.seed*7919u + 17u); std::shuffle(idx.begin(), idx.end(), g);
        for (unsigned int k = 0; k < n/2; k++){ scale[idx[k]] = maxScale; vol[idx[k]] = maxScale*maxScale*maxScale; }
    }
    rcut = std::max(2.5f*s*(float)maxScale, 3.0f*s);
    skinV = 0.5*s;                                                  // Verlet skin of the neighbour list (pairs within 3 s + skin)
    double vm = 0; for (double q : vol) vm += q/n;
    vw.resize(n); for (unsigned int i = 0; i < n; i++) vw[i] = vol[i]/vm;
    vm0 = vol[0]/vw[0];                                             // free N: added beads are weighed against the starting mean
    setQuantiles();
    wallR = 0.65f*pData->getDmax();                                // the particle fits in a sphere of radius dmax/sqrt(3) at most

    maxbin = std::max((unsigned int)hardBin(2.0*(wallR + 2.0*d0), invBin, 1u<<30) + 2, (unsigned int)pData->getShannonBins());
    pData->setScoringFunction(maxbin);
    zeroBin = pData->getZeroBin();
    target.assign(maxbin, 0.0f);
    const float * w = pData->getWorkingProbabilityPerBin();
    // the target: the data's P(r) area in each bin (plain). Dec 20: the shared target (shareTarget, kept below, unused) gave
    // round models on measured and synthetic BSA (thin/long 0.81-0.84 against 0.53-0.64 plain, crystal 0.58)
    for (unsigned int k = 0; k < maxbin; k++) target[k] = (k < zeroBin) ? w[k] : 0.0f;
    if (p.divergence != "kl" && p.divergence != "squared") throw std::invalid_argument("GasMD: divergence must be kl or squared");
    if (p.scoreFloor < 0) p.scoreFloor = (p.divergence == "kl") ? 1.0e-4 : 1.0e-6;   // default floor in the units of each score

    reachL = (zeroBin > 0 ? zeroBin - 1 : 0)*(double)binWidth; reachT = reachL + 0.1*binWidth;
    anchored = p.anchor > 0.0f && n >= 2; kA = (double)p.anchor/(s*s); dmaxA = pData->getDmax();
    if (p.freeN && !(p.nMin > 0.0f && p.nMin <= 1.0f && p.nMax >= 1.0f))
        throw std::invalid_argument("GasMD: free bead count needs 0 < gmdNMin <= 1 <= gmdNMax");
    nStart = n;
    nLow = p.freeN ? (unsigned int)std::max(4L, std::lround(p.nMin*nStart)) : n;
    nHigh = p.freeN ? (unsigned int)std::max((long)nLow, std::lround(p.nMax*nStart)) : n;

    x.assign(3*n, 0.0); v.assign(3*n, 0.0); fPair.assign(3*n, 0.0); fData.assign(3*n, 0.0); fCap.assign(3*n, 0.0);
    coeff.assign(maxbin, 0.0);
}

// the library's quantile targets for the current N (local density; contact counts): interpolated in log N, so they are
// recomputed when the bead count changes (free N)
void GasMD::setQuantiles(){
    const bool two = p.sizeRatio > 0.0f && p.sizeRatio < 1.0f;
    {   // the library's quantiles for N beads (interpolated in log N)
        const int K = (int)(sizeof(kHistN)/sizeof(kHistN[0]));
        qT.assign(99, 0.0);
        const double ln = std::log((double)n);
        int k = 0; while (k < K - 2 && ln > std::log((double)kHistN[k + 1])) k++;
        double t = (ln - std::log((double)kHistN[k]))/(std::log((double)kHistN[k + 1]) - std::log((double)kHistN[k]));
        t = std::max(0.0, std::min(1.0, t));
        for (int q = 0; q < 99; q++) qT[q] = (1.0 - t)*kHistQ[k][q] + t*kHistQ[k + 1][q];
        if (p.histogram == "gaussian"){                                      // experiment: a Gaussian with the library's median (1) and SD
            double m = 0, v = 0; for (double x : qT) m += x/99.0; for (double x : qT) v += (x - m)*(x - m)/99.0;
            const double sd = std::sqrt(v);
            for (int q = 0; q < 99; q++){                           // standard normal quantile of (q+1)/100 by bisection
                double lo = -6, hi = 6, f = (q + 1)/100.0;
                for (int it = 0; it < 60; it++){ double z = 0.5*(lo + hi); (0.5*std::erfc(-z/std::sqrt(2.0)) < f ? lo : hi) = z; }
                qT[q] = std::max(0.0, 1.0 + sd*0.5*(lo + hi));
            }
        }
    }
    if (p.contacts){                                                 // the contact target for N beads (interpolated in log N)
        const unsigned int * tn = two ? kContactN2 : kContactN1; const float (*tq)[99] = two ? kContactQ2 : kContactQ1;
        const int K = 5; const double ln = std::log((double)n);
        int k = 0; while (k < K - 2 && ln > std::log((double)tn[k + 1])) k++;
        double t = (ln - std::log((double)tn[k]))/(std::log((double)tn[k + 1]) - std::log((double)tn[k]));
        t = std::max(0.0, std::min(1.0, t));
        qC.assign(99, 0.0); for (int q = 0; q < 99; q++) qC[q] = (1.0 - t)*tq[k][q] + t*tq[k + 1][q];
        double mq = 0; for (double c : qC) mq += c/99.0; for (double & c : qC) c /= mq;   // relative to the mean (the table: the median)
    }
}

std::vector<double> GasMD::shareTarget(const std::vector<double> & bins, double width, std::vector<std::pair<double,double>> curve){
    std::sort(curve.begin(), curve.end());
    std::vector<double> t(bins.size() + 1, 0.0);
    const int M = 200;                                              // points per bin
    size_t j = 0;
    for (size_t k = 0; k < bins.size(); k++){
        double sum = 0, lower = 0, upper = 0;                       // curve in the bin; its shares of bins k - 1 and k + 1
        double flatLower = 0, flatUpper = 0;
        for (int m = 0; m < M; m++){
            const double u = (m + 0.5)/M, r = (k + u)*width;
            while (j + 1 < curve.size() && curve[j + 1].first < r) j++;
            double y = 0;
            if (j + 1 < curve.size() && r >= curve[j].first && curve[j + 1].first > curve[j].first)
                y = curve[j].second + (curve[j + 1].second - curve[j].second)*(r - curve[j].first)/(curve[j + 1].first - curve[j].first);
            y = std::max(0.0, y);
            const double lo = std::max(0.0, 0.5 - u), up = std::max(0.0, u - 0.5);
            sum += y; lower += y*lo; upper += y*up; flatLower += lo/M; flatUpper += up/M;
        }
        if (sum > 0){ lower /= sum; upper /= sum; } else { lower = flatLower; upper = flatUpper; }   // no curve here: flat
        if (k == 0) lower = 0;                                      // below the first centre: all in bin 1
        t[k] += bins[k]*(1.0 - lower - upper);
        if (k > 0) t[k - 1] += bins[k]*lower;
        t[k + 1] += bins[k]*upper;
    }
    return t;
}

void GasMD::setPositions(const std::vector<double> & xyz){
    if (xyz.size() != 3*(size_t)n) throw std::invalid_argument("GasMD::setPositions: expected 3N coordinates");
    x = xyz;
}

// ------------------------------------------------------------------------------------------------- cell list
void GasMD::buildCells(float size){
    float extent = wallR + 3.0f*size;
    for (unsigned int i = 0; i < 3*n; i++) extent = std::max(extent, (float)std::abs(x[i]) + size);
    cellSize = size; origin = -extent;
    nc = std::max(1, (int)std::ceil(2.0f*extent/size));
    head.assign((size_t)nc*nc*nc, -1); next.assign(n, -1);
    for (unsigned int i = 0; i < n; i++){
        int c[3];
        for (int k = 0; k < 3; k++) c[k] = std::min(nc - 1, std::max(0, (int)((x[3*i+k] - origin)/cellSize)));
        const size_t id = ((size_t)c[0]*nc + c[1])*nc + c[2];
        next[i] = head[id]; head[id] = (int)i;
    }
}

// Verlet list for the pair terms: all pairs within 3 s + skin, rebuilt when a bead has moved more than skin / 2 since
// the last build (every pair within the 3 s kernel is then in the list); CSR by bead, both directions
void GasMD::buildNeighbours(){
    const double rl = 3.0*s + skinV, rl2 = rl*rl;
    buildCells((float)std::max((double)rcut, rl));
    std::vector<std::vector<int>> rows(n);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < (int)n; i++){
        int c[3];
        for (int k = 0; k < 3; k++) c[k] = std::min(nc - 1, std::max(0, (int)((x[3*i+k] - origin)/cellSize)));
        std::vector<int> & r = rows[i]; r.clear();
        for (int u = std::max(0, c[0]-1); u <= std::min(nc-1, c[0]+1); u++)
        for (int v = std::max(0, c[1]-1); v <= std::min(nc-1, c[1]+1); v++)
        for (int q = std::max(0, c[2]-1); q <= std::min(nc-1, c[2]+1); q++)
            for (int j = head[((size_t)u*nc + v)*nc + q]; j >= 0; j = next[j]){
                if (j == i) continue;
                const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
                if (dx*dx + dy*dy + dz*dz < rl2) r.push_back(j);
            }
        std::sort(r.begin(), r.end());                                  // a fixed order: the sums do not depend on the cells
    }
    nbStart.assign(n + 1, 0);
    for (unsigned int i = 0; i < n; i++) nbStart[i + 1] = nbStart[i] + (int)rows[i].size();
    nbJ.resize(nbStart[n]); nbDr.assign(nbStart[n], 0.0); nbDc.assign(nbStart[n], 0.0);
    for (unsigned int i = 0; i < n; i++) std::copy(rows[i].begin(), rows[i].end(), nbJ.begin() + nbStart[i]);
    xBuilt = x;
}

// hard core between beads (WCA) and, with the histogram, K sum_k (rho_(k)/m - q_k)^2 over the beads ranked by local
// density rho_i = sum_j v_j w(r_ij); m is the model's own median (the bead of rank n/2), K = rhoScale/2
double GasMD::densityTerms(std::vector<double> * forces, bool histogram){
    {   // the Verlet list is valid while no bead has moved more than skin / 2
        bool rebuild = xBuilt.size() != x.size();
        const double lim2 = 0.25*skinV*skinV;
        for (unsigned int i = 0; i < n && !rebuild; i++){
            const double dx = x[3*i]-xBuilt[3*i], dy = x[3*i+1]-xBuilt[3*i+1], dz = x[3*i+2]-xBuilt[3*i+2];
            rebuild = dx*dx + dy*dy + dz*dz > lim2;
        }
        if (rebuild) buildNeighbours();
    }
    const double s2 = (double)s*s, rd = std::pow(2.0, 1.0/6.0)*s, a = 1.5*s, b = 3.0*s, pi = 3.14159265358979323846;
    rhoF.assign(n, 0.0); hF.assign(n, 0.0); cF.assign(n, 0.0); hC.assign(n, 0.0);
    const double cA = 1.15*d0, cB = 1.45*d0;                            // contact switch, times S(i,j): 1 below cA, cosine to 0 at cB
    double ec = 0.0;
    #pragma omp parallel for schedule(dynamic, 64) reduction(+:ec)
    for (int i = 0; i < (int)n; i++){
        double rho = 0, con = 0, fx = 0, fy = 0, fz = 0;
        for (int e = nbStart[i]; e < nbStart[i + 1]; e++){
            const int j = nbJ[e];
            const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2], r2 = dx*dx + dy*dy + dz*dz;
            const double q = S(i, j), rdq = rd*q;
            double dr = 0.0, dc = 0.0;
            if (r2 < rdq*rdq){
                const double sr2 = s2*q*q/r2, sr6 = sr2*sr2*sr2;
                ec += 0.5*(4.0*(sr6*sr6 - sr6) + 1.0);                      // WCA, each pair seen from both atoms
                const double g = 24.0*(2.0*sr6*sr6 - sr6)/r2;
                fx += g*dx; fy += g*dy; fz += g*dz;
            }
            if (r2 < b*b){
                const double r = std::sqrt(r2);
                if (r <= a) rho += vw[j];
                else { const double t = pi*(r - a)/(b - a); rho += vw[j]*0.5*(1.0 + std::cos(t)); dr = -0.5*pi/(b - a)*std::sin(t)/r; }
                if (p.contacts){
                    const double ca = cA*q, cb = cB*q;
                    if (r < cb){
                        if (r <= ca) con += 1.0;
                        else { const double t = pi*(r - ca)/(cb - ca); con += 0.5*(1.0 + std::cos(t)); dc = -0.5*pi/(cb - ca)*std::sin(t)/r; }
                    }
                }
            }
            nbDr[e] = dr; nbDc[e] = dc;                                 // d w / dr / r, for the force pass
        }
        rhoF[i] = rho; cF[i] = con;
        if (forces){ (*forces)[3*i] += fx; (*forces)[3*i+1] += fy; (*forces)[3*i+2] += fz; }
    }
    double e = ec;
    if (histogram){                                                     // the bead of rank k is held at m x the quantile (k + 1/2)/n
        std::vector<unsigned int> ord(n); std::iota(ord.begin(), ord.end(), 0u);
        std::sort(ord.begin(), ord.end(), [&](unsigned int a, unsigned int b){ return rhoF[a] < rhoF[b]; });
        const unsigned int im = ord[n/2];
        const double m = std::max(1.0e-9, rhoF[im]), K = 0.5*rhoScale;
        double dEdm = 0.0;
        for (unsigned int k = 0; k < n; k++){
            const double u = 100.0*(k + 0.5)/n - 1.0;                  // position in the 1..99 percentile table
            const int a = std::max(0, std::min(97, (int)std::floor(u))); const double f = std::max(0.0, std::min(1.0, u - a));
            const double tq = (1.0 - f)*qT[a] + f*qT[a + 1];
            const unsigned int i = ord[k]; const double d = rhoF[i]/m - tq; e += K*d*d; hF[i] = 2.0*K*d/m;
            dEdm -= 2.0*K*d*rhoF[i]/(m*m);                             // m moves with the median bead
        }
        hF[im] += dEdm; medianRho = m;
    }
    if (p.contacts){                                                    // ranked target for the contact count relative to the model's
        std::vector<unsigned int> ord(n); std::iota(ord.begin(), ord.end(), 0u);   // mean (a median bead would carry the whole
        std::sort(ord.begin(), ord.end(), [&](unsigned int a, unsigned int b){ return cF[a] < cF[b]; });   // dE/dm), K = rhoScale/2
        double mc = 0; for (double c : cF) mc += c/n;
        const bool floored = mc < 1.0;                                  // a loose gas
        const double m = floored ? 1.0 : mc, K = 0.5*rhoScale;
        double dEdm = 0.0;
        for (unsigned int k = 0; k < n; k++){
            const double u = 100.0*(k + 0.5)/n - 1.0;
            const int a = std::max(0, std::min(97, (int)std::floor(u))); const double f = std::max(0.0, std::min(1.0, u - a));
            const double tq = (1.0 - f)*qC[a] + f*qC[a + 1];
            const unsigned int i = ord[k]; const double d = cF[i]/m - tq; e += K*d*d; hC[i] = 2.0*K*d/m;
            dEdm -= 2.0*K*d*cF[i]/(m*m);
        }
        if (!floored) for (double & h : hC) h += dEdm/n;
        meanContacts = m;
    }
    if (!histogram){
        std::vector<double> r = rhoF; std::nth_element(r.begin(), r.begin() + n/2, r.end()); medianRho = r[n/2];
    }
    if (forces && (histogram || p.contacts)){
        #pragma omp parallel for schedule(dynamic, 64)
        for (int i = 0; i < (int)n; i++){
            double fx = 0, fy = 0, fz = 0;
            for (int e = nbStart[i]; e < nbStart[i + 1]; e++){
                const double dr = histogram ? nbDr[e] : 0.0, dc = nbDc[e];
                if (dr == 0.0 && dc == 0.0) continue;
                const int j = nbJ[e];
                const double g = -(hF[i]*vw[j] + hF[j]*vw[i])*dr - (hC[i] + hC[j])*dc;   // force on i = g (x_i - x_j)
                fx += g*(x[3*i]-x[3*j]); fy += g*(x[3*i+1]-x[3*j+1]); fz += g*(x[3*i+2]-x[3*j+2]);
            }
            (*forces)[3*i] += fx; (*forces)[3*i+1] += fy; (*forces)[3*i+2] += fz;
        }
    }
    return e;
}

double GasMD::pairEnergy(std::vector<double> * forces){ return densityTerms(forces, p.histogram != "none"); }

double GasMD::wallEnergy(std::vector<double> * forces) const {
    const double k = 10.0/((double)s*s);
    double e = 0.0;
    for (unsigned int i = 0; i < n; i++){
        const double r = std::sqrt(x[3*i]*x[3*i] + x[3*i+1]*x[3*i+1] + x[3*i+2]*x[3*i+2]);
        if (r <= wallR) continue;
        const double o = r - wallR;
        e += 0.5*k*o*o;
        if (forces) for (int c = 0; c < 3; c++) (*forces)[3*i+c] -= k*o*x[3*i+c]/r;
    }
    return e;
}

// ------------------------------------------------------------------------------------------------- data term
// smoothed histogram: a pair distance d is shared between the bin centres (k + 1/2) w either side of it
void GasMD::histograms(std::vector<double> & smooth, std::vector<unsigned int> * hard, std::vector<double> * forces,
                       const std::vector<double> * a){
    smooth.assign(maxbin, 0.0);
    if (hard) hard->assign(maxbin, 0);
    const double ib = invBin;
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    // per-thread buffers merged in thread order, with a static schedule: the same thread count gives the same sums
    std::vector<std::vector<double>> HS(threads, std::vector<double>(maxbin, 0.0)), FL(threads);
    std::vector<std::vector<unsigned int>> HH(threads);
    #pragma omp parallel num_threads(threads)
    {
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        std::vector<double> & hs = HS[t];
        std::vector<double> & fl = FL[t]; if (forces) fl.assign(3*(size_t)n, 0.0);
        std::vector<unsigned int> & hh = HH[t]; if (hard) hh.assign(maxbin, 0);
        #pragma omp for schedule(static, 16)
        for (int i = 0; i < (int)n; i++){
            const double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2];
            double fx = 0, fy = 0, fz = 0;
            for (unsigned int j = i + 1; j < n; j++){
                const double dx = xi - x[3*j], dy = yi - x[3*j+1], dz = zi - x[3*j+2];
                const double d = std::sqrt(dx*dx + dy*dy + dz*dz);
                const double w = vol[i]*vol[j];                         // pairs weighted by bead volume
                const double u = d*ib - 0.5;
                const int k0 = (int)std::floor(u);
                double g = 0.0;
                if (k0 < 0) hs[0] += w;
                else if (k0 + 1 >= (int)maxbin) hs[maxbin - 1] += w;
                else {
                    const double f = u - k0;
                    hs[k0] += w*(1.0 - f); hs[k0 + 1] += w*f;
                    if (a) g = w*((*a)[k0 + 1] - (*a)[k0])*ib;         // dE/dd
                }
                if (hard) hh[hardBin(d, ib, maxbin)]++;
                if (forces && g != 0.0 && d > 0.0){
                    const double c = g/d;                               // F_i = -dE/dd (x_i - x_j)/d
                    fx -= c*dx; fy -= c*dy; fz -= c*dz;
                    fl[3*j] += c*dx; fl[3*j+1] += c*dy; fl[3*j+2] += c*dz;
                }
            }
            if (forces){ fl[3*i] += fx; fl[3*i+1] += fy; fl[3*i+2] += fz; }
        }
    }
    for (int t = 0; t < threads; t++){
        for (unsigned int k = 0; k < maxbin; k++) smooth[k] += HS[t][k];
        if (hard) for (unsigned int k = 0; k < maxbin; k++) (*hard)[k] += HH[t][k];
        if (forces) for (size_t k = 0; k < FL[t].size(); k++) (*forces)[k] += FL[t][k];
    }
}

// ------------------------------------------------------------------------------------------------- fast data passes
// The data passes visit all N(N-1)/2 pairs every dataEvery steps (70% of a 30S run). Positions are packed as float arrays
// and the inner loops vectorised (AVX2 + FMA when the CPU has them, chosen at run time); sums are kept in double.
void GasMD::packFloat(){
    xf.resize(n); yf.resize(n); zf.resize(n); vf.resize(n);
    for (unsigned int i = 0; i < n; i++){ xf[i] = (float)x[3*i]; yf[i] = (float)x[3*i+1]; zf[i] = (float)x[3*i+2]; vf[i] = (float)vol[i]; }
}

namespace {
// one row i of the histogram: distances vectorised into u (position in bins) and w, then shared between two bins; 8
// interleaved copies of the histogram (by j) so that consecutive pairs in one bin do not wait on each other
__attribute__((always_inline)) inline void histRow(int i, int n, const float * X, const float * Y, const float * Z, const float * V,
                                                   float ib, int MB, float * U, float * W, double * hs){
    const float xi = X[i], yi = Y[i], zi = Z[i], vi = V[i];
    const int m = n - i - 1; const float * xj = X + i + 1, * yj = Y + i + 1, * zj = Z + i + 1, * vj = V + i + 1;
    #pragma omp simd
    for (int j = 0; j < m; j++){
        const float dx = xi - xj[j], dy = yi - yj[j], dz = zi - zj[j];
        U[j] = std::sqrt(dx*dx + dy*dy + dz*dz)*ib - 0.5f; W[j] = vi*vj[j];
    }
    for (int j = 0; j < m; j++){
        const float u = U[j], w = W[j]; double * hb = hs + (size_t)(j & 7)*MB;
        const int k0 = (int)std::floor(u);
        if (k0 < 0) hb[0] += w;
        else if (k0 + 1 >= MB) hb[MB - 1] += w;
        else { const float f = u - (float)k0; hb[k0] += w*(1.0f - f); hb[k0 + 1] += w*f; }
    }
}
// one row i of the data forces: g = w (a[k0+1] - a[k0]) / bin width, from the slope table S indexed by k0 + 1 (0 outside)
template <bool TWO>
__attribute__((always_inline)) inline void forceRow(int i, int n, const float * X, const float * Y, const float * Z, const float * V,
                                                    float ib, int MB, const float * S1, const float * S2, float * F1, float * F2){
    const float xi = X[i], yi = Y[i], zi = Z[i], vi = V[i];
    float ax = 0, ay = 0, az = 0, bx = 0, by = 0, bz = 0;
    float * F1x = F1, * F1y = F1 + n, * F1z = F1 + 2*n, * F2x = F2, * F2y = F2 + n, * F2z = F2 + 2*n;
    #pragma omp simd reduction(+:ax,ay,az,bx,by,bz)
    for (int j = i + 1; j < n; j++){
        const float dx = xi - X[j], dy = yi - Y[j], dz = zi - Z[j];
        const float d2 = dx*dx + dy*dy + dz*dz, d = std::sqrt(d2);
        const int k = std::min((int)(d*ib + 0.5f), MB);                // floor(u) + 1, u = d/bw - 1/2 >= -1/2
        const float wd = d2 > 0.0f ? vi*V[j]/d : 0.0f;
        const float c1 = wd*S1[k];
        ax -= c1*dx; ay -= c1*dy; az -= c1*dz; F1x[j] += c1*dx; F1y[j] += c1*dy; F1z[j] += c1*dz;
        if (TWO){
            const float c2 = wd*S2[k];
            bx -= c2*dx; by -= c2*dy; bz -= c2*dz; F2x[j] += c2*dx; F2y[j] += c2*dy; F2z[j] += c2*dz;
        }
    }
    F1x[i] += ax; F1y[i] += ay; F1z[i] += az;
    if (TWO){ F2x[i] += bx; F2y[i] += by; F2z[i] += bz; }
}
__attribute__((target("avx2,fma"))) void histRowsAVX2(int i, int n, const float * X, const float * Y, const float * Z, const float * V, float ib, int MB, float * U, float * W, double * hs){ histRow(i, n, X, Y, Z, V, ib, MB, U, W, hs); }
void histRowsBase(int i, int n, const float * X, const float * Y, const float * Z, const float * V, float ib, int MB, float * U, float * W, double * hs){ histRow(i, n, X, Y, Z, V, ib, MB, U, W, hs); }
template <bool TWO> __attribute__((target("avx2,fma"))) void forceRowAVX2(int i, int n, const float * X, const float * Y, const float * Z, const float * V, float ib, int MB, const float * S1, const float * S2, float * F1, float * F2){ forceRow<TWO>(i, n, X, Y, Z, V, ib, MB, S1, S2, F1, F2); }
template <bool TWO> void forceRowBase(int i, int n, const float * X, const float * Y, const float * Z, const float * V, float ib, int MB, const float * S1, const float * S2, float * F1, float * F2){ forceRow<TWO>(i, n, X, Y, Z, V, ib, MB, S1, S2, F1, F2); }
const bool kAVX2 = __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
}

void GasMD::smoothHist(std::vector<double> & smooth){
    packFloat();
    const int MB = (int)maxbin, N = (int)n; const float ib = invBin;
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    std::vector<std::vector<double>> HS(threads, std::vector<double>(8*(size_t)MB, 0.0));
    #pragma omp parallel num_threads(threads)
    {
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        std::vector<float> U(n), W(n);
        double * hs = HS[t].data();
        #pragma omp for schedule(static, 16)
        for (int i = 0; i < N; i++)
            (kAVX2 ? histRowsAVX2 : histRowsBase)(i, N, xf.data(), yf.data(), zf.data(), vf.data(), ib, MB, U.data(), W.data(), hs);
    }
    smooth.assign(maxbin, 0.0);
    for (int t = 0; t < threads; t++) for (int c = 0; c < 8; c++) for (int k = 0; k < MB; k++) smooth[k] += HS[t][(size_t)c*MB + k];
}

void GasMD::dataForces(const std::vector<double> & a1, std::vector<double> & f1, const std::vector<double> * a2, std::vector<double> * f2){
    packFloat();
    const int MB = (int)maxbin, N = (int)n; const float ib = invBin;
    auto slopes = [&](const std::vector<double> & a){ std::vector<float> S(MB + 1, 0.0f);
        for (int k = 0; k + 1 < MB; k++) S[k + 1] = (float)((a[k + 1] - a[k])*invBin); return S; };
    const std::vector<float> S1 = slopes(a1), S2 = a2 ? slopes(*a2) : std::vector<float>(MB + 1, 0.0f);
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    const bool two = a2 && f2;
    std::vector<std::vector<float>> F1(threads), F2(threads);
    #pragma omp parallel num_threads(threads)
    {
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        F1[t].assign(3*(size_t)n, 0.0f); if (two) F2[t].assign(3*(size_t)n, 0.0f);
        float * g1 = F1[t].data(), * g2 = two ? F2[t].data() : g1;
        #pragma omp for schedule(static, 16)
        for (int i = 0; i < N; i++){
            if (two) (kAVX2 ? forceRowAVX2<true> : forceRowBase<true>)(i, N, xf.data(), yf.data(), zf.data(), vf.data(), ib, MB, S1.data(), S2.data(), g1, g2);
            else     (kAVX2 ? forceRowAVX2<false> : forceRowBase<false>)(i, N, xf.data(), yf.data(), zf.data(), vf.data(), ib, MB, S1.data(), S2.data(), g1, g2);
        }
    }
    for (int t = 0; t < threads; t++) for (unsigned int i = 0; i < n; i++) for (int c = 0; c < 3; c++){
        f1[3*i + c] += F1[t][(size_t)c*n + i];
        if (two) (*f2)[3*i + c] += F2[t][(size_t)c*n + i];
    }
}

std::vector<double> GasMD::referenceHistogram(std::vector<double> * forces){
    std::vector<double> h, a; histograms(h, nullptr, nullptr, nullptr);
    if (forces){ coefficients(h, scoreOf(h), a); std::vector<double> tmp; histograms(tmp, nullptr, forces, &a); }
    return h;
}

double GasMD::scoreOf(const std::vector<double> & h) const {
    double H = 0.0; for (double c : h) H += c;
    if (H <= 0) return INFINITY;
    double S = 0.0;
    if (p.divergence == "kl"){   // generalized D_KL: sum P ln(P/q) - P + q over the bins up to dmax (stays >= 0 with pairs beyond dmax)
        for (unsigned int k = 0; k < zeroBin && k < maxbin; k++){ const double q = std::max(h[k], 1.0)/H, P = target[k]; S += (P > 0 ? P*std::log(P/q) : 0.0) - P + q; }
        return S;
    }
    for (unsigned int k = 0; k < zeroBin && k < maxbin; k++){ const double d = h[k]/H - target[k]; S += d*d; }
    return S*invBin;
}

// a_m = d(lambda N ln S + emptyWeight N sum_k (1 - h_k)_+^2)/dh_m
void GasMD::coefficients(const std::vector<double> & h, double S, std::vector<double> & a, bool data, bool empty) const {
    double H = 0.0; for (double c : h) H += c;
    double D = 0.0;
    for (unsigned int k = 0; k < zeroBin && k < maxbin; k++){ const double q = h[k]/H; D += (q - target[k])*q; }
    const double pre = (double)p.dataWeight*n/(S + p.scoreFloor)*invBin*2.0/H;
    a.assign(maxbin, 0.0);
    if (p.divergence == "kl"){
        double E = 0.0; for (unsigned int k = 0; k < zeroBin && k < maxbin; k++) E += h[k]/H - target[k];
        const double c = (double)p.dataWeight*n/(S + p.scoreFloor)/H;
        for (unsigned int m = 0; m < maxbin; m++){
            if (data) a[m] = c*(((m < zeroBin) ? 1.0 - target[m]*H/std::max(h[m], 1.0) : 0.0) - E);
            if (empty && m < zeroBin && h[m] < 1.0) a[m] -= 2.0*(double)p.emptyWeight*n*(1.0 - h[m]);   // empty bin: pull pairs in
        }
        return;
    }
    for (unsigned int m = 0; m < maxbin; m++){
        const double q = h[m]/H;
        if (data) a[m] = pre*(((m < zeroBin) ? (q - target[m]) : 0.0) - D);
        if (empty && m < zeroBin && h[m] < 1.0) a[m] -= 2.0*(double)p.emptyWeight*n*(1.0 - h[m]);   // empty bin: pull pairs in
    }
}

double GasMD::emptyEnergy(const std::vector<double> & h) const {
    double e = 0.0;
    for (unsigned int k = 0; k < zeroBin && k < maxbin; k++) if (h[k] < 1.0) e += (1.0 - h[k])*(1.0 - h[k]);
    return (double)p.emptyWeight*n*e;
}

double GasMD::smoothScore(){ std::vector<double> h; smoothHist(h); return scoreOf(h); }

double GasMD::hardScore(){
    std::vector<double> h; std::vector<unsigned int> hh;
    histograms(h, &hh, nullptr, nullptr);
    return pData->getScore(hh);
}

double GasMD::dataEnergy(std::vector<double> * forces){
    std::vector<double> h, a;                                     // the scalar double pass (tests; runs use the fast passes)
    histograms(h, nullptr, nullptr, nullptr);
    const double S = scoreOf(h);
    if (forces){ coefficients(h, S, a); std::vector<double> tmp; histograms(tmp, nullptr, forces, &a); }
    return (double)p.dataWeight*n*std::log(S + p.scoreFloor) + emptyEnergy(h);
}

// ------------------------------------------------------------------------------------------------- analysis
unsigned int GasMD::clusterLabels(std::vector<int> & label, std::vector<unsigned int> & contacts){
    const double rc = (double)p.contactRange*d0, rc2 = rc*rc;
    buildCells(std::max((float)(rc*maxScale), rcut));
    std::vector<int> parent(n); std::iota(parent.begin(), parent.end(), 0);
    std::function<int(int)> root = [&](int i){ while (parent[i] != i){ parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
    contacts.assign(n, 0);
    for (unsigned int i = 0; i < n; i++){
        int c[3];
        for (int k = 0; k < 3; k++) c[k] = std::min(nc - 1, std::max(0, (int)((x[3*i+k] - origin)/cellSize)));
        for (int a = std::max(0, c[0]-1); a <= std::min(nc-1, c[0]+1); a++)
        for (int b = std::max(0, c[1]-1); b <= std::min(nc-1, c[1]+1); b++)
        for (int q = std::max(0, c[2]-1); q <= std::min(nc-1, c[2]+1); q++)
            for (int j = head[((size_t)a*nc + b)*nc + q]; j >= 0; j = next[j]){
                if (j <= (int)i) continue;
                const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
                if (dx*dx + dy*dy + dz*dz >= rc2*S(i, j)*S(i, j)) continue;
                contacts[i]++; contacts[j]++;
                const int ri = root((int)i), rj = root(j);
                if (ri != rj) parent[ri] = rj;
            }
    }
    label.assign(n, -1);
    std::vector<int> id(n, -1); unsigned int count = 0;
    for (unsigned int i = 0; i < n; i++){ const int r = root((int)i); if (id[r] < 0) id[r] = (int)count++; label[i] = id[r]; }
    return count;
}

double GasMD::radiusOfGyration(const std::vector<unsigned int> * subset) const {
    std::vector<unsigned int> all;
    if (!subset){ all.resize(n); std::iota(all.begin(), all.end(), 0u); subset = &all; }
    double c[3] = {0,0,0};
    for (unsigned int i : *subset) for (int k = 0; k < 3; k++) c[k] += x[3*i+k];
    for (double & q : c) q /= subset->size();
    double r2 = 0.0;
    for (unsigned int i : *subset) for (int k = 0; k < 3; k++){ const double d = x[3*i+k] - c[k]; r2 += d*d; }
    return std::sqrt(r2/subset->size());
}

unsigned int GasMD::updateCapture(double strength){
    std::fill(fCap.begin(), fCap.end(), 0.0);
    std::vector<int> label; std::vector<unsigned int> cont;
    const unsigned int cl = clusterLabels(label, cont);
    std::vector<unsigned int> size(cl, 0); for (int l : label) size[l]++;
    const int big = (int)(std::max_element(size.begin(), size.end()) - size.begin());
    if (cl == 1 || strength <= 0.0) return size[big];
    std::vector<unsigned int> body; for (unsigned int i = 0; i < n; i++) if (label[i] == big) body.push_back(i);
    #pragma omp parallel for schedule(dynamic, 8)
    for (int i = 0; i < (int)n; i++){
        if (label[i] == big) continue;
        double best = 1e300; unsigned int to = body[0];
        for (unsigned int j : body){
            const double dx = x[3*j]-x[3*i], dy = x[3*j+1]-x[3*i+1], dz = x[3*j+2]-x[3*i+2];
            const double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 < best){ best = d2; to = j; }
        }
        const double d = std::sqrt(best);
        if (d > 0) for (int k = 0; k < 3; k++) fCap[3*i+k] = strength*(x[3*to+k] - x[3*i+k])/d;
    }
    return size[big];
}

void GasMD::removeDrift(){
    double cv[3] = {0,0,0};
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) cv[k] += v[3*i+k];
    for (double & q : cv) q /= n;
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) v[3*i+k] -= cv[k];
}

// ------------------------------------------------------------------------------------------------- MD forces
// data force: exact gradient (two passes), applied as an impulse every dataEvery steps (multiple time stepping: the data
// force changes slowly, the pair forces fast). The fit is capped per bead; the pull of empty bins up to dmax is not (the
// penalty must win over the fit and the cap)
void GasMD::computeDataForce(){
    std::fill(fData.begin(), fData.end(), 0.0);
    std::vector<double> h, aE;
    smoothHist(h);
    lastS = scoreOf(h); coefficients(h, lastS, coeff, true, false);   // the fit (capped below)
    bool anyEmpty = false; for (unsigned int k = 0; k < zeroBin && k < maxbin; k++) if (h[k] < 1.0) anyEmpty = true;
    if (anyEmpty){ coefficients(h, lastS, aE, false, true); fEmpty.assign(3*(size_t)n, 0.0); }
    dataForces(coeff, fData, anyEmpty ? &aE : nullptr, anyEmpty ? &fEmpty : nullptr);   // one pass for both
    const double cap = (double)p.maxDataForce/s;
    for (unsigned int i = 0; i < n; i++){
        const double m = std::sqrt(fData[3*i]*fData[3*i] + fData[3*i+1]*fData[3*i+1] + fData[3*i+2]*fData[3*i+2]);
        if (m > cap) for (int k = 0; k < 3; k++) fData[3*i+k] *= cap/m;
    }
    if (anyEmpty) for (size_t k = 0; k < fData.size(); k++) fData[k] += fEmpty[k];
}

// the fast forces of every step: hard core and histograms, wall, dmax spring, capture
void GasMD::computeForces(){
    std::fill(fPair.begin(), fPair.end(), 0.0);
    pairEnergy(&fPair); wallEnergy(&fPair); if (anchored) springEnergy(&fPair);
    for (size_t k = 0; k < fPair.size(); k++) fPair[k] += fCap[k];
}

// ------------------------------------------------------------------------------------------------- dmax spring
// (anchor > 0) the two beads farthest apart at the start are held at dmax, apart from that free to move (the body
// organises around one pair at the data's longest distance); with a free bead count they are never removed
void GasMD::pickAnchors(){
    double best = -1; anA = 0; anB = n > 1 ? 1 : 0;
    for (unsigned int i = 0; i < n; i++) for (unsigned int j = i + 1; j < n; j++){
        double q = 0; for (int k = 0; k < 3; k++) q += (x[3*i+k]-x[3*j+k])*(x[3*i+k]-x[3*j+k]);
        if (q > best){ best = q; anA = i; anB = j; } }
}

double GasMD::springEnergy(std::vector<double> * forces) const {
    if (!anchored) return 0.0;
    double q[3], d = 0; for (int k = 0; k < 3; k++){ q[k] = x[3*anA+k] - x[3*anB+k]; d += q[k]*q[k]; } d = std::sqrt(d);
    if (d <= 0) return 0.0;
    if (forces){
        const double m = -2.0*kA*(d - dmaxA);                          // along A - B
        for (int k = 0; k < 3; k++){ (*forces)[3*anA+k] += m*q[k]/d; (*forces)[3*anB+k] -= m*q[k]/d; }
    }
    return kA*(d - dmaxA)*(d - dmaxA);
}

// ------------------------------------------------------------------------------------------------- last-bin check
// ikeTama's hard bins put a distance d in the bin with lower < d <= upper: at least one pair must lie beyond
// reachL = (zeroBin - 1) w, or bin zeroBin - 1 is empty although the smoothed histogram (which shares a pair just short
// of reachL between the centres either side) says it is not. The longest pair is found among the beads farthest from
// the centroid (its two ends are extreme points of the body).
std::vector<unsigned int> GasMD::outerBeads() const {
    double c[3] = {0,0,0}; for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) c[k] += x[3*i+k]/n;
    std::vector<std::pair<double,unsigned int>> r(n);
    for (unsigned int i = 0; i < n; i++){ double q = 0; for (int k = 0; k < 3; k++) q += (x[3*i+k]-c[k])*(x[3*i+k]-c[k]); r[i] = {-q, i}; }
    const size_t K = std::min<size_t>(n, 64); std::partial_sort(r.begin(), r.begin() + K, r.end());
    std::vector<unsigned int> o(K); for (size_t k = 0; k < K; k++) o[k] = r[k].second; return o;
}

double GasMD::pairDistance(unsigned int i, unsigned int j) const {
    double q = 0; for (int k = 0; k < 3; k++) q += (x[3*i+k]-x[3*j+k])*(x[3*i+k]-x[3*j+k]); return std::sqrt(q);
}

double GasMD::longestPair(unsigned int & a, unsigned int & b) const {
    const std::vector<unsigned int> o = outerBeads(); double best = -1; a = b = 0;
    for (size_t i = 0; i < o.size(); i++) for (size_t j = i + 1; j < o.size(); j++){ const double d = pairDistance(o[i], o[j]); if (d > best){ best = d; a = o[i]; b = o[j]; } }
    return best;
}

// the two ends of the longest pair are pushed apart (2 x the data-force cap) until it lies 0.1 w inside the last bin
bool GasMD::reachPush(std::vector<double> & forces){
    if (zeroBin < 2 || n < 2) return false;
    unsigned int a, b; const double d = longestPair(a, b);
    if (d >= reachT || d <= 0) return false;
    reachPushes++;
    const double m = 2.0*(double)p.maxDataForce/s*std::min(1.0, (reachT - d)/(0.1*binWidth));   // full push once 0.1 w short
    for (int k = 0; k < 3; k++){ const double u = (x[3*a+k] - x[3*b+k])/d; forces[3*a+k] += m*u; forces[3*b+k] -= m*u; }
    return true;
}

// hard rule of the free bead count: never remove the last bead that keeps a pair in the last data bin (no pair beyond
// reachL at all: nothing to keep)
bool GasMD::removalKeepsReach(unsigned int gone) const {
    if (zeroBin < 2) return true;
    const std::vector<unsigned int> o = outerBeads(); bool had = false;
    for (size_t i = 0; i < o.size(); i++) for (size_t j = i + 1; j < o.size(); j++)
        if (pairDistance(o[i], o[j]) > reachL){ had = true; if (o[i] != gone && o[j] != gone) return true; }
    return !had;
}

// ------------------------------------------------------------------------------------------------- free bead count
// (gmdFreeN) while the gas cools, every 40 steps 4 trial moves, half additions (a bead one contact distance from a
// random bead, none closer than 0.85 contact distances), half removals of a random bead, accepted by Metropolis at T on
// N x [lambda ln(S + floor) + empty-bin term + mean histogram misfit (+ mean contact misfit)], N held at its current
// value (the fit decides, not the number of terms; the hard core is left out: it would pay for every removal). The
// count stays within nLow..nHigh. Two sizes: an added bead takes the size that keeps the mix at one half; removals
// carry their size. Pairs are weighted as in the P(r) (volume x volume) and the local density (volume / starting mean
// volume). The dmax spring's anchors and the last bead beyond the last-bin reach are never removed.
void GasMD::tryBeadChanges(double T){
    const double wa = 1.5*s, wb = 3.0*s, cA = 1.15*d0, cB = 1.45*d0, PI = 3.14159265358979323846;
    auto kern = [&](double d){ return d <= wa ? 1.0 : d >= wb ? 0.0 : 0.5*(1.0 + std::cos(PI*(d - wa)/(wb - wa))); };
    auto contactW = [&](double d, double q){ const double ca = cA*q, cb = cB*q; return d <= ca ? 1.0 : d >= cb ? 0.0 : 0.5*(1.0 + std::cos(PI*(d - ca)/(cb - ca))); };
    auto share = [&](std::vector<double> & h, double d, double w){
        const double u = d*invBin - 0.5; const int k0 = (int)std::floor(u);
        if (k0 < 0) h[0] += w; else if (k0 + 1 >= (int)maxbin) h[maxbin - 1] += w; else { const double f = u - k0; h[k0] += w*(1.0 - f); h[k0 + 1] += w*f; } };
    auto ranked = [&](std::vector<double> q, const std::vector<double> & Q, bool mean){   // mean squared deviation from the quantiles x rhoScale / 2
        std::sort(q.begin(), q.end()); const size_t M = q.size(); double m;
        if (mean){ m = 0; for (double c : q) m += c/M; m = std::max(m, 1.0); } else m = std::max(1.0e-9, q[M/2]);
        double e = 0;
        for (size_t k = 0; k < M; k++){ const double u = 100.0*(k + 0.5)/M - 1.0; const int a = std::max(0, std::min(97, (int)std::floor(u)));
            const double f = std::max(0.0, std::min(1.0, u - a)), d = q[k]/m - ((1.0 - f)*Q[a] + f*Q[a + 1]); e += d*d; }
        return 0.5*rhoScale*e/M; };
    std::uniform_real_distribution<double> u01(0.0, 1.0); std::vector<double> h; smoothHist(h);
    std::vector<double> rho(n, 0.0), con(n, 0.0);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < (int)n; i++) for (unsigned int j = 0; j < n; j++){
        if ((unsigned int)i == j) continue;
        const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2], d2 = dx*dx + dy*dy + dz*dz;
        if (d2 < wb*wb){ const double d = std::sqrt(d2); rho[i] += vw[j]*kern(d); if (p.contacts) con[i] += contactW(d, S(i, j)); }
        else if (p.contacts && d2 < cB*cB*maxScale*maxScale) con[i] += contactW(std::sqrt(d2), S(i, j));
    }
    const bool hist = p.histogram != "none"; bool changed = false;
    auto energy = [&](const std::vector<double> & hh, const std::vector<double> & rr, const std::vector<double> & cc){
        double e = 0; for (unsigned int k = 0; k < zeroBin && k < maxbin; k++) if (hh[k] < 1.0) e += (1.0 - hh[k])*(1.0 - hh[k]);
        return (double)p.dataWeight*std::log(scoreOf(hh) + p.scoreFloor) + (double)p.emptyWeight*e
               + (hist ? ranked(rr, qT, false) : 0.0) + (p.contacts ? ranked(cc, qC, true) : 0.0); };
    double e0 = energy(h, rho, con);
    for (int t = 0; t < 4; t++){
        const bool add = u01(gen) < 0.5; tried[add]++;
        if (add ? n >= nHigh : n <= nLow){ atLimit++; continue; }
        double y[3]; unsigned int gone = n; double sc = 1.0;
        if (add){
            if (maxScale > 1.0){ unsigned int big = 0; for (double q : scale) big += (q > 1.0); sc = (2*big < n + 1) ? maxScale : 1.0; }
            bool clear = false;
            for (int a = 0; a < 200 && !clear; a++){
                const unsigned int i = std::min(n - 1, (unsigned int)(u01(gen)*n)); double g[3], l = 0; for (double & q : g){ q = gauss(gen); l += q*q; } l = std::sqrt(l);
                const double r = d0*0.5*(scale[i] + sc);
                for (int k = 0; k < 3; k++) y[k] = x[3*i + k] + r*g[k]/l;
                clear = true;
                for (unsigned int j = 0; j < n && clear; j++){ const double dx = y[0]-x[3*j], dy = y[1]-x[3*j+1], dz = y[2]-x[3*j+2], m = 0.85*d0*0.5*(scale[j] + sc);
                    if (dx*dx + dy*dy + dz*dz < m*m) clear = false; }
            }
            if (!clear){ noRoom++; continue; }
        } else {
            gone = std::min(n - 1, (unsigned int)(u01(gen)*n)); sc = scale[gone]; for (int k = 0; k < 3; k++) y[k] = x[3*gone + k];
            if (anchored && (gone == anA || gone == anB)){ reachVetoes++; continue; }   // the spring's beads stay
            if (!removalKeepsReach(gone)){ reachVetoes++; continue; }   // the last pair in the last data bin stays
        }
        const double vNew = sc*sc*sc, vwNew = vNew/vm0, sg = add ? 1.0 : -1.0;
        std::vector<double> h1 = h, r1 = rho, c1 = con; double ownR = 0, ownC = 0;
        for (unsigned int j = 0; j < n; j++){
            if (j == gone) continue;
            const double dx = y[0]-x[3*j], dy = y[1]-x[3*j+1], dz = y[2]-x[3*j+2], d = std::sqrt(dx*dx + dy*dy + dz*dz);
            share(h1, d, sg*vNew*vol[j]);
            const double w = kern(d); r1[j] += sg*vwNew*w; ownR += vw[j]*w;
            if (p.contacts){ const double cw = contactW(d, 0.5*(scale[j] + sc)); c1[j] += sg*cw; ownC += cw; }
        }
        if (add){ r1.push_back(ownR); c1.push_back(ownC); }
        else { r1[gone] = r1.back(); r1.pop_back(); c1[gone] = c1.back(); c1.pop_back(); }
        const double e1 = energy(h1, r1, c1), dE = n*(e1 - e0);
        if (dE > 0 && u01(gen) >= std::exp(-dE/T)) continue;
        taken[add]++; changed = true; h.swap(h1); rho.swap(r1); con.swap(c1); e0 = e1;
        if (add){
            n++; for (int k = 0; k < 3; k++){ x.push_back(y[k]); v.push_back(std::sqrt(T)*gauss(gen)); fPair.push_back(0); fData.push_back(0); fCap.push_back(0); fEmpty.push_back(0); }
            scale.push_back(sc); vol.push_back(vNew); vw.push_back(vwNew);
        } else {
            n--;
            for (auto * a : {&x, &v, &fPair, &fData, &fCap, &fEmpty}){ a->resize(3*(size_t)(n + 1), 0.0); for (int k = 0; k < 3; k++) (*a)[3*gone + k] = (*a)[3*n + k]; a->resize(3*(size_t)n); }
            for (auto * a : {&scale, &vol, &vw}){ (*a)[gone] = (*a)[n]; a->resize(n); }
            if (anA == n) anA = gone; if (anB == n) anB = gone;        // the last bead moved into the gap
        }
    }
    if (changed){ xBuilt.clear(); setQuantiles(); updateCapture((double)p.capture/s); computeForces(); }
}

// ------------------------------------------------------------------------------------------------- run
GasMDResult GasMD::run(){
    if (const char *e = std::getenv("GMD_COOL")) p.coolSteps = std::strtoul(e, nullptr, 10);   // EXPERIMENT hook (GasMD.h): cooling-length test (resolution scan)
    const auto t0 = std::chrono::steady_clock::now();
    if (p.start.empty()) throw std::invalid_argument("GasMD: no starting model (the hybrid's last lattice model)");
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    gauss.reset();

    {   // the lattice model: drop beads at random, or add beads one d0 from a random bead (at least 0.8 d0 from all
        // others), to reach n; Maxwell-Boltzmann velocities at T0 (the melt temperature)
        std::vector<std::array<float,3>> P = p.start;
        std::shuffle(P.begin(), P.end(), gen);
        std::normal_distribution<double> g3(0.0, 1.0);
        const double dmin2 = 0.64*(double)d0*d0;
        if (P.size() > n){   // keep a random subset with no pair inside 0.8 d0 (a fine lattice packs far denser than d0)
            std::vector<std::array<float,3>> K; K.reserve(n);
            for (const auto & a : P){
                if (K.size() == n) break;
                bool clear = true;
                for (const auto & c : K){ const double dx = a[0]-c[0], dy = a[1]-c[1], dz = a[2]-c[2]; if (dx*dx + dy*dy + dz*dz < dmin2){ clear = false; break; } }
                if (clear) K.push_back(a);
            }
            P.swap(K);
        }
        for (unsigned long tries = 0; P.size() < n && tries < 1000ul*n; tries++){
            const auto a = P[(size_t)((uni(gen) + 1.0)*0.5*P.size()) % P.size()];
            double ux = g3(gen), uy = g3(gen), uz = g3(gen); const double r = std::sqrt(ux*ux + uy*uy + uz*uz);
            const std::array<float,3> b = {(float)(a[0] + d0*ux/r), (float)(a[1] + d0*uy/r), (float)(a[2] + d0*uz/r)};
            bool clear = true;
            for (const auto & c : P){ const double dx = b[0]-c[0], dy = b[1]-c[1], dz = b[2]-c[2]; if (dx*dx + dy*dy + dz*dz < dmin2){ clear = false; break; } }
            if (clear) P.push_back(b);
        }
        if (P.size() < n) throw std::runtime_error("GasMD: could not place the beads around the starting model");
        double c[3] = {0,0,0}; for (const auto & q : P) for (int k = 0; k < 3; k++) c[k] += q[k];
        for (double & q : c) q /= P.size();
        for (unsigned int i = 0; i < n; i++){
            for (int k = 0; k < 3; k++){ x[3*i+k] = P[i][k] - c[k]; v[3*i+k] = std::sqrt((double)p.T0)*gauss(gen); }
        }
        removeDrift();
        // the energy scale of the histogram term: the starting body's median local density
        densityTerms(nullptr, false);
        std::vector<double> r = rhoF; std::nth_element(r.begin(), r.begin() + r.size()/2, r.end());
        startMedianRho = r[r.size()/2]; rhoScale = startMedianRho;
    }

    const double dt = (double)p.dt*s, gamma = (double)p.friction/s;      // time unit: s (unit mass and energy)
    const double c1 = std::exp(-gamma*dt), c2 = std::sqrt(1.0 - c1*c1);
    const unsigned long total = p.coolSteps + p.holdSteps;
    const unsigned long reportEvery = std::max(1ul, total/std::max(1u, p.reports));
    const unsigned long snapEvery = p.snapshots ? std::max(1ul, total/p.snapshots) : 0;
    const double maxStep = 0.2*s;                                   // guard: no bead moves more than 0.2 s per step

    const double kick = (double)p.dataEvery*dt;
    tried[0] = tried[1] = taken[0] = taken[1] = 0; noRoom = atLimit = reachPushes = reachVetoes = 0;
    if (anchored){
        pickAnchors();
        if (p.verbose) printf("  GAS MD DMAX SPRING  beads %u and %u, %.2f A apart at the start, held at %.2f A (k %.1f / s^2)\n", anA, anB, pairDistance(anA, anB), dmaxA, (double)p.anchor);
    }
    const bool freeN = p.freeN;

    GasMDResult res;
    res.params = p; res.startN = n; res.d0 = d0; res.s = s; res.wallRadius = wallR; res.startMedianRho = startMedianRho;
    if (p.snapshots) for (unsigned int i = 0; i < n; i++) res.frameRadii.push_back((float)(0.5*d0*scale[i]));
    computeDataForce(); computeForces();
    std::vector<double> & f = fPair;
    for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*kick*fData[k];      // first half impulse

    if (p.verbose){
        printf("  GAS MD  N %u (from a body of %zu)  d0 %.3f A  s %.3f A  wall %.1f A  bins %u (data %u)  starting median density %.2f\n",
               n, p.start.size(), d0, s, wallR, maxbin, zeroBin, startMedianRho);
        printf("  T %.3f -> %.3f over %lu steps, hold %lu   dt %.4f  friction %.3f  data weight %.3f (every %u steps)  empty-bin weight %.1f\n",
               p.T0, p.T1, p.coolSteps, p.holdSteps, p.dt, p.friction, p.dataWeight, p.dataEvery, p.emptyWeight);
    }

    std::vector<int> label; std::vector<unsigned int> cont;
    auto record = [&](unsigned long step, double T){
        GasMDSnapshot sn; sn.step = step; sn.temperature = T;
        double ke = 0; for (double q : v) ke += q*q; sn.kinetic = ke/(3.0*n);
        sn.score = lastS; sn.clusters = clusterLabels(label, cont);
        sn.contactsPerAtom = std::accumulate(cont.begin(), cont.end(), 0.0)/n; sn.rg = radiusOfGyration();
        sn.positions.resize(n); for (unsigned int i = 0; i < n; i++) sn.positions[i] = {(float)x[3*i], (float)x[3*i+1], (float)x[3*i+2]};
        res.snapshots.push_back(std::move(sn));
    };

    unsigned long end = total, bodySize = 0;                    // the hold runs on until one piece (at most 2 x hold)
    for (unsigned long step = 0; step < end; step++){
        const double T = (step < p.coolSteps) ? p.T0*std::pow((double)p.T1/p.T0, (double)step/p.coolSteps) : p.T1;
        const double noise = c2*std::sqrt(T);
        for (size_t k = 0; k < 3*(size_t)n; k++){
            v[k] += 0.5*dt*f[k];                                    // B
        }
        for (unsigned int i = 0; i < n; i++){                       // guard against blow-ups from close contacts
            const double sp = std::sqrt(v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2]);
            if (sp*dt > maxStep) for (int k = 0; k < 3; k++) v[3*i+k] *= maxStep/(sp*dt);
        }
        for (size_t k = 0; k < 3*(size_t)n; k++){
            x[k] += 0.5*dt*v[k];                                    // A
            v[k] = c1*v[k] + noise*gauss(gen);                      // O
            x[k] += 0.5*dt*v[k];                                    // A
        }
        computeForces();
        for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*dt*f[k];   // B
        if ((step + 1) % p.captureEvery == 0) bodySize = updateCapture((double)p.capture/s);
        if (step + 1 == end && bodySize < n && end < total + p.holdSteps) end += p.captureEvery;
        if ((step + 1) % p.dataEvery == 0){                         // data impulse at the block boundary
            computeDataForce(); reachPush(fData);
            for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += kick*fData[k];
        }
        if (freeN && step < p.coolSteps && (step + 1) % 40 == 0) tryBeadChanges(T);
        if ((step + 1) % 100 == 0) removeDrift();

        if (snapEvery && step % snapEvery == 0) record(step, T);
        if (p.verbose && (step + 1) % reportEvery == 0){
            double ke = 0; for (double q : v) ke += q*q;
            const unsigned int cl = clusterLabels(label, cont);
            const double cpa = std::accumulate(cont.begin(), cont.end(), 0.0)/n;
            printf("  GAS MD %3lu%%  T %.4f (kinetic %.4f)  N %4u  clusters %5u  contacts/atom %5.2f  Rg %7.2f  S %.4E\n",
                   (step + 1)*100/total, T, ke/(3.0*n), n, cl, cpa, radiusOfGyration(), lastS);
            fflush(stdout);
        }
    }
    if (snapEvery) record(total, p.T1);

    // the model: largest piece, centred
    const unsigned int cl = clusterLabels(label, cont);
    std::vector<unsigned int> size(cl, 0); for (int l : label) size[l]++;
    const int big = (int)(std::max_element(size.begin(), size.end()) - size.begin());
    std::vector<unsigned int> keep; for (unsigned int i = 0; i < n; i++) if (label[i] == big) keep.push_back(i);
    double c[3] = {0,0,0}; for (unsigned int i : keep) for (int k = 0; k < 3; k++) c[k] += x[3*i+k];
    for (double & q : c) q /= keep.size();
    res.positions.reserve(keep.size());
    for (unsigned int i : keep) res.positions.push_back({(float)(x[3*i]-c[0]), (float)(x[3*i+1]-c[1]), (float)(x[3*i+2]-c[2])});
    for (unsigned int i : keep) res.radii.push_back((float)(0.5*d0*scale[i]));
    res.clusters = cl; res.finalN = (unsigned int)keep.size(); res.medianRho = medianRho;
    res.rg = radiusOfGyration(&keep);
    unsigned int maxC = 0; for (unsigned int i : keep) maxC = std::max(maxC, cont[i]);
    res.contactHistogram.assign(maxC + 1, 0);
    double cs = 0; for (unsigned int i : keep){ res.contactHistogram[cont[i]]++; cs += cont[i]; }
    res.contactsPerAtom = cs/keep.size();
    res.smoothScore = smoothScore();
    {   // ikeTama's score of the model beads
        std::vector<unsigned int> h(maxbin, 0);
        for (size_t a = 0; a < keep.size(); a++) for (size_t b = a + 1; b < keep.size(); b++){
            const unsigned int i = keep[a], j = keep[b];
            const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
            h[hardBin(std::sqrt(dx*dx + dy*dy + dz*dz), invBin, maxbin)]++;
        }
        res.score = pData->getScore(h);
        res.emptyBins = 0; for (unsigned int k = 0; k < zeroBin && k < maxbin; k++) if (h[k] == 0) res.emptyBins++;
    }
    res.dataFile = pData->getFilename(); res.dataRg = pData->getRg(); res.dmax = pData->getDmax();
    res.porodVolume = pData->getVolume(); res.binWidth = binWidth; res.bins = maxbin;
    { unsigned int a, b; res.longestPair = longestPair(a, b); }
    res.lastBinReach = reachL; res.reachPushes = reachPushes; res.removalVetoes = reachVetoes;
    res.additions = taken[1]; res.removals = taken[0];
    if (anchored) res.anchorDistance = pairDistance(anA, anB);
    res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (freeN && p.verbose)
        printf("  GAS MD FREE N  %u -> %u (limits %u..%u)  additions %lu of %lu  removals %lu of %lu  (no room %lu, at a limit %lu)\n",
               nStart, n, nLow, nHigh, taken[1], tried[1], taken[0], tried[0], noRoom, atLimit);
    if (anchored && p.verbose)
        printf("  GAS MD DMAX SPRING  end: %.2f A apart (dmax %.2f), contacts %u and %u\n", res.anchorDistance, dmaxA, anA < cont.size() ? cont[anA] : 0u, anB < cont.size() ? cont[anB] : 0u);
    if (p.verbose) printf("  GAS MD LAST BIN  longest pair %.2f A (last bin beyond %.2f A)  reach pushes %lu  removals vetoed %lu\n", res.longestPair, reachL, reachPushes, reachVetoes);
    if (p.verbose)
        printf("  GAS MD MODEL  atoms %u of %u (clusters %u)  score %.4E  empty bins %u  Rg %.2f (data %.2f)  contacts/atom %.2f  %.0f s\n",
               res.finalN, n, cl, res.score, res.emptyBins, res.rg, res.dataRg, res.contactsPerAtom, res.seconds);
    return res;
}

void GasMD::writePDB(const GasMDResult & r, const std::string & filename, const std::string & remark){
    std::ofstream out(filename);
    char line[160];
    auto rem = [&](const char * key, const std::string & value){
        snprintf(line, sizeof line, "REMARK 265 %33s : %s\n", key, value.c_str()); out << line; };
    auto num = [](double v, const char * fmt){ char b[256]; snprintf(b, sizeof b, fmt, v); return std::string(b); };
    const GasMDParams & q = r.params;
    out << "REMARK 265\nREMARK 265  GAS MD MODEL (lattice model refined as a cooling liquid of beads against P(r), Langevin dynamics)\n";
    if (!remark.empty()) out << "REMARK 265  " << remark << "\n";
    out << "REMARK 265\nREMARK 265  DATA\n";
    rem("P(r) FILE", r.dataFile);
    rem("DMAX", num(r.dmax, "%.2f (Angstroms)"));
    rem("BIN WIDTH", num(r.binWidth, "%.4f (Angstroms)"));
    rem("WORKING BINS", std::to_string(r.bins));
    rem("POROD VOLUME", num(r.porodVolume, "%.0f (Angstroms^3)"));
    rem("REAL Rg", num(r.dataRg, "%.3f (Angstroms)"));
    out << "REMARK 265\nREMARK 265  PARAMETERS\n";
    rem("SEED", std::to_string(q.seed));
    rem("ATOMS", std::to_string(r.startN) + num(q.fraction, " (%.3f x Porod count)"));
    if (q.anchor > 0) rem("DMAX SPRING", num(q.anchor, "%.1f / s^2 holding the two beads farthest apart at the start at dmax"));
    if (q.freeN) rem("FREE BEAD COUNT", num(q.nMin, "%.3f") + num(q.nMax, " .. %.3f x the starting count while cooling"));
    rem("EDGE RADIUS", num(r.d0/2.0, "%.3f"));             // the bead radius: icpose and densrefine read it
    rem("PAIR MINIMUM d0", num(r.d0, "%.4f (Angstroms; 2 x bin width x sqrt(3)/6, the lattice bead)"));
    rem("BEAD SIZES", q.sizeRatio > 0 && q.sizeRatio < 1 ? num(r.d0/2.0, "two, radius %.3f") + num(r.d0/2.0/q.sizeRatio, " and %.3f (half each, P(r) weighted by volume)") : std::string("one"));
    rem("START", "lattice model of " + std::to_string(q.start.size()) + " beads");
    rem("PAIR TERMS", num(r.s, "WCA hard core (s %.4f A), ") + (q.histogram == "none" ? std::string("no histogram") : q.histogram + " histogram of local density relative to the model's median")
                       + (q.contacts ? std::string(", contact-count target relative to the model's mean") : std::string()));
    rem("MEDIAN LOCAL DENSITY", num(r.startMedianRho, "%.3f at the start") + num(r.medianRho, ", %.3f at the end"));
    rem("EMPTY-BIN WEIGHT", num(q.emptyWeight, "%.1f x N per empty bin (smoothed histogram)"));
    rem("WALL RADIUS", num(r.wallRadius, "%.2f (Angstroms)"));
    rem("TEMPERATURE", num(q.T0, "%.4f") + num(q.T1, " -> %.4f"));
    rem("COOLING STEPS", std::to_string(q.coolSteps));
    rem("HOLD STEPS", std::to_string(q.holdSteps));
    rem("TIME STEP", num(q.dt, "%.4f (time unit s sqrt(m/energy unit))"));
    rem("FRICTION", num(q.friction, "%.4f per time unit"));
    rem("CAPTURE", num(q.capture, "%.3f energy units / s towards the body, once it holds most beads"));
    rem("DATA WEIGHT", num(q.dataWeight, "%.4f (data energy = weight x N x ln(S + floor))") + std::string(", ") + q.divergence + " divergence to the plain P(r) bin areas" + num(q.scoreFloor, ", floor %.2E") + num(q.dataEvery, ", every %.0f steps") + num(q.maxDataForce, ", cap %.2f / s"));
    rem("CONTACT DISTANCE", num(q.contactRange, "%.3f x d0"));
    out << "REMARK 265\nREMARK 265  SCORES\n";
    rem("P(r) SCORE (ikeTama D_KL)", num(r.score, "%.6E"));
    rem("EMPTY BINS UP TO DMAX", std::to_string(r.emptyBins));
    rem("ATOMS IN MODEL", std::to_string(r.finalN));
    rem("CLUSTERS AT THE END", std::to_string(r.clusters));
    rem("MODEL Rg", num(r.rg, "%.3f (Angstroms)"));
    rem("CONTACTS PER ATOM", num(r.contactsPerAtom, "%.3f"));
    { std::string h; for (size_t c = 0; c < r.contactHistogram.size(); c++) h += (c ? " " : "") + std::to_string(r.contactHistogram[c]);
      rem("ATOMS WITH 0,1,2.. CONTACTS", h); }
    rem("RUN TIME", num(r.seconds, "%.1f (seconds)"));
    out << "REMARK 265\n";
    for (size_t i = 0; i < r.positions.size(); i++){
        const auto & c = r.positions[i];
        const float rad = i < r.radii.size() ? r.radii[i] : 0.0f;     // B-factor column: bead radius
        snprintf(line, sizeof line, "ATOM  %5zu  CA  ALA %c%4zu    %8.3f%8.3f%8.3f  1.00%6.2f           C\n",
                 (i % 99999) + 1, 'A' + (char)((i/9999) % 26), (i % 9999) + 1, c[0], c[1], c[2], rad);
        out << line;
    }
    out << "END\n";
}

void GasMD::writeFrames(const GasMDResult & r, const std::string & filename, bool append){
    std::ofstream out(filename, append ? std::ios::app : std::ios::trunc);
    char line[160];
    for (size_t m = 0; m < r.snapshots.size(); m++){
        const GasMDSnapshot & sn = r.snapshots[m];
        snprintf(line, sizeof line, "MODEL     %4zu\nREMARK 265 STAGE GasMD\n", m + 1); out << line;
        snprintf(line, sizeof line, "REMARK 265 STEP %lu  T %.5f  KINETIC %.5f  SCORE %.6E  CLUSTERS %u  CONTACTS/ATOM %.3f  Rg %.3f\n",
                 sn.step, sn.temperature, sn.kinetic, sn.score, sn.clusters, sn.contactsPerAtom, sn.rg); out << line;
        for (size_t i = 0; i < sn.positions.size(); i++){
            const auto & c = sn.positions[i];
            const double b = i < r.frameRadii.size() ? r.frameRadii[i] : 0.0;   // B column: bead radius
            snprintf(line, sizeof line, "ATOM  %5zu  CA  ALA %c%4zu    %8.3f%8.3f%8.3f  1.00%6.2f           C\n",
                     (i % 99999) + 1, 'A' + (char)((i/9999) % 26), (i % 9999) + 1, c[0], c[1], c[2], b);
            out << line;
        }
        out << "ENDMDL\n";
    }
    out << "END\n";
}
