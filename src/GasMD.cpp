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
#include "GasMD.h"
#include <sastools/PofRData.h>
extern "C" {
#include <libqhull/qhull_a.h>
}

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
inline unsigned int hardBin(double d, double invBin, unsigned int maxbin){
    // PofRData::convertToBin: lower < d <= upper, distances on a bin edge go to the lower bin
    const double r = d*invBin, f = std::floor(r);
    unsigned int b = (r - f <= 1000*FLT_EPSILON) ? (unsigned int)(f > 0 ? f - 1 : 0) : (unsigned int)f;
    return b < maxbin ? b : maxbin - 1;
}

// spread a distance over the bins: kernel 1, linear (hat) between the two nearest bin centres; kernel 2, quadratic
// B-spline over the three nearest (continuous gradient). Writes up to 3 bins, weights and d(weight)/dd; returns the count
inline int spread(double d, double ib, unsigned int maxbin, int kernel, int * bin, double * wt, double * dw){
    const double u = d*ib - 0.5;
    auto clampBin = [&](long k){ return (int)std::min<long>((long)maxbin - 1, std::max<long>(0, k)); };
    if (kernel == 2){
        const long k = std::lround(u); const double t = u - k;
        bin[0] = clampBin(k - 1); bin[1] = clampBin(k); bin[2] = clampBin(k + 1);
        wt[0] = 0.5*(0.5 - t)*(0.5 - t); wt[1] = 0.75 - t*t; wt[2] = 0.5*(0.5 + t)*(0.5 + t);
        dw[0] = -(0.5 - t)*ib; dw[1] = -2.0*t*ib; dw[2] = (0.5 + t)*ib;
        return 3;
    }
    const long k0 = (long)std::floor(u);
    if (k0 < 0){ bin[0] = 0; wt[0] = 1.0; dw[0] = 0.0; return 1; }
    if (k0 + 1 >= (long)maxbin){ bin[0] = (int)maxbin - 1; wt[0] = 1.0; dw[0] = 0.0; return 1; }
    const double f = u - k0;
    bin[0] = (int)k0; bin[1] = (int)k0 + 1; wt[0] = 1.0 - f; wt[1] = f; dw[0] = -ib; dw[1] = ib;
    return 2;
}
}

GasMD::GasMD(PofRData *data, GasMDParams params) : pData(data), p(params), gen(params.seed) {
    binWidth = (float)pData->getBinWidth();
    if (p.channels > 0){ binWidth = (float)(pData->getDmax()/p.channels); p.kernel = 2; }   // coarser resolution: the B-spline target is built from the curve
    invBin = 1.0f/binWidth;
    const double rLattice = binWidth*std::sqrt(3.0)/6.0;            // lattice bead radius
    const double rl = rLattice*std::sqrt(7.0)/2.0;                  // ikeTama bead volume convention (as --pgas)
    const double vBead = 4.0/3.0*M_PI*rl*rl*rl;
    const double vp = pData->getVolume();
    // automatic schedule from the data: cooling ~ n_s^2 (n_s = Dmax / bin width, the particle size in bead spacings:
    // the gas rearranges across the particle by diffusion), refinement 1/20 of it, cull interval 1/60 of it
    const double ns = std::max(1.0, (double)pData->getDmax()/binWidth);
    if (p.coolSteps == 0 && p.start.empty()) p.coolSteps = (unsigned long)std::lround(500.0*ns*ns);   // from given positions: no cooling
    if (p.holdSteps == 0) p.holdSteps = std::max(1000ul, p.coolSteps/20);
    if (p.cull){
        if (p.cullEvery == 0) p.cullEvery = std::max(200ul, p.coolSteps/60);
        p.cullAnchor = true; p.cullConnected = true; if (p.cullTol == 0.1f) p.cullTol = 0.5f;
    }
    // cap of the rescaled cull: the atom count at which the pair size reaches 2 x targetRadiusBins x bin width
    if (p.rescale && p.targetRadiusBins > 0){
        const double dT = 2.0*p.targetRadiusBins*binWidth/p.atomScale;
        nTarget = (unsigned int)std::max(4l, std::lround(std::sqrt(2.0)*vp/(dT*dT*dT)));
    }
    n = p.atoms > 0 ? p.atoms : (p.cullEvery && nTarget ? (unsigned int)std::lround(p.cullStart*nTarget)
                                                         : (unsigned int)std::lround(p.fraction*vp/vBead));
    vpStore = vp; nPorod = (unsigned int)std::max(2l, std::lround(p.fraction*vp/vBead));
    if (vp <= 0 || n < (p.rescale ? 2u : 4u)) throw std::invalid_argument("GasMD: cannot size the model from the Porod volume");
    d0 = p.atomScale*(float)std::cbrt(std::sqrt(2.0)*vp/n);         // atomScale 1: the close-packed solid of n atoms fills the Porod volume
    if (p.latticeSize) d0 = (float)(2.0*rLattice);                  // the lattice models' bead: radius = bin width x sqrt(3)/6
    if (p.radiusBins > 0) d0 = 2.0f*p.radiusBins*binWidth;          // radius as a share of the bin width (data resolution)
    if (p.minRadiusBins > 0) d0 = std::max(d0, 2.0f*p.minRadiusBins*binWidth);   // hard floor on the spacing
    s = d0/(float)std::pow(2.0, 1.0/6.0);
    rcut = 2.5f*s;
    if (p.well){
        if (p.minRadiusBins <= 0) throw std::invalid_argument("GasMD: the well potential needs a hard radius (minRadiusBins)");
        dHard = 2.0*p.minRadiusBins*binWidth; wTail = 0.5*dHard;
        d0 = (float)std::max((double)d0, dHard); s = d0/(float)std::pow(2.0, 1.0/6.0); rcut = (float)(d0 + wTail);
    }
    wallR = 0.65f*pData->getDmax();                                // the particle fits in a sphere of radius dmax/sqrt(3) at most

    maxbin = std::max((unsigned int)hardBin(2.0*(wallR + 2.0*d0), invBin, 1u<<30) + 2, (unsigned int)pData->getShannonBins());
    pData->setScoringFunction(maxbin);
    zeroBin = p.channels > 0 ? (unsigned int)std::ceil(pData->getDmax()*invBin) : pData->getZeroBin();
    if (p.channels > 0) maxbin = std::max(maxbin, zeroBin + 3);
    target.assign(maxbin, 0.0f);
    const float * w = pData->getWorkingProbabilityPerBin();
    for (unsigned int k = 0; k < maxbin; k++) target[k] = (k < zeroBin) ? w[k] : 0.0f;
    scoreBins = zeroBin;
    if (p.kernel == 2){
        // the model histogram spreads each distance with the B-spline: build the data's histogram the same way, by
        // integrating its P(r) curve (linear between the points, negatives clipped) against each bin's B-spline weight
        std::vector<float> t2(maxbin, 0.0f);
        const unsigned int np = pData->getTotal();
        double tot = 0.0;
        for (unsigned int i = 0; i + 1 < np; i++){
            const double r0 = pData->getXDataAt(i), r1 = pData->getXDataAt(i + 1);
            const double p0 = std::max(0.0f, pData->getYDataAt(i)), p1 = std::max(0.0f, pData->getYDataAt(i + 1));
            const int sub = std::max(1, (int)std::ceil((r1 - r0)/0.05));
            for (int m = 0; m < sub; m++){
                const double f = (m + 0.5)/sub, r = r0 + f*(r1 - r0), pr = (p0 + f*(p1 - p0))*(r1 - r0)/sub;
                if (pr <= 0 || r <= 0) continue;
                int kb[3]; double kw[3], kd[3];
                const int nk = spread(r, invBin, maxbin, 2, kb, kw, kd);
                for (int q = 0; q < nk; q++) t2[kb[q]] += (float)(pr*kw[q]);
                tot += pr;
            }
        }
        if (tot > 0) for (float & t : t2) t /= (float)tot;
        target.swap(t2);
        scoreBins = std::min(maxbin, zeroBin + 1);
    }

    x.assign(3*n, 0.0); v.assign(3*n, 0.0); fPair.assign(3*n, 0.0); fData.assign(3*n, 0.0); fCap.assign(3*n, 0.0);
    coeff.assign(maxbin, 0.0);
    nRef = p.rescale ? nPorod : n; floorNow = p.scoreFloor; muNow = p.mu; coordNow = p.coordWeight;
    wgt.assign(n, 1.0);
}

void GasMD::setPositions(const std::vector<double> & xyz){
    if (xyz.size() != 3*(size_t)n) throw std::invalid_argument("GasMD::setPositions: expected 3N coordinates");
    x = xyz; wgt.assign(n, 1.0);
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

// well potential: hard core (WCA) inside dh, a flat well of depth 1 out to the soft radius d0, and a half-cosine
// rise to zero over wTail. Returns U(r); g = -dU/dr / r
inline double wellU(double r2, double dh, double ds, double wT, double & g){
    const double r = std::sqrt(r2);
    if (r < dh){
        const double sh2 = dh*dh/std::pow(2.0, 1.0/3.0), sr2 = sh2/r2, sr6 = sr2*sr2*sr2;
        g = 24.0*(2.0*sr6*sr6 - sr6)/r2; return 4.0*(sr6*sr6 - sr6);   // WCA minimum -1 at dh: continuous with the well
    }
    if (r <= ds){ g = 0.0; return -1.0; }
    if (r < ds + wT){
        const double t = M_PI*(r - ds)/wT;
        g = -0.5*M_PI/wT*std::sin(t)/r; return -0.5*(1.0 + std::cos(t));
    }
    g = 0.0; return 0.0;
}

// Lennard-Jones, shifted to zero at the cutoff
double GasMD::pairEnergy(std::vector<double> * forces){
    buildCells(rcut);
    const double s2 = (double)s*s, rc2 = (double)rcut*rcut, rmin2 = (double)d0*d0;
    const double sr6c = std::pow(s2/rc2, 3), shift = 4.0*(sr6c*sr6c - sr6c);
    const bool val = p.valence > 0 && bonds.size() == (size_t)n*p.valence;
    if (wgt.size() != n) wgt.assign(n, 1.0);
    double e = 0.0;
    #pragma omp parallel for schedule(dynamic, 64) reduction(+:e)
    for (int i = 0; i < (int)n; i++){
        int c[3];
        for (int k = 0; k < 3; k++) c[k] = std::min(nc - 1, std::max(0, (int)((x[3*i+k] - origin)/cellSize)));
        double fx = 0, fy = 0, fz = 0;
        for (int a = std::max(0, c[0]-1); a <= std::min(nc-1, c[0]+1); a++)
        for (int b = std::max(0, c[1]-1); b <= std::min(nc-1, c[1]+1); b++)
        for (int q = std::max(0, c[2]-1); q <= std::min(nc-1, c[2]+1); q++)
            for (int j = head[((size_t)a*nc + b)*nc + q]; j >= 0; j = next[j]){
                if (j == i) continue;
                const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
                const double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 >= rc2) continue;
                if (p.well){
                    double gw; const double u = wellU(r2, dHard, d0, wTail, gw), w = wgt[i]*wgt[j];
                    e += 0.5*w*u; fx += w*gw*dx; fy += w*gw*dy; fz += w*gw*dz; continue;
                }
                const bool attract = !val || bonded(i, j) || bonded(j, i);
                if (!attract && r2 >= rmin2) continue;               // outside the group: repulsion only (WCA)
                const double sr2 = s2/r2, sr6 = sr2*sr2*sr2, w = wgt[i]*wgt[j];
                const double u = attract ? 4.0*(sr6*sr6 - sr6) - shift : 4.0*(sr6*sr6 - sr6) + 1.0;
                e += 0.5*w*u;                                        // each pair seen from both atoms
                const double g = w*24.0*(2.0*sr6*sr6 - sr6)/r2;      // -dU/dr / r
                fx += g*dx; fy += g*dy; fz += g*dz;
            }
        if (forces){ (*forces)[3*i] += fx; (*forces)[3*i+1] += fy; (*forces)[3*i+2] += fz; }
    }
    return e;
}

bool GasMD::bonded(int i, int j) const {
    const int * b = &bonds[(size_t)i*p.valence];
    for (unsigned int k = 0; k < p.valence; k++) if (b[k] == j) return true;
    return false;
}

// valence: each atom's `valence` nearest atoms within the Lennard-Jones cutoff
void GasMD::updateBonds(){
    if (p.valence == 0) return;
    buildCells(rcut);
    const double rc2 = (double)rcut*rcut;
    bonds.assign((size_t)n*p.valence, -1);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < (int)n; i++){
        std::vector<std::pair<double,int>> cand;
        int c[3];
        for (int k = 0; k < 3; k++) c[k] = std::min(nc - 1, std::max(0, (int)((x[3*i+k] - origin)/cellSize)));
        for (int a = std::max(0, c[0]-1); a <= std::min(nc-1, c[0]+1); a++)
        for (int b = std::max(0, c[1]-1); b <= std::min(nc-1, c[1]+1); b++)
        for (int q = std::max(0, c[2]-1); q <= std::min(nc-1, c[2]+1); q++)
            for (int j = head[((size_t)a*nc + b)*nc + q]; j >= 0; j = next[j]){
                if (j == i) continue;
                const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
                const double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < rc2) cand.push_back({r2, j});
            }
        const size_t k = std::min<size_t>(p.valence, cand.size());
        std::partial_sort(cand.begin(), cand.begin() + k, cand.end());
        for (size_t m = 0; m < k; m++) bonds[(size_t)i*p.valence + m] = cand[m].second;
    }
}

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
    if (wgt.size() != n) wgt.assign(n, 1.0);
    const double ib = invBin, G = forces ? gravityNow : 0.0, soft2 = (double)d0*d0;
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
                double g = 0.0;
                const double w = wgt[i]*wgt[j];
                int kb[3]; double kw[3], kd[3];
                const int nk = spread(d, ib, maxbin, p.kernel, kb, kw, kd);
                for (int q = 0; q < nk; q++){ hs[kb[q]] += w*kw[q]; if (a) g += w*(*a)[kb[q]]*kd[q]; }   // g: dE/dd
                if (hard) hh[hardBin(d, ib, maxbin)]++;
                if (forces && G > 0.0){                                  // softened 1/r attraction between all pairs
                    const double q = d*d + soft2, c = G/(q*std::sqrt(q));
                    fx -= c*dx; fy -= c*dy; fz -= c*dz;
                    fl[3*j] += c*dx; fl[3*j+1] += c*dy; fl[3*j+2] += c*dz;
                }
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

double GasMD::scoreOf(const std::vector<double> & h) const {
    double H = 0.0; for (double c : h) H += c;
    if (H <= 0) return INFINITY;
    double S = 0.0;
    for (unsigned int k = 0; k < scoreBins && k < maxbin; k++){ const double d = h[k]/H - target[k]; S += d*d; }
    return S*invBin;
}

// a_m = d(lambda N ln S)/dh_m
void GasMD::coefficients(const std::vector<double> & h, double S, std::vector<double> & a) const {
    double H = 0.0; for (double c : h) H += c;
    double D = 0.0;
    for (unsigned int k = 0; k < scoreBins && k < maxbin; k++){ const double q = h[k]/H; D += (q - target[k])*q; }
    const double pre = (double)p.dataWeight*(p.rescale ? n : nRef)/(S + floorNow)*invBin*2.0/H;   // rescale: the force scales with the atoms present
    a.assign(maxbin, 0.0);
    for (unsigned int m = 0; m < maxbin; m++){
        const double q = h[m]/H;
        a[m] = pre*(((m < scoreBins) ? (q - target[m]) : 0.0) - D);
    }
}

double GasMD::smoothScore(){ std::vector<double> h; histograms(h, nullptr, nullptr, nullptr); return scoreOf(h); }

double GasMD::hardScore(){
    std::vector<double> h; std::vector<unsigned int> hh;
    histograms(h, &hh, nullptr, nullptr);
    return pData->getScore(hh);
}

double GasMD::dataEnergy(std::vector<double> * forces){
    std::vector<double> h, a;
    histograms(h, nullptr, nullptr, nullptr);
    const double S = scoreOf(h);
    if (forces){
        coefficients(h, S, a);
        std::vector<double> tmp;
        histograms(tmp, nullptr, forces, &a);
    }
    return (double)p.dataWeight*(p.rescale ? n : nRef)*std::log(S + floorNow);
}

// ------------------------------------------------------------------------------------------------- analysis
unsigned int GasMD::clusterLabels(std::vector<int> & label, std::vector<unsigned int> & contacts){
    const double rc = (double)p.contactRange*d0, rc2 = rc*rc;
    buildCells(std::max((float)rc, rcut));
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
                if (dx*dx + dy*dy + dz*dz >= rc2) continue;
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
    if (cl == 1 || strength <= 0.0 || 2*size[big] < n) return size[big];          // not condensed yet: no capture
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

void GasMD::smoothContacts(std::vector<double> & c){
    const double r1 = 1.2*d0, r2 = 1.5*d0, r22 = r2*r2;
    buildCells(rcut);
    c.assign(n, 0.0);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < (int)n; i++){
        int cc[3]; double ci = 0.0;
        for (int k = 0; k < 3; k++) cc[k] = std::min(nc - 1, std::max(0, (int)((x[3*i+k] - origin)/cellSize)));
        for (int a = std::max(0, cc[0]-1); a <= std::min(nc-1, cc[0]+1); a++)
        for (int b = std::max(0, cc[1]-1); b <= std::min(nc-1, cc[1]+1); b++)
        for (int q = std::max(0, cc[2]-1); q <= std::min(nc-1, cc[2]+1); q++)
            for (int j = head[((size_t)a*nc + b)*nc + q]; j >= 0; j = next[j]){
                if (j == i) continue;
                const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
                const double r2v = dx*dx + dy*dy + dz*dz;
                if (r2v >= r22) continue;
                const double r = std::sqrt(r2v);
                ci += wgt[j]*(r <= r1 ? 1.0 : 0.5*(1.0 + std::cos(M_PI*(r - r1)/(r2 - r1))));
            }
        c[i] = ci;
    }
}

void GasMD::updatePartners(bool redraw, double strength){
    const unsigned int K = std::min(p.partners, n - 1);
    fPart.assign(3*(size_t)n, 0.0);
    if (K == 0 || strength <= 0) return;
    if (redraw || partnerIdx.size() != (size_t)K*n){
        partnerIdx.assign((size_t)K*n, 0);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::uniform_int_distribution<unsigned int> pick(0, n - 2);
        std::vector<std::pair<double,int>> d(n);
        for (unsigned int i = 0; i < n; i++){
            if (u01(gen) < p.partnerNear){                      // the nearest atoms
                for (unsigned int j = 0; j < n; j++){
                    const double dx = x[3*j]-x[3*i], dy = x[3*j+1]-x[3*i+1], dz = x[3*j+2]-x[3*i+2];
                    d[j] = {j == i ? 1e300 : dx*dx + dy*dy + dz*dz, (int)j};
                }
                std::partial_sort(d.begin(), d.begin() + K, d.end());
                for (unsigned int m = 0; m < K; m++) partnerIdx[(size_t)K*i + m] = d[m].second;
            } else {                                            // a random set of the gas (with replacement, never itself)
                for (unsigned int m = 0; m < K; m++){ unsigned int j = pick(gen); if (j >= i) j++; partnerIdx[(size_t)K*i + m] = (int)j; }
            }
        }
    }
    std::vector<double> c; smoothContacts(c);
    for (unsigned int i = 0; i < n; i++){
        const double w = std::max(0.0, 1.0 - c[i]/std::max(1e-9, (double)p.partnerMin));
        if (w <= 0) continue;
        double g[3] = {0,0,0};
        for (unsigned int m = 0; m < K; m++){
            const int j = partnerIdx[(size_t)K*i + m];
            const double dx = x[3*j]-x[3*i], dy = x[3*j+1]-x[3*i+1], dz = x[3*j+2]-x[3*i+2];
            const double r = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (r < 1e-9) continue;
            g[0] += dx/r; g[1] += dy/r; g[2] += dz/r;
        }
        for (int k = 0; k < 3; k++) fPart[3*i+k] = strength*w*g[k]/K;
    }
}

void GasMD::removeDrift(){
    double cv[3] = {0,0,0};
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) cv[k] += v[3*i+k];
    for (double & q : cv) q /= n;
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) v[3*i+k] -= cv[k];
}



// ------------------------------------------------------------------------------------------------- coordination
double GasMD::coordEnergy(std::vector<double> * forces){
    if (coordNow <= 0) return 0.0;
    const double r2 = std::min((double)p.coordOuter*d0, (double)rcut), r1 = std::min((double)p.coordInner*d0, 0.999*r2), r22 = r2*r2;
    buildCells(rcut);
    std::vector<double> c(n, 0.0);
    auto sw = [&](double r, double * ds){            // switching function and its derivative
        if (r <= r1){ if (ds) *ds = 0.0; return 1.0; }
        const double t = M_PI*(r - r1)/(r2 - r1);
        if (ds) *ds = -0.5*std::sin(t)*M_PI/(r2 - r1);
        return 0.5*(1.0 + std::cos(t));
    };
    auto visit = [&](int i, auto && fn){
        int cc[3];
        for (int k = 0; k < 3; k++) cc[k] = std::min(nc - 1, std::max(0, (int)((x[3*i+k] - origin)/cellSize)));
        for (int a = std::max(0, cc[0]-1); a <= std::min(nc-1, cc[0]+1); a++)
        for (int b = std::max(0, cc[1]-1); b <= std::min(nc-1, cc[1]+1); b++)
        for (int q = std::max(0, cc[2]-1); q <= std::min(nc-1, cc[2]+1); q++)
            for (int j = head[((size_t)a*nc + b)*nc + q]; j >= 0; j = next[j]){
                if (j == i) continue;
                const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
                const double r2v = dx*dx + dy*dy + dz*dz;
                if (r2v >= r22) continue;
                fn(j, dx, dy, dz, std::sqrt(r2v));
            }
    };
    #pragma omp parallel for schedule(dynamic, 64)
    for (int i = 0; i < (int)n; i++){
        double ci = 0.0;
        visit(i, [&](int j, double, double, double, double r){ ci += wgt[j]*sw(r, nullptr); });
        c[i] = ci;
    }
    const double lo = p.coordMin, hi = p.coordMax, k = coordNow;
    std::vector<double> dfdc(n, 0.0);
    double e = 0.0;
    for (unsigned int i = 0; i < n; i++){
        double f = 0.0, d = 0.0;
        if (c[i] < lo){ f = (lo - c[i])*(lo - c[i]); d = -2.0*(lo - c[i]); }
        else if (hi > 0 && c[i] > hi){ f = (c[i] - hi)*(c[i] - hi); d = 2.0*(c[i] - hi); }
        e += k*wgt[i]*f; dfdc[i] = k*wgt[i]*d;
    }
    if (forces){
        #pragma omp parallel for schedule(dynamic, 64)
        for (int i = 0; i < (int)n; i++){
            double fx = 0, fy = 0, fz = 0;
            visit(i, [&](int j, double dx, double dy, double dz, double r){
                double ds; sw(r, &ds);
                if (ds == 0.0) return;
                // dE/dx_i = sum_j (dfdc_i w_j + dfdc_j w_i) ds/dr (x_i - x_j)/r
                const double g = (dfdc[i]*wgt[j] + dfdc[j]*wgt[i])*ds/r;
                fx -= g*dx; fy -= g*dy; fz -= g*dz;
            });
            (*forces)[3*i] += fx; (*forces)[3*i+1] += fy; (*forces)[3*i+2] += fz;
        }
    }
    return e;
}

// ------------------------------------------------------------------------------------------------- hull
// V = 1/6 sum over outward triangles a.(b x c): dV/da = (b x c)/6 summed over the triangles at a
double GasMD::hullVolume(std::vector<double> * grad){
    if (n < 4) return 0.0;
    double c[3] = {0,0,0};
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) c[k] += x[3*i+k];
    for (double & q : c) q /= n;
    std::vector<coordT> pts(3*(size_t)n);
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) pts[3*i+k] = x[3*i+k] - c[k];
    char flags[] = "qhull Qt FA";
    double V = 0.0;
    if (!qh_new_qhull(3, (int)n, pts.data(), 0, flags, nullptr, nullptr)){
        V = qh totvol;
        if (grad){
            facetT *facet; vertexT *vertex, **vertexp;
            FORALLfacets {
                int id[3], m = 0;
                FOREACHvertex_(facet->vertices){ if (m < 3) id[m] = qh_pointid(vertex->point); m++; }
                if (m != 3) continue;
                const double * a = &pts[3*id[0]], * b = &pts[3*id[1]], * d = &pts[3*id[2]];
                const double u[3] = {b[0]-a[0], b[1]-a[1], b[2]-a[2]}, w[3] = {d[0]-a[0], d[1]-a[1], d[2]-a[2]};
                const double nrm[3] = {u[1]*w[2]-u[2]*w[1], u[2]*w[0]-u[0]*w[2], u[0]*w[1]-u[1]*w[0]};
                if (nrm[0]*facet->normal[0] + nrm[1]*facet->normal[1] + nrm[2]*facet->normal[2] < 0) std::swap(id[1], id[2]);
                for (int r = 0; r < 3; r++){
                    const double * P = &pts[3*id[(r+1)%3]], * Q = &pts[3*id[(r+2)%3]];
                    (*grad)[3*id[r]]   += (P[1]*Q[2] - P[2]*Q[1])/6.0;
                    (*grad)[3*id[r]+1] += (P[2]*Q[0] - P[0]*Q[2])/6.0;
                    (*grad)[3*id[r]+2] += (P[0]*Q[1] - P[1]*Q[0])/6.0;
                }
            }
        }
    }
    qh_freeqhull(!qh_ALL);
    int curlong, totlong; qh_memfreeshort(&curlong, &totlong);
    return V;
}

double GasMD::hullEnergy(std::vector<double> * forces, double weight){
    const double cap = (double)p.hullRatio*pData->getVolume();
    std::vector<double> g; if (forces) g.assign(3*(size_t)n, 0.0);
    const double V = hullVolume(forces ? &g : nullptr);
    const double excess = std::max(0.0, V/cap - 1.0);
    if (forces && excess > 0.0){
        const double dEdV = 2.0*weight*nRef*excess/cap;
        for (size_t k = 0; k < g.size(); k++) (*forces)[k] -= dEdV*g[k];
    }
    return weight*nRef*excess*excess;
}

// ------------------------------------------------------------------------------------------------- add / remove
double GasMD::pairEnergyOf(const double * y, int skip) const {
    const double s2 = (double)s*s, rc2 = (double)rcut*rcut;
    const double sr6c = std::pow(s2/rc2, 3), shift = 4.0*(sr6c*sr6c - sr6c);
    double e = 0.0;
    for (unsigned int j = 0; j < n; j++){
        if ((int)j == skip) continue;
        const double dx = y[0]-x[3*j], dy = y[1]-x[3*j+1], dz = y[2]-x[3*j+2];
        const double r2 = dx*dx + dy*dy + dz*dz;
        if (r2 >= rc2) continue;
        if (p.well){ double gw; e += wellU(r2, dHard, d0, wTail, gw); continue; }
        const double sr6 = std::pow(s2/r2, 3);
        e += 4.0*(sr6*sr6 - sr6) - shift;
    }
    return e;
}

void GasMD::binShare(double d, double w, std::vector<double> & h) const {
    int kb[3]; double kw[3], kd[3];
    const int nk = spread(d, invBin, maxbin, p.kernel, kb, kw, kd);
    for (int q = 0; q < nk; q++) h[kb[q]] += w*kw[q];
}

// Metropolis add/remove at temperature T; h is the smoothed histogram of the current atoms (kept up to date)
unsigned int GasMD::exchangeMoves(double T, std::vector<double> & h, unsigned int & added, unsigned int & removed){
    std::vector<int> label; std::vector<unsigned int> cont;
    clusterLabels(label, cont);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> gauss(0.0, 1.0);
    const unsigned int lo = std::max(2u, (unsigned int)std::ceil((1.0 - p.band)*nRef)), hi = (unsigned int)std::floor((1.0 + p.band)*nRef);
    const unsigned int moves = std::max(1u, (unsigned int)std::lround(p.exchange*n));
    const double lambdaN = (double)p.dataWeight*nRef;
    double S = scoreOf(h);
    unsigned int accepted = 0;
    std::vector<double> trial;
    for (unsigned int m = 0; m < moves; m++){
        const bool add = uni(gen) < 0.5;
        exTried[add]++;
        if (add && n >= hi){ exBand[1]++; continue; }
        if (!add && n <= lo){ exBand[0]++; continue; }
        if (!add){
            // remove a loosely bound atom (at most 4 contacts)
            std::vector<unsigned int> loose; for (unsigned int i = 0; i < n; i++) if (p.exchangeAny || cont[i] <= 4) loose.push_back(i);
            if (loose.empty()){ exNoCandidate[0]++; continue; }
            const unsigned int i = loose[(size_t)(uni(gen)*loose.size()) % loose.size()];
            if (p.exchangeConnected){                                   // keep the body connected: no removal that splits it
                const double rc2 = (double)p.contactRange*d0*(double)p.contactRange*d0;
                auto isNear = [&](unsigned int a2, unsigned int b2){
                    const double dx = x[3*a2]-x[3*b2], dy = x[3*a2+1]-x[3*b2+1], dz = x[3*a2+2]-x[3*b2+2];
                    return dx*dx + dy*dy + dz*dz < rc2; };
                std::vector<unsigned int> nbr, members;
                for (unsigned int j = 0; j < n; j++) if (j != i && label[j] == label[i]){ members.push_back(j); if (isNear(i, j)) nbr.push_back(j); }
                if (nbr.size() >= 2){
                    std::vector<char> seen(n, 0); std::vector<unsigned int> stack{nbr[0]}; seen[nbr[0]] = 1; size_t reached = 1;
                    while (!stack.empty()){
                        const unsigned int c = stack.back(); stack.pop_back();
                        for (unsigned int j : members) if (!seen[j] && isNear(c, j)){ seen[j] = 1; reached++; stack.push_back(j); }
                    }
                    if (reached < members.size()){ exSplit++; continue; }
                }
            }
            trial = h;
            for (unsigned int j = 0; j < n; j++) if (j != i){
                const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
                binShare(std::sqrt(dx*dx + dy*dy + dz*dz), -wgt[i]*wgt[j], trial);
            }
            const double S2 = scoreOf(trial);
            const double dE = (p.exchangeData ? 0.0 : -pairEnergyOf(&x[3*i], (int)i)) + lambdaN*(std::log(S2 + floorNow) - std::log(S + floorNow)) + muNow;
            exSumDE[0] += dE;
            if (dE <= 0 || uni(gen) < std::exp(-dE/std::max(T, 1e-12))){
                const unsigned int last = n - 1;              // swap with the last atom and shrink
                for (int k = 0; k < 3; k++){ x[3*i+k] = x[3*last+k]; v[3*i+k] = v[3*last+k]; }
                cont[i] = cont[last]; label[i] = label[last]; wgt[i] = wgt[last];
                n--; x.resize(3*n); v.resize(3*n); cont.resize(n); label.resize(n); wgt.resize(n);
                h.swap(trial); S = S2; removed++; accepted++;
            }
        } else {
            // add next to a surface atom (at most 8 contacts), at the pair minimum distance in a random direction
            std::vector<unsigned int> surf; for (unsigned int i = 0; i < n; i++) if (p.addInside || cont[i] <= 8) surf.push_back(i);
            if (surf.empty()){ exNoCandidate[1]++; continue; }
            const unsigned int a = surf[(size_t)(uni(gen)*surf.size()) % surf.size()];
            // a free spot at the pair minimum from atom a: up to addTries random directions (1: the original single try)
            double y[3]; bool clash = true; const double min2 = 0.81*(double)d0*d0;
            for (unsigned int tr = 0; tr < std::max(1u, p.addTries) && clash; tr++){
                double u[3]; double len;
                do { for (double & q : u) q = gauss(gen); len = std::sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]); } while (len < 1e-9);
                // well potential: anywhere between the hard diameter and the soft radius from atom a, clear of the cores
                const double dist = p.well ? dHard + uni(gen)*std::max(0.0, (double)d0 - dHard) : (double)d0;
                const double lim2 = p.well ? dHard*dHard : min2;
                for (int k = 0; k < 3; k++) y[k] = x[3*a+k] + dist*u[k]/len;
                clash = std::sqrt(y[0]*y[0] + y[1]*y[1] + y[2]*y[2]) > wallR;
                for (unsigned int j = 0; j < n && !clash; j++){
                    const double dx = y[0]-x[3*j], dy = y[1]-x[3*j+1], dz = y[2]-x[3*j+2];
                    clash = dx*dx + dy*dy + dz*dz < lim2;
                }
            }
            if (clash){ exClash++; continue; }
            trial = h;
            for (unsigned int j = 0; j < n; j++){
                const double dx = y[0]-x[3*j], dy = y[1]-x[3*j+1], dz = y[2]-x[3*j+2];
                binShare(std::sqrt(dx*dx + dy*dy + dz*dz), wgt[j], trial);
            }
            const double S2 = scoreOf(trial);
            const double dE = (p.exchangeData ? 0.0 : pairEnergyOf(y, -1)) + lambdaN*(std::log(S2 + floorNow) - std::log(S + floorNow)) - muNow;
            exSumDE[1] += dE;
            if (dE <= 0 || uni(gen) < std::exp(-dE/std::max(T, 1e-12))){
                for (int k = 0; k < 3; k++){ x.push_back(y[k]); v.push_back(std::sqrt(T)*gauss(gen)); }
                cont.push_back(1); label.push_back(label[a]); wgt.push_back(1.0); n++;
                h.swap(trial); S = S2; added++; accepted++;
            }
        }
    }
    fPair.assign(3*(size_t)n, 0.0); fData.assign(3*(size_t)n, 0.0); fCap.assign(3*(size_t)n, 0.0);
    return accepted;
}



bool GasMD::hollowSite(unsigned int i, const std::vector<unsigned int> & cont, double * y){
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> gauss(0.0, 1.0);
    const double min2 = 0.81*(double)d0*d0, nb2 = 2.25*(double)d0*d0;
    int bestNb = -1;
    for (int c = 0; c < 12; c++){
        const unsigned int a = (unsigned int)(uni(gen)*n) % n;
        if (a == i || cont[a] > 9) continue;
        double u[3], len;
        do { for (double & q : u) q = gauss(gen); len = std::sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]); } while (len < 1e-9);
        double z[3]; for (int k = 0; k < 3; k++) z[k] = x[3*a+k] + d0*u[k]/len;
        if (std::sqrt(z[0]*z[0] + z[1]*z[1] + z[2]*z[2]) > wallR) continue;
        bool clash = false; int nbs = 0;
        for (unsigned int j = 0; j < n && !clash; j++){
            if (j == i) continue;
            const double dx = z[0]-x[3*j], dy = z[1]-x[3*j+1], dz = z[2]-x[3*j+2];
            const double r2 = dx*dx + dy*dy + dz*dz;
            clash = r2 < min2; if (r2 < nb2) nbs++;
        }
        if (!clash && nbs > bestNb){ bestNb = nbs; for (int k = 0; k < 3; k++) y[k] = z[k]; }
    }
    return bestNb >= 0;
}

// adaptive-SA relocation: move a loosely bound atom to a free site next to a surface atom, Metropolis at Ts on the total
// potential energy (pair + coordination + data); h is the smoothed histogram of the current atoms (kept up to date)
unsigned int GasMD::searchMoves(double Ts, std::vector<double> & h, unsigned int & tried, std::vector<double> * uphill, bool anyAtom, float share){
    std::vector<int> label; std::vector<unsigned int> cont;
    clusterLabels(label, cont);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::normal_distribution<double> gauss(0.0, 1.0);
    const unsigned int moves = std::max(1u, (unsigned int)std::lround((share >= 0 ? share : p.searchShare)*n));
    const double lambdaN = (double)p.dataWeight*nRef;
    // candidates to move: the quarter of atoms with the fewest contacts
    std::vector<std::pair<double,unsigned int>> order;
    for (unsigned int i = 0; i < n; i++) order.push_back({cont[i] + 0.5*uni(gen), i});
    std::sort(order.begin(), order.end());
    const size_t pool = anyAtom ? (size_t)n : std::max<size_t>(1, n/4);
    double S = scoreOf(h);
    double Epair = pairEnergy(nullptr), Ecoord = coordEnergy(nullptr), E = Epair + Ecoord;
    double dbgPair = 0, dbgCoord = 0, dbgData = 0; long dbgN = 0;
    unsigned int accepted = 0;
    std::vector<double> trial;
    for (unsigned int m = 0; m < moves; m++){
        const unsigned int i = order[(size_t)(uni(gen)*pool) % pool].second;
        // destination: 12 free sites next to random surface atoms; the one with the lowest energy change is proposed
        const double min2 = 0.81*(double)d0*d0;
        double old[3]; for (int k = 0; k < 3; k++) old[k] = x[3*i+k];
        bool found = false;
        double bestDE = 1e300, bestP = 0, bestC = 0, bestS = 0, bestY[3] = {0,0,0}, bestDD = 0;
        std::vector<double> bestTrial;
        for (int c = 0; c < 12; c++){
            const unsigned int a = (unsigned int)(uni(gen)*n) % n;
            if (a == i || cont[a] > 9) continue;
            double u[3], len;
            do { for (double & q : u) q = gauss(gen); len = std::sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]); } while (len < 1e-9);
            double y[3]; for (int k = 0; k < 3; k++) y[k] = x[3*a+k] + d0*u[k]/len;
            if (std::sqrt(y[0]*y[0] + y[1]*y[1] + y[2]*y[2]) > wallR) continue;
            bool clash = false;
            for (unsigned int j = 0; j < n && !clash; j++){
                if (j == i) continue;
                const double dx = y[0]-x[3*j], dy = y[1]-x[3*j+1], dz = y[2]-x[3*j+2];
                clash = dx*dx + dy*dy + dz*dz < min2;
            }
            if (clash) continue;
            trial = h;
            for (unsigned int j = 0; j < n; j++) if (j != i){
                const double ox = old[0]-x[3*j], oy = old[1]-x[3*j+1], oz = old[2]-x[3*j+2];
                const double nx = y[0]-x[3*j], ny = y[1]-x[3*j+1], nz = y[2]-x[3*j+2];
                binShare(std::sqrt(ox*ox + oy*oy + oz*oz), -wgt[i]*wgt[j], trial);
                binShare(std::sqrt(nx*nx + ny*ny + nz*nz),  wgt[i]*wgt[j], trial);
            }
            const double S2 = scoreOf(trial);
            for (int k = 0; k < 3; k++) x[3*i+k] = y[k];
            const double P2 = pairEnergy(nullptr), C2 = coordEnergy(nullptr);
            for (int k = 0; k < 3; k++) x[3*i+k] = old[k];
            const double dData = lambdaN*(std::log(S2 + floorNow) - std::log(S + floorNow));
            const double dE = (P2 + C2 - E) + dData;
            if (!found || dE < bestDE){ found = true; bestDE = dE; bestP = P2; bestC = C2; bestS = S2; bestDD = dData; for (int k = 0; k < 3; k++) bestY[k] = y[k]; bestTrial.swap(trial); }
        }
        if (!found) continue;
        tried++;
        if (uphill && bestDE > 0) uphill->push_back(bestDE);
        dbgPair += bestP - Epair; dbgCoord += bestC - Ecoord; dbgData += bestDD; dbgN++;
        const double dE = bestDE, P2 = bestP, C2 = bestC, S2 = bestS, E2 = bestP + bestC;
        trial.swap(bestTrial);
        for (int k = 0; k < 3; k++) x[3*i+k] = bestY[k];
        const unsigned int a = i; (void)a;
        if (dE <= 0 || uni(gen) < std::exp(-dE/std::max(Ts, 1e-12))){
            h.swap(trial); S = S2; E = E2; Epair = P2; Ecoord = C2; accepted++;
            (void)a;
        } else for (int k = 0; k < 3; k++) x[3*i+k] = old[k];
    }
    relocPair += dbgPair; relocCoord += dbgCoord; relocData += dbgData; relocN += dbgN;
    return accepted;
}

// ------------------------------------------------------------------------------------------------- transition
GasMDTransition GasMD::transition(const GasMDResult & r, unsigned long window){
    GasMDTransition t;
    const size_t m = r.trace.size();
    if (m < 10) return t;
    const double stride = std::max(1.0, r.trace[1][0] - r.trace[0][0]);
    const long w = std::max(1l, (long)std::lround(window/stride));
    std::vector<double> l(m), med(m);
    for (size_t i = 0; i < m; i++) l[i] = std::log10(std::max(r.trace[i][2], 1e-300));
    for (size_t i = 0; i < m; i++){
        const size_t a = (size_t)std::max(0l, (long)i - w), b = std::min(m, i + (size_t)w + 1);
        std::vector<double> q(l.begin() + a, l.begin() + b);
        std::nth_element(q.begin(), q.begin() + q.size()/2, q.end());
        med[i] = q[q.size()/2];
    }
    t.logHigh = med[0];
    t.logLow = *std::min_element(med.begin(), med.end());
    if (t.logHigh - t.logLow < 0.5) return t;                       // no drop (less than half a decade): nothing to hold at
    const double half = 0.5*(t.logHigh + t.logLow);
    for (size_t i = 0; i < m; i++) if (med[i] <= half){ t.found = true; t.T = r.trace[i][1]; t.step = (unsigned long)r.trace[i][0]; break; }
    return t;
}

// resolution ladder: fit the P(r) at ladderStart Shannon channels first (few large beads: cheap, and the overall shape
// forms without fine detail to trap it), then add ladderStep channels per level up to the data's own resolution. Each
// level starts from the last model filled up with new beads (placed one pair spacing from a random bead, clear of the
// others) to ladderGrow x the level's cap, warms to ladderT0 and cools with the cull, which trims it back towards the cap
GasMDResult GasMD::ladder(PofRData *data, GasMDParams params){
    const double dmax = data->getDmax(), vp = data->getVolume(), bwData = data->getBinWidth();
    const double full = dmax/bwData;
    std::vector<double> levels;
    for (double c = params.ladderStart; c < full - 0.5*params.ladderStep; c += params.ladderStep) levels.push_back(c);
    levels.push_back(0.0);                                               // 0: the data's own bin width
    const unsigned long lsteps = params.ladderSteps ? params.ladderSteps
                               : (unsigned long)std::lround(500.0*params.ladderStart*params.ladderStart);
    std::mt19937_64 gen(params.seed ^ 0x9e3779b97f4a7c15ull);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::normal_distribution<double> G(0.0, 1.0);
    GasMDResult last, out; std::vector<GasMDSnapshot> frames; unsigned long offset = 0;
    double lastCap = 0;
    for (size_t L = 0; L < levels.size(); L++){
        GasMDParams q = params;
        q.channels = (float)levels[L]; q.kernel = 2; q.seed = params.seed + 7919*L; q.cull = true;
        if (L == 0) q.melt = 0.0f;                                        // the first level condenses from a gas: no melt hold
        const double bw = levels[L] > 0 ? dmax/levels[L] : bwData;
        if (L > 0){
            // fill up the last model to ladderGrow x this level's cap
            const double dT = 2.0*q.targetRadiusBins*bw/q.atomScale;
            const unsigned int cap = (unsigned int)std::max(4l, std::lround(std::sqrt(2.0)*vp/(dT*dT*dT)));
            // a thinned last level keeps its share of its cap (late cull): fill to the same share of this cap
            const double share = lastCap ? std::min(1.0, (double)last.allPositions.size()/lastCap) : 1.0;
            const unsigned int want = std::max((unsigned int)last.allPositions.size(), (unsigned int)std::lround(q.ladderGrow*share*cap));
            lastCap = cap;
            const double d = q.atomScale*std::cbrt(std::sqrt(2.0)*vp/want), dmin2 = 0.8*0.8*d*d;
            std::vector<std::array<float,3>> P = last.allPositions;
            for (unsigned int tries = 0; P.size() < want && tries < 200u*want; tries++){
                const auto & a = P[(size_t)(U(gen)*P.size()) % P.size()];
                double ux = G(gen), uy = G(gen), uz = G(gen); const double r = std::sqrt(ux*ux + uy*uy + uz*uz);
                const std::array<float,3> b = {(float)(a[0] + d*ux/r), (float)(a[1] + d*uy/r), (float)(a[2] + d*uz/r)};
                bool clear = true;
                for (const auto & c : P){ const double dx = b[0]-c[0], dy = b[1]-c[1], dz = b[2]-c[2]; if (dx*dx + dy*dy + dz*dz < dmin2){ clear = false; break; } }
                if (clear) P.push_back(b);
            }
            q.start = P; q.atoms = (unsigned int)P.size(); q.coolSteps = lsteps; q.T0 = params.ladderT0; q.holdSteps = 0;
        }
        if (params.ladderCullLast > 0 && L + params.ladderCullLast >= levels.size() && L > 0){
            // late cull: fixed atom size, the cull thins by the data from a cold reference
            q.rescale = false; q.radiusBins = params.targetRadiusBins;
            q.cullFrom = params.ladderCullFrom; q.cullFrac = params.finalCullFrac; q.cullTol = params.finalCullTol;
            if (q.verbose) printf("  LADDER level %zu: late cull (size fixed at radius %.3f bin widths, from %.0f%% of the cooling)\n",
                                  L + 1, (double)q.radiusBins, 100.0*q.cullFrom);
        }
        if (q.verbose) printf("  LADDER level %zu of %zu: %s (bin width %.3f A)%s\n", L + 1, levels.size(),
                              levels[L] > 0 ? (std::to_string((int)levels[L]) + " channels").c_str() : "data resolution", bw,
                              L > 0 ? (", from " + std::to_string(last.finalN) + " -> " + std::to_string(q.atoms) + " atoms").c_str() : "");
        GasMD g(data, q);
        last = g.run();
        for (auto & sn : last.snapshots){ sn.step += offset; frames.push_back(sn); }
        unsigned long total = q.start.empty() ? last.params.coolSteps : q.coolSteps;
        offset += total + last.params.holdSteps + last.params.quenchSteps;
        if (q.verbose) printf("  LADDER level %zu done: %u atoms (clusters %u), smoothed score %.4E, Rg %.2f, hull %.2f Vp, %.0f s\n",
                              L + 1, last.finalN, last.clusters, last.smoothScore, last.rg, last.hullOverPorod, last.seconds);
    }
    if (params.finalCull){
        // thin at a fixed atom size: the cull removes atoms the data does not need instead of growing them
        GasMDParams q = params;
        q.channels = 0; q.kernel = 2; q.seed = params.seed + 7919*levels.size(); q.cull = true;
        q.start = last.allPositions; q.atoms = (unsigned int)q.start.size(); q.coolSteps = lsteps; q.T0 = params.ladderT0; q.holdSteps = 0;
        q.rescale = false; q.radiusBins = params.targetRadiusBins; q.cullFrac = params.finalCullFrac; q.cullTol = params.finalCullTol;
        q.friction = std::max(params.friction, 0.5f); q.partnerT = 0.0f; q.melt = 0.0f;   // a controlled, cohesive anneal: no stirring
        q.T0 = std::min(params.ladderT0, 0.3f);
        if (q.verbose) printf("  LADDER final cull: %u atoms, size fixed at radius %.3f bin widths, %.0f%% per cull\n",
                              q.atoms, (double)q.radiusBins, 100.0*q.cullFrac);
        GasMD g(data, q);
        last = g.run();
        for (auto & sn : last.snapshots){ sn.step += offset; frames.push_back(sn); }
        if (q.verbose) printf("  LADDER final cull done: %u atoms (clusters %u), smoothed score %.4E, Rg %.2f, hull %.2f Vp, %.0f s\n",
                              last.finalN, last.clusters, last.smoothScore, last.rg, last.hullOverPorod, last.seconds);
    }
    out = last; out.snapshots = frames;
    return out;
}

GasMDResult GasMD::condense(PofRData *data, GasMDParams params){
    GasMDTransition tr;
    if (params.transHold > 0 && params.transT <= 0 && params.start.empty() && params.coolSteps > 0){
        GasMDParams pp = params; pp.pilot = true; pp.transHold = 0; pp.snapshots = 0; pp.verbose = false;
        GasMD pilot(data, pp);
        const GasMDResult pr = pilot.run();
        tr = transition(pr);
        if (params.verbose){
            if (tr.found) printf("  TRANSITION  pilot cooling: running median log10 S %.2f (gas) -> %.2f (condensed), halfway at T %.4f (step %lu)\n",
                                 tr.logHigh, tr.logLow, tr.T, tr.step);
            else printf("  TRANSITION  pilot cooling: no drop in log10 S (%.2f -> %.2f): no hold\n", tr.logHigh, tr.logLow);
        }
        params.transT = tr.found ? (float)tr.T : 0.0f;
    }
    GasMD gas(data, params);
    GasMDResult res = gas.run();
    if (tr.found){ res.transHigh = tr.logHigh; res.transLow = tr.logLow; }
    return res;
}

// ------------------------------------------------------------------------------------------------- run
GasMDResult GasMD::run(){
    const auto t0 = std::chrono::steady_clock::now();
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    std::normal_distribution<double> gauss(0.0, 1.0);

    if (!p.start.empty()){                                          // continue from given positions: no gas, no cooling
        n = (unsigned int)p.start.size(); nRef = n;
        x.assign(3*(size_t)n, 0.0); v.assign(3*(size_t)n, 0.0); wgt.assign(n, 1.0);
        fPair.assign(3*(size_t)n, 0.0); fData.assign(3*(size_t)n, 0.0); fCap.assign(3*(size_t)n, 0.0);
        const double Tv = p.coolSteps > 0 ? p.T0 : std::max(p.refineT0, p.T1);   // with a cooling: warmed to T0 first
        for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++){ x[3*i+k] = p.start[i][k]; v[3*i+k] = std::sqrt(Tv)*gauss(gen); }
        removeDrift();
    } else
    // a hot gas in the sphere: random positions at least 0.9 s apart, Maxwell-Boltzmann velocities at T0
    {
        const double minD2 = 0.81*(double)s*s;
        for (unsigned int i = 0; i < n; i++){
            for (int tries = 0; ; tries++){
                double a, b, c;
                do { a = uni(gen); b = uni(gen); c = uni(gen); } while (a*a + b*b + c*c > 1.0);
                a *= wallR; b *= wallR; c *= wallR;
                bool ok = true;
                if (tries < 1000) for (unsigned int j = 0; j < i && ok; j++){
                    const double dx = a - x[3*j], dy = b - x[3*j+1], dz = c - x[3*j+2];
                    ok = dx*dx + dy*dy + dz*dz >= minD2;
                }
                if (ok){ x[3*i] = a; x[3*i+1] = b; x[3*i+2] = c; break; }
            }
            for (int k = 0; k < 3; k++) v[3*i+k] = std::sqrt((double)p.T0)*gauss(gen);
        }
        removeDrift();
    }

    const double tu0 = p.well ? dHard/std::pow(2.0, 1.0/6.0) : (double)s;
    double dt = (double)p.dt*tu0, gamma = (double)p.friction/tu0;        // time unit: s (unit mass and well depth); well: the hard core
    // transition hold: the cooling clock stops for holdLen steps once T reaches transT
    unsigned long holdLen = 0, hStart = 0;
    if (p.transHold > 0 && p.transT > 0 && p.coolSteps > 0 && p.start.empty() && p.transT < p.T0 && p.transT > p.T1){
        holdLen = p.transHold;
        hStart = (unsigned long)std::ceil(p.coolSteps*std::log((double)p.transT/p.T0)/std::log((double)p.T1/p.T0));
        hStart = std::min(hStart, p.coolSteps);
    }
    auto clock = [&](unsigned long st) -> unsigned long { return st < hStart ? st : (st < hStart + holdLen ? hStart : st - holdLen); };
    const unsigned long coolEnd = p.coolSteps + holdLen;
    const unsigned long total = coolEnd + (p.pilot ? 0ul : p.holdSteps + p.quenchSteps);
    const unsigned long reportEvery = std::max(1ul, total/std::max(1u, p.reports));
    const unsigned long snapEvery = p.snapshots ? std::max(1ul, total/p.snapshots) : 0;
    double maxStep = 0.2*tu0;                                       // guard: no atom moves more than 0.2 s per step
    // rescale: the pair size follows the number of atoms, so the solid always fills the Porod volume
    double d0Target = d0; const double softStart = d0;
    auto setSize = [&](double d){
        d0 = (float)d; s = d0/(float)std::pow(2.0, 1.0/6.0); rcut = p.well ? (float)(d0 + wTail) : 2.5f*s;
        const double tu = p.well ? dHard/std::pow(2.0, 1.0/6.0) : (double)s;      // time unit: the stiff part of the potential
        dt = (double)p.dt*tu; gamma = (double)p.friction/tu; maxStep = 0.2*tu;
    };
    bool sizeFixed = false;                                          // finalRadiusBins: set once the cull is over
    auto resize = [&](){                                             // new target; the size relaxes to it over rescaleSteps
        if (!p.rescale || sizeFixed) return;
        d0Target = p.atomScale*std::cbrt(std::sqrt(2.0)*vpStore/n);
        if (p.minRadiusBins > 0) d0Target = std::max(d0Target, 2.0*p.minRadiusBins*binWidth);
        if (p.rescaleSteps <= 1) setSize(d0Target);
    };

    // slow forces, applied as an impulse every dataEvery steps (multiple time stepping): the data force (exact
    // gradient, two passes over the pairs), the long-range attraction and the hull restraint
    double hullScale = (p.hullWeight > 0) ? 1.0 : 0.0;
    auto computeData = [&](){
        fData.assign(3*(size_t)n, 0.0);
        std::vector<double> h, tmp;
        histograms(h, nullptr, nullptr, nullptr);
        lastS = scoreOf(h); coefficients(h, lastS, coeff);
        histograms(tmp, nullptr, &fData, &coeff);
        const double cap = (double)p.maxDataForce/s;
        for (unsigned int i = 0; i < n; i++){
            const double m = std::sqrt(fData[3*i]*fData[3*i] + fData[3*i+1]*fData[3*i+1] + fData[3*i+2]*fData[3*i+2]);
            if (m > cap) for (int k = 0; k < 3; k++) fData[3*i+k] *= cap/m;
        }
        if (hullScale > 0){ hullEnergy(&fData, hullScale*p.hullWeight); }
    };
    std::vector<double> & f = fPair;
    auto forces = [&](){
        fPair.assign(3*(size_t)n, 0.0);
        pairEnergy(&fPair); wallEnergy(&fPair); coordEnergy(&fPair);
        if (fCap.size() == fPair.size()) for (size_t k = 0; k < fPair.size(); k++) fPair[k] += fCap[k];
        if (fPart.size() == fPair.size()) for (size_t k = 0; k < fPair.size(); k++) fPair[k] += fPart[k];
    };
    unsigned int every = p.dataEvery;                               // data impulse interval (1 in the refinement: the fit is stiffer)
    double kick = (double)every*dt;
    const double G0 = (double)p.gravity*pData->getRg()/n;          // per-atom pull ~ gravity (well depths) at Rg
    gravityNow = G0;

    GasMDResult res;
    res.params = p; res.startN = n; res.nTarget = nTarget; res.d0 = d0; res.s = s; res.wallRadius = wallR;
    updateBonds(); computeData(); forces();
    for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*kick*fData[k];      // first half impulse

    if (p.verbose){
        printf("  GAS MD  N %u  d0 %.3f A  LJ s %.3f A  cutoff %.2f A  wall %.1f A  bins %u (data %u)\n", n, d0, s, rcut, wallR, maxbin, zeroBin);
        printf("  COOL  T %.3f -> %.3f over %lu steps  dt %.4f  friction %.3f  data weight %.3f (every %u steps, floor %.1E)\n",
               p.T0, p.T1, p.coolSteps, p.dt, p.friction, p.dataWeight, p.dataEvery, p.scoreFloor);
        printf("        hull %.1f x N x excess^2 at %.2f x Vp (released by %.0f%%)  gravity %.2f  capture %.2f\n",
               p.hullWeight, p.hullRatio, 100*p.hullReleaseBy, p.gravity, p.capture);
        if (p.partners > 0) printf("        partners %u (nearest %.0f%%, random %.0f%%, redrawn every %u steps)  force %.2f, off at %.1f contacts\n",
                                   p.partners, 100*p.partnerNear, 100*(1 - p.partnerNear), p.partnerEvery, p.partnerForce, p.partnerMin);
        printf("  REFINE %lu steps, T %.3f -> %.3f  floor %.1E  add/remove %.3f x N every %u steps (band %.2f, mu %.2f)   QUENCH %lu steps\n",
               p.holdSteps, std::max(p.refineT0, p.T1), p.T1, p.refineFloor, p.exchange, p.exchangeEvery, p.band, p.mu, p.quenchSteps);
    }

    std::vector<int> label; std::vector<unsigned int> cont;
    auto record = [&](unsigned long step, double T){
        GasMDSnapshot sn; sn.step = step; sn.temperature = T; sn.binWidth = binWidth;
        double ke = 0; for (double q : v) ke += q*q; sn.kinetic = ke/(3.0*n);
        sn.score = lastS; sn.clusters = clusterLabels(label, cont);
        sn.contactsPerAtom = std::accumulate(cont.begin(), cont.end(), 0.0)/n; sn.rg = radiusOfGyration();
        sn.positions.resize(n); for (unsigned int i = 0; i < n; i++) sn.positions[i] = {(float)x[3*i], (float)x[3*i+1], (float)x[3*i+2]};
        res.snapshots.push_back(std::move(sn));
    };
    const double cap = (double)p.hullRatio*pData->getVolume();
    unsigned int added = 0, removed = 0;
    double Ts = -1.0; unsigned long blockTried = 0, blockAcc = 0;     // adaptive search temperature
    const bool delayCoord = p.coordDelay && p.coordWeight > 0;             // no hull: from the start of the refinement
    long coordFrom = delayCoord ? -1 : 0;                          // step at which the coordination ramp starts (-1: not yet)
    coordNow = delayCoord ? 0.0 : p.coordWeight;

    // jump-and-relax (refinement)
    bool jumpActive = false; unsigned long jumpT0 = 0; double jumpU0 = 0; std::vector<double> jumpX, jumpV;
    double jumpSumDU = 0;
    auto potentialNow = [&](){ return pairEnergy(nullptr) + coordEnergy(nullptr) + dataEnergy(nullptr); };

    // fade-out removal (refinement): one group at a time
    std::vector<unsigned int> fadeGroup; int fadeDir = 0; unsigned long fadeT0 = 0; double fadeU0 = 0;
    auto potential = [&](){ return pairEnergy(nullptr) + dataEnergy(nullptr) + coordEnergy(nullptr); };
    auto startFade = [&](unsigned long step){
        std::vector<int> lb; std::vector<unsigned int> ct; clusterLabels(lb, ct);
        const unsigned int lo = (unsigned int)std::ceil((1.0 - p.band)*nRef);
        unsigned int k = std::max(1u, (unsigned int)std::lround(p.fadeShare*n));
        if (n <= lo) return;
        k = std::min(k, n - lo);
        std::vector<std::pair<double,unsigned int>> order;                  // fewest contacts first, random ties
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        for (unsigned int i = 0; i < n; i++) order.push_back({ct[i] + 0.5*u01(gen), i});
        std::partial_sort(order.begin(), order.begin() + k, order.end());
        fadeGroup.clear(); for (unsigned int m = 0; m < k; m++) fadeGroup.push_back(order[m].second);
        fadeU0 = potential(); fadeDir = -1; fadeT0 = step;
    };
    auto finishFade = [&](unsigned long step, double T){
        if (fadeDir < 0){
            const double dU = potential() - fadeU0 - (double)p.fadeBias*fadeGroup.size();
            std::uniform_real_distribution<double> u01(0.0, 1.0);
            if (dU <= 0 || u01(gen) < std::exp(-dU/std::max(T, 1e-12))){
                std::sort(fadeGroup.rbegin(), fadeGroup.rend());              // remove from the highest index down
                for (unsigned int i : fadeGroup){
                    const unsigned int last = n - 1;
                    for (int k = 0; k < 3; k++){ x[3*i+k] = x[3*last+k]; v[3*i+k] = v[3*last+k]; }
                    wgt[i] = wgt[last];
                    n--; x.resize(3*n); v.resize(3*n); wgt.resize(n);
                }
                res.faded += (unsigned int)fadeGroup.size(); removed += (unsigned int)fadeGroup.size();
                fadeGroup.clear(); fadeDir = 0;
                fPair.assign(3*(size_t)n, 0.0); fData.assign(3*(size_t)n, 0.0); fCap.assign(3*(size_t)n, 0.0);
                updateBonds(); forces(); computeData();
            } else { res.fadeRejected += (unsigned int)fadeGroup.size(); fadeDir = 1; fadeT0 = step; }
        } else { for (unsigned int i : fadeGroup) wgt[i] = 1.0; fadeGroup.clear(); fadeDir = 0; }
    };

    // block cull: every cullEvery steps (within cullFrom..cullUntil of the cooling) remove a random cullFrac of the
    // atoms at once; after the next interval keep it if the fit (log S averaged over the second half of the
    // interval) is no worse than cullTol, else restore the state saved before the cull
    bool cullPending = false, haveBefore = false, cRegrow = false, cBubble = false;
    unsigned int bubbleLeft = 0; std::vector<double> bubC; double sBefore = 0.0, lnSum = 0.0; unsigned long lnCnt = 0;
    std::vector<double> cX, cV, cW; unsigned int cN = 0; double cD0 = d0, cD0T = d0; unsigned int cK = 0;
    std::uniform_real_distribution<double> cullU(0.0, 1.0);
    auto cullCheck = [&](unsigned long step, bool cooling){
        if (p.cullEvery == 0) return;
        // the fit is judged on log S itself (no floor): the floor would hide the change once S is below it (30S)
        if ((step % p.cullEvery) >= p.cullEvery/2){ lnSum += std::log(std::max(lastS, 1e-300)); lnCnt++; }
        if ((step + 1) % p.cullEvery != 0) return;
        const double avg = lnCnt ? lnSum/lnCnt : 0.0; lnSum = 0.0; lnCnt = 0;
        bool changed = false;
        if (cullPending){
            bool split = false;
            if (p.cullConnected){ std::vector<int> lab; std::vector<unsigned int> ct; split = clusterLabels(lab, ct) > 1; }
            const double tol = cBubble ? p.bubbleTol : cRegrow ? p.regrowTol : p.cullTol;
            if (split || avg - sBefore > tol){                    // worse, or the body came apart: restore
                x = cX; v = cV; wgt = cW; n = cN; d0Target = cD0T; setSize(cD0);
                if (cBubble) res.bubbleRejected++; else if (cRegrow) res.regrowRejected++; else { res.cullRejected++; removed -= cK; }
                changed = true;
            } else if (cBubble){ sBefore = avg; res.bubbleAccepted++; }
            else if (cRegrow){ sBefore = avg; res.regrowAccepted++; res.regrown += cK; }   // same N: the reference moves on
            else { if (!p.cullAnchor) sBefore = avg; res.cullAccepted++; res.culled += cK; }   // anchor: keep the reference of the full set
            cullPending = false;
        }
        const double u = (double)clock(step)/std::max(1ul, p.coolSteps);
        if (!haveBefore && u >= p.cullFrom){ sBefore = avg; haveBefore = true; }   // reference: the condensed full set
        unsigned int k = std::max(1u, (unsigned int)std::lround(p.cullFrac*n));
        const unsigned int floorN = std::max({4u, p.cullMin, nTarget});      // nTarget: the pair size may not pass the target radius
        if (n > floorN) k = std::min(k, n - floorN);
        const bool nothingToCull = !(n >= k + floorN && n > floorN);
        cBubble = p.bubble && nothingToCull;                       // nothing left to cull: a degassing bubble instead
        cRegrow = !cBubble && p.regrow && nothingToCull;           // or: cull and regrow
        if (cRegrow) k = std::max(1u, (unsigned int)std::lround(p.cullFrac*n));
        if (cBubble && cooling && haveBefore && u >= p.cullFrom && u < p.cullUntil){
            cX = x; cV = v; cW = wgt; cN = n; cD0 = d0; cD0T = d0Target; cK = 0;
            const unsigned int nb = p.bubblePer ? std::max(1u, (n + p.bubblePer - 1)/p.bubblePer) : 1u;
            bubC.clear();
            for (unsigned int b = 0; b < nb; b++){
                const unsigned int a = (unsigned int)(cullU(gen)*n) % n;
                for (int q = 0; q < 3; q++) bubC.push_back(x[3*a+q]);
            }
            res.bubbles += nb; bubbleLeft = p.bubbleSteps; cullPending = true;
            return;
        }
        if (!cBubble && cooling && haveBefore && u >= p.cullFrom && u < p.cullUntil && (cRegrow ? n >= k + 4 : n >= k + floorN)){
            cX = x; cV = v; cW = wgt; cN = n; cD0 = d0; cD0T = d0Target; cK = k;
            std::vector<unsigned int> idx(n); for (unsigned int i = 0; i < n; i++) idx[i] = i;
            for (unsigned int m = 0; m < k; m++){ const unsigned int j = m + (unsigned int)(cullU(gen)*(n - m)) % (n - m); std::swap(idx[m], idx[j]); }
            std::vector<unsigned int> gone(idx.begin(), idx.begin() + k); std::sort(gone.rbegin(), gone.rend());
            for (unsigned int i : gone){
                const unsigned int last = n - 1;
                for (int q = 0; q < 3; q++){ x[3*i+q] = x[3*last+q]; v[3*i+q] = v[3*last+q]; }
                wgt[i] = wgt[last]; n--; x.resize(3*n); v.resize(3*n); wgt.resize(n);
            }
            if (cRegrow){
                // put k atoms back, each one pair spacing from a random atom, clear of all others (0.8 pair spacing)
                const double dd = d0, dmin2 = 0.64*dd*dd; unsigned int put = 0;
                std::normal_distribution<double> gN(0.0, 1.0);
                for (unsigned int tries = 0; put < k && tries < 400u*k; tries++){
                    const unsigned int a = (unsigned int)(cullU(gen)*n) % n;
                    double ux = gN(gen), uy = gN(gen), uz = gN(gen); const double r = std::sqrt(ux*ux + uy*uy + uz*uz);
                    const double bx = x[3*a] + dd*ux/r, by = x[3*a+1] + dd*uy/r, bz = x[3*a+2] + dd*uz/r;
                    bool clear = true;
                    for (unsigned int j = 0; j < n && clear; j++){
                        const double dx = bx - x[3*j], dy = by - x[3*j+1], dz = bz - x[3*j+2];
                        if (dx*dx + dy*dy + dz*dz < dmin2) clear = false;
                    }
                    if (!clear) continue;
                    x.push_back(bx); x.push_back(by); x.push_back(bz); v.push_back(0); v.push_back(0); v.push_back(0); wgt.push_back(1.0);
                    n++; put++;
                }
            } else { removed += k; resize(); }
            cullPending = true; changed = true;
        }
        if (changed){
            fPair.assign(3*(size_t)n, 0.0); fData.assign(3*(size_t)n, 0.0); fCap.assign(3*(size_t)n, 0.0);
            partnerIdx.clear(); fPart.clear();
            updateBonds(); forces(); computeData();
        }
    };

    for (unsigned long step = 0; step < total; step++){
        if (p.softEndBins > 0 && p.well){
            // the soft radius shrinks geometrically over the cooling from its start to 2 x softEndBins x bin width
            const double dEnd = std::max(dHard, 2.0*p.softEndBins*binWidth);
            const double u = step < coolEnd ? (double)clock(step)/std::max(1ul, p.coolSteps) : 1.0;
            const double want = std::max(dHard, softStart*std::pow(dEnd/softStart, u));
            if (std::abs(want - d0) > 1e-5*want) setSize(want);
        }
        else {
            if (!sizeFixed && p.finalRadiusBins > 0 && p.cullEvery && !cullPending && step < coolEnd
                && (double)clock(step)/std::max(1ul, p.coolSteps) >= p.cullUntil){
                // the cull is over: the pair size goes to the final radius and is fixed (no more rescaling)
                sizeFixed = true; d0Target = 2.0*p.finalRadiusBins*binWidth; res.fixStep = step;
                if (p.rescaleSteps <= 1) setSize(d0Target);
                if (p.verbose) printf("  FINAL RADIUS  step %lu: %u atoms, pair size %.3f -> %.3f A (radius %.3f bin widths), fixed from here\n",
                                      step, n, (double)d0, d0Target, (double)p.finalRadiusBins);
            }
            if ((p.rescale || sizeFixed) && p.rescaleSteps > 1 && std::abs(d0 - d0Target) > 1e-4*d0Target)
                setSize(d0 + (d0Target - d0)/p.rescaleSteps);
        }
        // chemical potential: fades linearly from muStart to mu over the cooling (muStart = mu: constant)
        muNow = (p.muStart > -1e8f && step < coolEnd) ? p.mu + (p.muStart - p.mu)*std::max(0.0, 1.0 - (double)clock(step)/p.coolSteps) : p.mu;
        const bool cooling = step < coolEnd, refining = !cooling && step < coolEnd + p.holdSteps, quench = !cooling && !refining;
        double T = 0.0;
        if (cooling){
            if (p.sawCycles > 1){
                const unsigned long Lc = std::max(1ul, p.coolSteps/p.sawCycles), st = clock(step);
                const unsigned long c = std::min<unsigned long>(st/Lc, p.sawCycles - 1);
                const double u = std::min(1.0, (double)(st - c*Lc)/(c == p.sawCycles - 1 ? (double)(p.coolSteps - c*Lc) : (double)Lc));
                const double Tp = p.T0*std::pow((double)p.sawDecay, (double)c);
                T = Tp*std::pow((double)p.T1/Tp, u);
                if (p.verbose && st == c*Lc && c > 0 && (step == 0 || clock(step - 1) != st))
                    printf("  SAWTOOTH  cycle %lu of %u: reheat to T %.3f (step %lu)\n", c + 1, p.sawCycles, Tp, step);
            }
            else {
                const double u = (double)clock(step)/p.coolSteps, m = std::min(0.95, std::max(0.0, (double)p.melt));
                T = u < m ? p.T0 : p.T0*std::pow((double)p.T1/p.T0, (u - m)/(1.0 - m));   // melt: hold at T0 first
            }
        }
        if (holdLen && step == hStart && p.verbose)
            printf("  TRANSITION HOLD  %lu steps at T %.4f (from step %lu of the cooling)\n", holdLen, T, hStart);
        else if (refining){
            const double Ta = std::max(p.refineT0, p.T1), u = (double)(step - coolEnd)/std::max(1ul, p.holdSteps);
            T = Ta*std::pow((double)p.T1/Ta, u);
        }
        const double gam = quench ? (double)p.quenchFriction/s : gamma;
        const double c1 = std::exp(-gam*dt), noise = std::sqrt(1.0 - c1*c1)*std::sqrt(T);
        if (delayCoord){
            if (coordFrom < 0 && step == coolEnd) coordFrom = (long)step;   // never released: start with the refinement
            coordNow = coordFrom < 0 ? 0.0 : p.coordWeight*std::min(1.0, (double)((long)step - coordFrom)/std::max(1ul, p.coordRamp));
        }
        else coordNow = p.coordWeight;
        if (p.coordRelax > 0 && !cooling){                             // fade out over the end of the refinement; off in the quench
            const double u = refining ? (double)(step - coolEnd)/std::max(1ul, p.holdSteps) : 1.0, r0 = 1.0 - p.coordRelax;
            coordNow *= u <= r0 ? 1.0 : std::max(0.0, 1.0 - (u - r0)/p.coordRelax);
        }
        if (step == coolEnd){ floorNow = p.refineFloor; hullScale = std::min(hullScale, (double)p.hullRelease);
            for (size_t k = 0; k < 3*(size_t)n; k++) v[k] -= 0.5*kick*fData[k];      // close the coarse impulse sequence
            every = 1; kick = dt; computeData(); for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*kick*fData[k]; }

        if (refining && p.jumpRelax > 0){
            if (jumpActive && step - jumpT0 >= p.jumpRelax){
                const double dU = potentialNow() - jumpU0;
                std::uniform_real_distribution<double> u01(0.0, 1.0);
                res.jumpTried++; jumpSumDU += dU;
                if (dU <= 0 || u01(gen) < std::exp(-dU/std::max(T, 1e-12))) res.jumpAccepted++;
                else { x = jumpX; v = jumpV; }
                jumpActive = false;
                updateBonds(); forces(); computeData();
            }
            if (!jumpActive && step + p.jumpRelax < coolEnd + p.holdSteps){
                std::vector<int> lb; std::vector<unsigned int> ct; clusterLabels(lb, ct);
                jumpU0 = potentialNow(); jumpX = x; jumpV = v;
                std::uniform_real_distribution<double> u01(0.0, 1.0);
                std::normal_distribution<double> g01(0.0, 1.0);
                std::vector<std::pair<double,unsigned int>> order;
                for (unsigned int i = 0; i < n; i++) order.push_back({(p.relocateLoose ? ct[i] : 0.0) + u01(gen), i});
                std::sort(order.begin(), order.end());
                const size_t pool = p.relocateLoose ? std::max<size_t>(1, n/4) : (size_t)n;
                unsigned int moved = 0;
                for (unsigned int m = 0; m < p.jumpAtoms; m++){
                    const unsigned int i = order[(size_t)(u01(gen)*pool) % pool].second;
                    double y[3];
                    if (!hollowSite(i, ct, y)) continue;
                    for (int k = 0; k < 3; k++){ x[3*i+k] = y[k]; v[3*i+k] = std::sqrt(T)*g01(gen); }
                    moved++;
                }
                if (moved){ jumpActive = true; jumpT0 = step; updateBonds(); forces(); computeData(); }
            }
        }
        if (refining && p.fadeShare > 0 && !jumpActive){
            if (fadeDir == 0 && step + p.fadeSteps < coolEnd + p.holdSteps) startFade(step);
            if (fadeDir != 0){
                const double u = std::min(1.0, (double)(step - fadeT0)/p.fadeSteps);
                for (unsigned int i : fadeGroup) wgt[i] = fadeDir < 0 ? 1.0 - u : u;
                if (step - fadeT0 >= p.fadeSteps) finishFade(step, T);
            }
        }
        if (!refining && jumpActive){ x = jumpX; v = jumpV; jumpActive = false; updateBonds(); forces(); computeData(); }
        if (!refining && fadeDir != 0){ for (unsigned int i : fadeGroup) wgt[i] = 1.0; fadeGroup.clear(); fadeDir = 0; }
        for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*dt*f[k];                       // B
        for (unsigned int i = 0; i < n; i++){                       // guard against blow-ups from close contacts
            const double sp = std::sqrt(v[3*i]*v[3*i] + v[3*i+1]*v[3*i+1] + v[3*i+2]*v[3*i+2]);
            if (sp*dt > maxStep) for (int k = 0; k < 3; k++) v[3*i+k] *= maxStep/(sp*dt);
        }
        for (size_t k = 0; k < 3*(size_t)n; k++){
            x[k] += 0.5*dt*v[k];                                    // A
            v[k] = c1*v[k] + noise*gauss(gen);                      // O
            x[k] += 0.5*dt*v[k];                                    // A
        }
        forces();
        for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*dt*f[k];   // B

        if ((step + 1) % p.captureEvery == 0){
            updateBonds();
            const unsigned int biggest = updateCapture(p.capture > 0 ? (double)p.capture/s : 0.0);
            if (p.partners > 0){
                const double pw = p.partnerT > 0 ? 1.0/(1.0 + (T/p.partnerT)*(T/p.partnerT)) : 1.0;   // weak while hot
                if (cooling) updatePartners((step + 1) % p.partnerEvery < p.captureEvery, (double)p.partnerForce*pw/s);
                else if (refining && p.partnerRefine > 0) updatePartners((step + 1) % p.partnerEvery < p.captureEvery, (double)p.partnerForce*p.partnerRefine/s);
                else if (!fPart.empty()){ fPart.clear(); partnerIdx.clear(); }
            }
            std::vector<int> lb; std::vector<unsigned int> ct;
            if (cooling && hullScale > (double)p.hullRelease){
                const double f01 = (double)clock(step + 1)/p.coolSteps;
                const double V = hullVolume(nullptr);
                if ((biggest == n && V <= 1.05*cap) || f01 >= p.hullReleaseBy){
                    hullScale = p.hullRelease; res.releasedAt = f01; if (coordFrom < 0) coordFrom = (long)step + 1;
                    if (p.verbose) printf("  HULL RELEASED at %.0f%% of the cooling  (one body %s, hull %.2f Vp)\n",
                                          100*f01, biggest == n ? "yes" : "no", V/pData->getVolume());
                }
            }
        }
        if ((step + 1) % every == 0){                               // slow impulse at the block boundary
            gravityNow = cooling ? G0*(1.0 - (double)clock(step + 1)/p.coolSteps) : 0.0;
            computeData();
            for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += kick*fData[k];
        }
        if (refining && !jumpActive && p.searchShare > 0 && (step + 1) % p.searchEvery == 0){
            const double u = (double)(step + 1 - coolEnd)/std::max(1ul, p.holdSteps);
            std::vector<double> h; histograms(h, nullptr, nullptr, nullptr);
            unsigned int tried = 0; std::vector<double> up;
            if (Ts < 0){                                              // calibrate: median uphill change accepted with the target rate
                std::vector<double> x0 = x, v0 = v; std::vector<double> h0 = h; unsigned int t0 = 0;
                const double save = p.searchShare;
                searchMoves(0.0, h0, t0, &up);                        // downhill only, measures the uphill changes
                x = x0; v = v0; (void)save;
                if (!up.empty()){ std::nth_element(up.begin(), up.begin() + up.size()/2, up.end()); Ts = up[up.size()/2]/std::log(1.0/p.searchAccept); }
                else Ts = std::max(T, 1e-3);
                up.clear();
            }
            const double TsUse = (u <= p.searchHold) ? Ts : Ts*std::pow(1e-3, (u - p.searchHold)/std::max(1e-9, 1.0 - (double)p.searchHold));
            const unsigned int acc = searchMoves(TsUse, h, tried);
            res.searchTried += tried; res.searchAccepted += acc;
            if (u <= p.searchHold && tried > 0){                      // adapt towards the target acceptance
                blockTried += tried; blockAcc += acc;
                if (blockTried >= 10){
                    const double rate = (double)blockAcc/blockTried;
                    Ts *= std::exp(2.0*(p.searchAccept - rate));
                    blockTried = 0; blockAcc = 0;
                }
                res.searchTemperature = Ts;
            }
            if (acc > 0){ updateBonds(); forces(); computeData(); }
        }
        if (refining && !jumpActive && p.relocateShare > 0 && (step + 1) % p.searchEvery == 0){
            std::vector<double> h; histograms(h, nullptr, nullptr, nullptr);
            unsigned int tried = 0;
            const unsigned int acc = searchMoves(T, h, tried, nullptr, !p.relocateLoose, p.relocateShare);
            res.relocTried += tried; res.relocAccepted += acc;
            if (acc > 0){ updateBonds(); forces(); computeData(); }
        }
        const bool exchangeNow = refining || (cooling && p.exchangeCool > 0 && p.start.empty() && clock(step) >= p.exchangeCool*p.coolSteps);
        if (exchangeNow && !jumpActive && p.exchange > 0 && (step + 1) % p.exchangeEvery == 0){
            std::vector<double> h; histograms(h, nullptr, nullptr, nullptr);
            const unsigned int nBefore = n;
            exchangeMoves(T, h, added, removed);
            if (n != nBefore && p.softEndBins <= 0) resize();
            updateBonds(); forces(); computeData();
        }
        cullCheck(step, cooling);
        if (bubbleLeft > 0){
            // degassing bubble: push the atoms near the centre radially outward (a kick per step, unit mass)
            const double R = p.bubbleRadius*d0, R2 = R*R, kick = (double)p.bubbleForce/s*dt;
            for (size_t b = 0; b + 2 < bubC.size(); b += 3)
                for (unsigned int i = 0; i < n; i++){
                    const double dx = x[3*i] - bubC[b], dy = x[3*i+1] - bubC[b+1], dz = x[3*i+2] - bubC[b+2], r2 = dx*dx + dy*dy + dz*dz;
                    if (r2 >= R2 || r2 < 1e-12) continue;
                    const double r = std::sqrt(r2), f = kick*(1.0 - r/R)/r;
                    v[3*i] += f*dx; v[3*i+1] += f*dy; v[3*i+2] += f*dz;
                }
            bubbleLeft--;
        }
        if ((step + 1) % 100 == 0) removeDrift();

        if (snapEvery && step % snapEvery == 0) record(step, T);
        if (cooling && step % 20 == 0) res.trace.push_back({(double)step, T, lastS});
        if (p.verbose && (step + 1) % reportEvery == 0){
            double ke = 0; for (double q : v) ke += q*q;
            const unsigned int cl = clusterLabels(label, cont);
            const double cpa = std::accumulate(cont.begin(), cont.end(), 0.0)/n;
            printf("  %-6s %3lu%%  T %.4f (kinetic %.4f)  N %5u  clusters %4u  contacts/atom %5.2f  Rg %7.2f  hull %.2f Vp  S %.4E\n",
                   cooling ? "COOL" : (refining ? "REFINE" : "QUENCH"), (step + 1)*100/total, T, ke/(3.0*n), n, cl, cpa,
                   radiusOfGyration(), hullVolume(nullptr)/pData->getVolume(), lastS);
            fflush(stdout);
        }
    }
    if (snapEvery) record(total, 0.0);
    res.added = added; res.removed = removed;
    if (p.cullEvery && p.verbose) printf("  CULL  accepted %u, rejected %u, atoms culled %u\n", res.cullAccepted, res.cullRejected, res.culled);
    if (p.bubble && p.verbose) printf("  BUBBLES  events accepted %u, rejected %u (%u bubbles)\n", res.bubbleAccepted, res.bubbleRejected, res.bubbles);
    if (p.regrow && p.verbose) printf("  REGROW  accepted %u, rejected %u, atoms moved %u\n", res.regrowAccepted, res.regrowRejected, res.regrown);
    res.d0 = d0; res.s = s;
    if (holdLen){ res.transT = p.transT; res.transStep = hStart; }
    res.jumpMeanDU = res.jumpTried ? jumpSumDU/res.jumpTried : 0.0;
    if (p.verbose && p.jumpRelax > 0)
        printf("  JUMP-AND-RELAX  kept %lu of %lu (%u atoms, %u relaxation steps)  mean relaxed energy change %+.2f\n", res.jumpAccepted, res.jumpTried, p.jumpAtoms, p.jumpRelax, res.jumpMeanDU);
    if (p.verbose && p.exchange > 0)
        printf("  ADD/REMOVE  remove: tried %lu, no loose atom %lu, would split %lu, at band %lu, <dE> %.2f   add: tried %lu, no surface atom %lu, clash %lu, at band %lu, <dE> %.2f\n",
               exTried[0], exNoCandidate[0], exSplit, exBand[0], exSumDE[0]/std::max(1ul, exTried[0]-exNoCandidate[0]-exSplit-exBand[0]),
               exTried[1], exNoCandidate[1], exClash, exBand[1], exSumDE[1]/std::max(1ul, exTried[1]-exNoCandidate[1]-exClash-exBand[1]));
    res.hullOverPorod = hullVolume(nullptr)/pData->getVolume();

    // the model: largest cluster, centred
    const unsigned int cl = clusterLabels(label, cont);
    std::vector<unsigned int> size(cl, 0); for (int l : label) size[l]++;
    const int big = (int)(std::max_element(size.begin(), size.end()) - size.begin());
    std::vector<unsigned int> keep; for (unsigned int i = 0; i < n; i++) if (label[i] == big) keep.push_back(i);
    double c[3] = {0,0,0}; for (unsigned int i : keep) for (int k = 0; k < 3; k++) c[k] += x[3*i+k];
    for (double & q : c) q /= keep.size();
    res.allPositions.reserve(n);
    for (unsigned int i = 0; i < n; i++) res.allPositions.push_back({(float)(x[3*i]-c[0]), (float)(x[3*i+1]-c[1]), (float)(x[3*i+2]-c[2])});
    res.positions.reserve(keep.size());
    for (unsigned int i : keep) res.positions.push_back({(float)(x[3*i]-c[0]), (float)(x[3*i+1]-c[1]), (float)(x[3*i+2]-c[2])});
    res.clusters = cl; res.finalN = (unsigned int)keep.size();
    res.rg = radiusOfGyration(&keep);
    unsigned int maxC = 0; for (unsigned int i : keep) maxC = std::max(maxC, cont[i]);
    res.contactHistogram.assign(maxC + 1, 0);
    double cs = 0; for (unsigned int i : keep){ res.contactHistogram[cont[i]]++; cs += cont[i]; }
    res.contactsPerAtom = cs/keep.size();
    res.smoothScore = smoothScore();
    {   // ikeTama's score of the model atoms
        std::vector<unsigned int> h(maxbin, 0);
        for (size_t a = 0; a < keep.size(); a++) for (size_t b = a + 1; b < keep.size(); b++){
            const unsigned int i = keep[a], j = keep[b];
            const double dx = x[3*i]-x[3*j], dy = x[3*i+1]-x[3*j+1], dz = x[3*i+2]-x[3*j+2];
            h[hardBin(std::sqrt(dx*dx + dy*dy + dz*dz), invBin, maxbin)]++;
        }
        res.score = p.channels > 0 ? res.smoothScore : pData->getScore(h);   // coarser level: the smoothed score
    }
    res.dataFile = pData->getFilename(); res.dataRg = pData->getRg(); res.dmax = pData->getDmax();
    res.porodVolume = pData->getVolume(); res.binWidth = binWidth; res.bins = maxbin;
    res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (p.verbose)
        printf("  FADE-OUT  removed %u, rejected (faded back in) %u   VALENCE %u   SEARCH  accepted %lu of %lu (Ts %.3g)   RELOCATE accepted %lu of %lu\n",
               res.faded, res.fadeRejected, p.valence, res.searchAccepted, res.searchTried, res.searchTemperature, res.relocAccepted, res.relocTried);
    if (p.verbose && relocN)
        printf("  MOVES  mean energy change of the proposed relocations: pair %+.2f  coordination %+.2f  data %+.2f (well depths)\n", relocPair/relocN, relocCoord/relocN, relocData/relocN);
    if (p.verbose)
        printf("  GAS MD MODEL  atoms %u of %u (clusters %u; started %u, +%u -%u)  score %.4E  Rg %.2f (data %.2f)  contacts/atom %.2f  hull %.2f Vp  %.0f s\n",
               res.finalN, n, cl, res.startN, res.added, res.removed, res.score, res.rg, res.dataRg, res.contactsPerAtom, res.hullOverPorod, res.seconds);
    return res;
}

void GasMD::writePDB(const GasMDResult & r, const std::string & filename, const std::string & remark){
    std::ofstream out(filename);
    char line[160];
    auto rem = [&](const char * key, const std::string & value){
        snprintf(line, sizeof line, "REMARK 265 %33s : %s\n", key, value.c_str()); out << line; };
    auto num = [](double v, const char * fmt){ char b[64]; snprintf(b, sizeof b, fmt, v); return std::string(b); };
    const GasMDParams & q = r.params;
    out << "REMARK 265\nREMARK 265  GAS MD MODEL (atoms with velocities condensing against P(r), Langevin dynamics)\n";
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
    rem("ATOMS", std::to_string(r.startN) + (q.atoms > 0 ? std::string(" (set directly)") : num(q.fraction, " (%.3f x Porod count)")));
    rem("PAIR MINIMUM d0", num(r.d0, "%.4f (Angstroms)") + (q.radiusBins > 0 ? num(q.radiusBins, ", radius %.4f x bin width") : q.latticeSize ? std::string(", 2 x the lattice bead radius (bin width x sqrt(3)/6)") : num(q.atomScale, ", %.3f x the close-packing spacing for the Porod volume")));
    rem("LENNARD-JONES s", num(r.s, "%.4f (Angstroms), cut at 2.5 s"));
    rem("WALL RADIUS", num(r.wallRadius, "%.2f (Angstroms)"));
    rem("TEMPERATURE", num(q.T0, "%.4f") + num(q.T1, " -> %.4f (well depth = 1)"));
    rem("COOLING STEPS", std::to_string(q.coolSteps));
    rem("TRANSITION HOLD", r.transT > 0 ? std::to_string(q.transHold) + num(r.transT, " steps at T %.4f") + " (from step " + std::to_string(r.transStep) + " of the cooling" +
        (r.transHigh != r.transLow ? num(r.transHigh, "; pilot log10 S %.2f") + num(r.transLow, " -> %.2f, halfway") : std::string("")) + ")" : std::string("off"));
    rem("CONTACT COUNT", num(q.coordInner, "full within %.2f d0") + num(q.coordOuter, ", 0 beyond %.2f d0") + (q.coordRelax > 0 ? num(q.coordRelax, "; penalty faded out over the last %.2f of the refinement, off in the quench") : std::string("")));
    rem("ADD/REMOVE MODE", std::string(q.exchangeCool > 0 ? "cooling from " + num(q.exchangeCool, "%.2f") + " and refinement" : "refinement only") +
        (q.exchangeData ? "; judged by data + mu only" : "; judged by data + pair energy + mu") + (q.exchangeAny ? "; any atom removable" : "; removal of atoms with at most 4 contacts") + (q.exchangeConnected ? "; no removal that splits the body" : "") + "; add tries " + std::to_string(q.addTries));
    rem("HISTOGRAM KERNEL", q.kernel == 2 ? "quadratic B-spline over 3 bins (data blurred to match)" : "linear between the 2 nearest bin centres");
    if (q.rescale) rem("GROWTH", "spacing relaxes over " + std::to_string(q.rescaleSteps) + " steps; adds next to " + (q.addInside ? std::string("any atom") : std::string("surface atoms")) + (q.muStart > -1e8f ? num(q.muStart, "; mu fades from %.2f") + num(q.mu, " to %.2f over the cooling") : std::string("")));
    if (q.cullEvery) rem("BLOCK CULL", num(100*q.cullFrac, "%.1f%% of the atoms every ") + std::to_string(q.cullEvery) + num(q.cullFrom, " steps from %.2f") + num(q.cullUntil, " to %.2f of the cooling") + num(q.cullTol, ", kept if log S rises by at most %.2f") + (q.cullAnchor ? " over the first (full) fit" : " over the last kept fit") + (q.cullConnected ? " and the body stays in one piece" : "") + "; accepted " + std::to_string(r.cullAccepted) + ", rejected " + std::to_string(r.cullRejected)
                             + (q.regrow ? "; regrow accepted " + std::to_string(r.regrowAccepted) + ", rejected " + std::to_string(r.regrowRejected) : std::string())
                             + (r.nTarget ? "; cap " + std::to_string(r.nTarget) + num(q.targetRadiusBins, " atoms (pair size 2 x %.3f bin widths)") : std::string()));
    if (q.finalRadiusBins > 0) rem("FINAL RADIUS", num(q.finalRadiusBins, "%.3f bin widths after the cull (pair size ") + num(2.0*q.finalRadiusBins*r.binWidth, "%.3f A), fixed for the equilibration and refinement"));
    if (q.softEndBins > 0) rem("SOFT RADIUS SCHEDULE", num(2.0*q.softEndBins, "shrinks geometrically over the cooling to %.3f x bin width") + num(r.d0, " (final %.3f A)"));
    if (q.well) rem("PAIR POTENTIAL", "well: hard core at 2 x hard radius, flat well (depth 1) out to the soft radius d0, half-cosine to 0 over half the hard diameter");
    if (q.minRadiusBins > 0) rem("SPACING FLOOR", num(q.minRadiusBins, "d0 at least 2 x %.4f x bin width"));
    rem("SAWTOOTH COOLING", q.sawCycles > 1 ? std::to_string(q.sawCycles) + num(q.sawDecay, " cycles, peak T0 x %.3f^c, each cooled to T1") : std::string("off"));
    if (q.rescale) rem("RESCALED PAIR SIZE", "d0 follows the number of atoms (the solid fills the Porod volume); final d0 " + num(r.d0, "%.3f A") + num(q.fraction, "; data weight and band refer to %.3f x Porod count"));
    rem("PARTNER ATTRACTION", q.partners > 0 ? std::to_string(q.partners) + num(100*q.partnerNear, " partners (%.0f%% nearest, rest random)") + ", redrawn every " + std::to_string(q.partnerEvery) +
        num(q.partnerForce, " steps, %.2f well depths / s") + num(q.partnerMin, " x max(0, 1 - c/%.1f)") + (q.partnerRefine > 0 ? num(q.partnerRefine, ", refinement %.2f x") : std::string(", cooling only")) : std::string("off"));
    rem("HULL RESTRAINT", num(q.hullWeight, "%.2f well depths x N x excess^2") + num(q.hullRatio, " at %.2f x Vp"));
    rem("HULL RELEASED AT", r.releasedAt < 0 ? std::string("never") : num(100*r.releasedAt, "%.0f%% of the cooling"));
    rem("REFINEMENT STEPS", std::to_string(q.holdSteps) + num(std::max(q.refineT0, q.T1), ", T %.4f") + num(q.T1, " -> %.4f") + num(q.refineFloor, " (score floor %.1E)"));
    rem("ADD / REMOVE", num(q.exchange, "%.3f x N per event") + " every " + std::to_string(q.exchangeEvery) + num(q.band, " steps, band %.2f") + num(q.mu, ", mu %.2f"));
    rem("ATOMS ADDED / REMOVED", std::to_string(r.added) + " / " + std::to_string(r.removed));
    rem("COORDINATION POTENTIAL", q.coordWeight > 0 ? num(q.coordWeight, "%.3f x (") + num(q.coordMin, "%.1f - c)^2 below") + (q.coordMax > 0 ? num(q.coordMax, ", (c - %.1f)^2 above") : std::string("")) +
        (q.coordDelay ? ", from the hull release over " + std::to_string(q.coordRamp) + " steps" : std::string(", from the start")) : std::string("off"));
    rem("VALENCE", q.valence ? std::to_string(q.valence) + " nearest atoms attract" : std::string("off (plain Lennard-Jones)"));
    rem("FADE-OUT REMOVAL", num(q.fadeShare, "%.3f x N per group") + " over " + std::to_string(q.fadeSteps) + num(q.fadeBias, " steps, bias %.2f") +
        ": removed " + std::to_string(r.faded) + ", faded back " + std::to_string(r.fadeRejected));
    rem("SEARCH (ADAPTIVE SA)", q.searchShare > 0 ? num(q.searchShare, "%.3f x N relocations every ") + std::to_string(q.searchEvery) + num(q.searchAccept, " steps, acceptance %.2f") +
        num(q.searchHold, " for %.2f of the refinement") + ": accepted " + std::to_string(r.searchAccepted) + " of " + std::to_string(r.searchTried) : std::string("off"));
    rem("RELOCATION", q.relocateShare > 0 ? num(q.relocateShare, "%.3f x N random atoms every ") + std::to_string(q.searchEvery) + " steps at the MD temperature: accepted " +
        std::to_string(r.relocAccepted) + " of " + std::to_string(r.relocTried) : std::string("off"));
    rem("JUMP-AND-RELAX", q.jumpRelax > 0 ? std::to_string(q.jumpAtoms) + " atom(s), " + std::to_string(q.jumpRelax) + " relaxation steps: kept " + std::to_string(r.jumpAccepted) + " of " + std::to_string(r.jumpTried) + num(r.jumpMeanDU, ", mean change %+.2f") : std::string("off"));
    rem("QUENCH STEPS", std::to_string(q.quenchSteps) + num(q.quenchFriction, " (friction %.2f, T = 0)"));
    rem("TIME STEP", num(q.dt, "%.4f (time unit s sqrt(m/well depth))"));
    rem("FRICTION", num(q.friction, "%.4f per time unit"));
    rem("CAPTURE", num(q.capture, "%.3f well depths / s towards the body, once it holds most atoms"));
    rem("GRAVITY", num(q.gravity, "%.4f well depths at Rg, fading to 0 over the cooling"));
    rem("DATA WEIGHT", num(q.dataWeight, "%.4f (data energy = weight x N x ln(S + floor))") + num(q.scoreFloor, ", floor %.2E") + num(q.dataEvery, ", every %.0f steps"));
    rem("CONTACT DISTANCE", num(q.contactRange, "%.3f x d0"));
    out << "REMARK 265\nREMARK 265  SCORES\n";
    rem("P(r) SCORE (ikeTama D_KL)", num(r.score, "%.6E"));
    rem("ATOMS IN MODEL", std::to_string(r.finalN));
    rem("CLUSTERS AT THE END", std::to_string(r.clusters));
    rem("MODEL Rg", num(r.rg, "%.3f (Angstroms)"));
    rem("HULL / POROD VOLUME", num(r.hullOverPorod, "%.3f"));
    rem("CONTACTS PER ATOM", num(r.contactsPerAtom, "%.3f"));
    { std::string h; for (size_t c = 0; c < r.contactHistogram.size(); c++) h += (c ? " " : "") + std::to_string(r.contactHistogram[c]);
      rem("ATOMS WITH 0,1,2.. CONTACTS", h); }
    rem("RUN TIME", num(r.seconds, "%.1f (seconds)"));
    out << "REMARK 265\n";
    for (size_t i = 0; i < r.positions.size(); i++){
        const auto & c = r.positions[i];
        snprintf(line, sizeof line, "ATOM  %5zu  CA  ALA %c%4zu    %8.3f%8.3f%8.3f  1.00  0.00           C\n",
                 (i % 99999) + 1, 'A' + (char)((i/9999) % 26), (i % 9999) + 1, c[0], c[1], c[2]);
        out << line;
    }
    out << "END\n";
}

void GasMD::writeFrames(const GasMDResult & r, const std::string & filename){
    std::ofstream out(filename);
    char line[160];
    for (size_t m = 0; m < r.snapshots.size(); m++){
        const GasMDSnapshot & sn = r.snapshots[m];
        snprintf(line, sizeof line, "MODEL     %4zu\n", m + 1); out << line;
        snprintf(line, sizeof line, "REMARK 265 STEP %lu  T %.5f  KINETIC %.5f  SCORE %.6E  CLUSTERS %u  CONTACTS/ATOM %.3f  Rg %.3f  BINWIDTH %.4f\n",
                 sn.step, sn.temperature, sn.kinetic, sn.score, sn.clusters, sn.contactsPerAtom, sn.rg, sn.binWidth); out << line;
        for (size_t i = 0; i < sn.positions.size(); i++){
            const auto & c = sn.positions[i];
            snprintf(line, sizeof line, "ATOM  %5zu  CA  ALA %c%4zu    %8.3f%8.3f%8.3f  1.00  0.00           C\n",
                     (i % 99999) + 1, 'A' + (char)((i/9999) % 26), (i % 9999) + 1, c[0], c[1], c[2]);
            out << line;
        }
        out << "ENDMDL\n";
    }
    out << "END\n";
}
