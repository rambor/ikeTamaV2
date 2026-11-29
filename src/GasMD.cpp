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
}

GasMD::GasMD(PofRData *data, GasMDParams params) : pData(data), p(params), gen(params.seed) {
    binWidth = (float)pData->getBinWidth();
    invBin = 1.0f/binWidth;
    const double rLattice = binWidth*std::sqrt(3.0)/6.0;            // lattice bead radius
    const double rl = rLattice*std::sqrt(7.0)/2.0;                  // ikeTama bead volume convention (as --pgas)
    const double vBead = 4.0/3.0*M_PI*rl*rl*rl;
    const double vp = pData->getVolume();
    n = (unsigned int)std::lround(p.fraction*vp/vBead);
    if (vp <= 0 || n < 4) throw std::invalid_argument("GasMD: cannot size the model from the Porod volume");
    d0 = (float)std::cbrt(std::sqrt(2.0)*vp/n);                     // close-packed solid of n atoms fills the Porod volume
    s = d0/(float)std::pow(2.0, 1.0/6.0);
    rcut = 2.5f*s;
    wallR = 0.65f*pData->getDmax();                                // the particle fits in a sphere of radius dmax/sqrt(3) at most

    maxbin = std::max((unsigned int)hardBin(2.0*(wallR + 2.0*d0), invBin, 1u<<30) + 2, (unsigned int)pData->getShannonBins());
    pData->setScoringFunction(maxbin);
    zeroBin = pData->getZeroBin();
    target.assign(maxbin, 0.0f);
    const float * w = pData->getWorkingProbabilityPerBin();
    for (unsigned int k = 0; k < maxbin; k++) target[k] = (k < zeroBin) ? w[k] : 0.0f;

    x.assign(3*n, 0.0); v.assign(3*n, 0.0); fPair.assign(3*n, 0.0); fData.assign(3*n, 0.0); fCap.assign(3*n, 0.0);
    coeff.assign(maxbin, 0.0);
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

// Lennard-Jones, shifted to zero at the cutoff
double GasMD::pairEnergy(std::vector<double> * forces){
    buildCells(rcut);
    const double s2 = (double)s*s, rc2 = (double)rcut*rcut;
    const double sr6c = std::pow(s2/rc2, 3), shift = 4.0*(sr6c*sr6c - sr6c);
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
                const double sr2 = s2/r2, sr6 = sr2*sr2*sr2;
                e += 0.5*(4.0*(sr6*sr6 - sr6) - shift);          // each pair seen from both atoms
                const double g = 24.0*(2.0*sr6*sr6 - sr6)/r2;    // -dU/dr / r
                fx += g*dx; fy += g*dy; fz += g*dz;
            }
        if (forces){ (*forces)[3*i] += fx; (*forces)[3*i+1] += fy; (*forces)[3*i+2] += fz; }
    }
    return e;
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
                const double u = d*ib - 0.5;
                const int k0 = (int)std::floor(u);
                double g = 0.0;
                if (k0 < 0) hs[0] += 1.0;
                else if (k0 + 1 >= (int)maxbin) hs[maxbin - 1] += 1.0;
                else {
                    const double f = u - k0;
                    hs[k0] += 1.0 - f; hs[k0 + 1] += f;
                    if (a) g = ((*a)[k0 + 1] - (*a)[k0])*ib;           // dE/dd
                }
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
    for (unsigned int k = 0; k < zeroBin && k < maxbin; k++){ const double d = h[k]/H - target[k]; S += d*d; }
    return S*invBin;
}

// a_m = d(lambda N ln S)/dh_m
void GasMD::coefficients(const std::vector<double> & h, double S, std::vector<double> & a) const {
    double H = 0.0; for (double c : h) H += c;
    double D = 0.0;
    for (unsigned int k = 0; k < zeroBin && k < maxbin; k++){ const double q = h[k]/H; D += (q - target[k])*q; }
    const double pre = (double)p.dataWeight*n/(S + p.scoreFloor)*invBin*2.0/H;
    a.assign(maxbin, 0.0);
    for (unsigned int m = 0; m < maxbin; m++){
        const double q = h[m]/H;
        a[m] = pre*(((m < zeroBin) ? (q - target[m]) : 0.0) - D);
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
    return (double)p.dataWeight*n*std::log(S + p.scoreFloor);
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

void GasMD::removeDrift(){
    double cv[3] = {0,0,0};
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) cv[k] += v[3*i+k];
    for (double & q : cv) q /= n;
    for (unsigned int i = 0; i < n; i++) for (int k = 0; k < 3; k++) v[3*i+k] -= cv[k];
}

// ------------------------------------------------------------------------------------------------- run
GasMDResult GasMD::run(){
    const auto t0 = std::chrono::steady_clock::now();
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    std::normal_distribution<double> gauss(0.0, 1.0);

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

    const double dt = (double)p.dt*s, gamma = (double)p.friction/s;      // time unit: s (unit mass and well depth)
    const double c1 = std::exp(-gamma*dt), c2 = std::sqrt(1.0 - c1*c1);
    const unsigned long total = p.coolSteps + p.holdSteps;
    const unsigned long reportEvery = std::max(1ul, total/std::max(1u, p.reports));
    const unsigned long snapEvery = p.snapshots ? std::max(1ul, total/p.snapshots) : 0;
    const double maxStep = 0.2*s;                                   // guard: no atom moves more than 0.2 s per step

    // data force: exact gradient (two passes), applied as an impulse every dataEvery steps (multiple time stepping:
    // the data force changes slowly, the pair forces fast)
    auto computeData = [&](){
        std::fill(fData.begin(), fData.end(), 0.0);
        std::vector<double> h, tmp;
        histograms(h, nullptr, nullptr, nullptr);
        lastS = scoreOf(h); coefficients(h, lastS, coeff);
        histograms(tmp, nullptr, &fData, &coeff);
        const double cap = (double)p.maxDataForce/s;
        for (unsigned int i = 0; i < n; i++){
            const double m = std::sqrt(fData[3*i]*fData[3*i] + fData[3*i+1]*fData[3*i+1] + fData[3*i+2]*fData[3*i+2]);
            if (m > cap) for (int k = 0; k < 3; k++) fData[3*i+k] *= cap/m;
        }
    };
    std::vector<double> & f = fPair;
    auto forces = [&](){
        std::fill(fPair.begin(), fPair.end(), 0.0);
        pairEnergy(&fPair); wallEnergy(&fPair);
        for (size_t k = 0; k < fPair.size(); k++) fPair[k] += fCap[k];
    };
    const double kick = (double)p.dataEvery*dt;
    const double G0 = (double)p.gravity*pData->getRg()/n;          // per-atom pull ~ gravity (well depths) at Rg
    gravityNow = G0;

    GasMDResult res;
    res.params = p; res.startN = n; res.d0 = d0; res.s = s; res.wallRadius = wallR;
    computeData(); forces();
    for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*kick*fData[k];      // first half impulse

    if (p.verbose){
        printf("  GAS MD  N %u  d0 %.3f A  LJ s %.3f A  cutoff %.2f A  wall %.1f A  bins %u (data %u)\n", n, d0, s, rcut, wallR, maxbin, zeroBin);
        printf("  T %.3f -> %.3f over %lu steps, hold %lu   dt %.4f  friction %.3f  data weight %.3f (every %u steps)  gravity %.3f\n",
               p.T0, p.T1, p.coolSteps, p.holdSteps, p.dt, p.friction, p.dataWeight, p.dataEvery, p.gravity);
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

    for (unsigned long step = 0; step < total; step++){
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
        forces();
        for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += 0.5*dt*f[k];   // B
        if (p.capture > 0 && (step + 1) % p.captureEvery == 0) updateCapture((double)p.capture/s);
        if ((step + 1) % p.dataEvery == 0){                         // data impulse at the block boundary
            gravityNow = (step + 1 < p.coolSteps) ? G0*(1.0 - (double)(step + 1)/p.coolSteps) : 0.0;
            computeData();
            for (size_t k = 0; k < 3*(size_t)n; k++) v[k] += kick*fData[k];
        }
        if ((step + 1) % 100 == 0) removeDrift();

        if (snapEvery && step % snapEvery == 0) record(step, T);
        if (p.verbose && (step + 1) % reportEvery == 0){
            double ke = 0; for (double q : v) ke += q*q;
            const unsigned int cl = clusterLabels(label, cont);
            const double cpa = std::accumulate(cont.begin(), cont.end(), 0.0)/n;
            printf("  GAS MD %3lu%%  T %.4f (kinetic %.4f)  clusters %5u  contacts/atom %5.2f  Rg %7.2f  S %.4E\n",
                   (step + 1)*100/total, T, ke/(3.0*n), cl, cpa, radiusOfGyration(), lastS);
            fflush(stdout);
        }
    }
    if (snapEvery) record(total, p.T1);

    // the model: largest cluster, centred
    const unsigned int cl = clusterLabels(label, cont);
    std::vector<unsigned int> size(cl, 0); for (int l : label) size[l]++;
    const int big = (int)(std::max_element(size.begin(), size.end()) - size.begin());
    std::vector<unsigned int> keep; for (unsigned int i = 0; i < n; i++) if (label[i] == big) keep.push_back(i);
    double c[3] = {0,0,0}; for (unsigned int i : keep) for (int k = 0; k < 3; k++) c[k] += x[3*i+k];
    for (double & q : c) q /= keep.size();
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
        res.score = pData->getScore(h);
    }
    res.dataFile = pData->getFilename(); res.dataRg = pData->getRg(); res.dmax = pData->getDmax();
    res.porodVolume = pData->getVolume(); res.binWidth = binWidth; res.bins = maxbin;
    res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (p.verbose)
        printf("  GAS MD MODEL  atoms %u of %u (clusters %u)  score %.4E  Rg %.2f (data %.2f)  contacts/atom %.2f  %.0f s\n",
               res.finalN, n, cl, res.score, res.rg, res.dataRg, res.contactsPerAtom, res.seconds);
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
    rem("ATOMS", std::to_string(r.startN) + num(q.fraction, " (%.3f x Porod count)"));
    rem("PAIR MINIMUM d0", num(r.d0, "%.4f (Angstroms; close packing fills the Porod volume)"));
    rem("LENNARD-JONES s", num(r.s, "%.4f (Angstroms), cut at 2.5 s"));
    rem("WALL RADIUS", num(r.wallRadius, "%.2f (Angstroms)"));
    rem("TEMPERATURE", num(q.T0, "%.4f") + num(q.T1, " -> %.4f (well depth = 1)"));
    rem("COOLING STEPS", std::to_string(q.coolSteps));
    rem("HOLD STEPS", std::to_string(q.holdSteps));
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
        snprintf(line, sizeof line, "REMARK 265 STEP %lu  T %.5f  KINETIC %.5f  SCORE %.6E  CLUSTERS %u  CONTACTS/ATOM %.3f  Rg %.3f\n",
                 sn.step, sn.temperature, sn.kinetic, sn.score, sn.clusters, sn.contactsPerAtom, sn.rg); out << line;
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
