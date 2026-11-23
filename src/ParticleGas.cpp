#include "ParticleGas.h"
#include <sastools/PofRData.h>
extern "C" {
#include <libqhull/qhull_a.h>
}

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <fstream>
#include <cstdint>
#include <functional>

ParticleGas::ParticleGas(PofRData *data, ParticleGasParams params) : pData(data), p(params), gen(params.seed) {
    binWidth = (float)pData->getBinWidth();
    invBin = 1.0f/binWidth;
    const float r = binWidth*std::sqrt(3.0f)/6.0f;     // lattice bead radius
    sigma = 2.0f*r;                                   // hard core = lattice neighbour distance
    sigma2 = sigma*sigma;
    rc = p.contactRange*sigma; rc2 = rc*rc;
    R = 0.5f*pData->getDmax();
    maxbin = std::max((unsigned int)pData->convertToBin(2.0f*R) + 2, pData->getShannonBins());
    pData->setScoringFunction(maxbin);
    hist.assign(maxbin, 0); trial.assign(maxbin, 0);

    cellSize = rc;
    origin = -(R + rc);
    nc = (int)std::ceil(2.0f*(R + rc)/cellSize) + 1;
    cells.assign((size_t)nc*nc*nc, {});
}

int ParticleGas::cellIndex(float a, float b, float c) const {
    const int i = std::min(nc-1, std::max(0, (int)((a - origin)/cellSize)));
    const int j = std::min(nc-1, std::max(0, (int)((b - origin)/cellSize)));
    const int k = std::min(nc-1, std::max(0, (int)((c - origin)/cellSize)));
    return (i*nc + j)*nc + k;
}

void ParticleGas::cellInsert(unsigned int i){
    const int c = cellIndex(x[i], y[i], z[i]);
    cellOf[i] = (unsigned int)c; slotOf[i] = (unsigned int)cells[c].size(); cells[c].push_back(i);
}

void ParticleGas::cellErase(unsigned int i){
    auto & v = cells[cellOf[i]];
    const unsigned int s = slotOf[i], last = v.back();
    v[s] = last; slotOf[last] = s; v.pop_back();
}

bool ParticleGas::overlaps(float a, float b, float c, unsigned int skip) const {
    const int ci = std::min(nc-1, std::max(0, (int)((a - origin)/cellSize)));
    const int cj = std::min(nc-1, std::max(0, (int)((b - origin)/cellSize)));
    const int ck = std::min(nc-1, std::max(0, (int)((c - origin)/cellSize)));
    for (int i = std::max(0, ci-1); i <= std::min(nc-1, ci+1); i++)
        for (int j = std::max(0, cj-1); j <= std::min(nc-1, cj+1); j++)
            for (int k = std::max(0, ck-1); k <= std::min(nc-1, ck+1); k++)
                for (unsigned int q : cells[(i*nc + j)*nc + k]){
                    if (q == skip) continue;
                    const float dx = x[q]-a, dy = y[q]-b, dz = z[q]-c;
                    if (dx*dx + dy*dy + dz*dz < sigma2) return true;
                }
    return false;
}

unsigned int ParticleGas::contactsAt(float a, float b, float c, unsigned int skip, std::vector<unsigned int> * list) const {
    unsigned int count = 0;
    const int ci = std::min(nc-1, std::max(0, (int)((a - origin)/cellSize)));
    const int cj = std::min(nc-1, std::max(0, (int)((b - origin)/cellSize)));
    const int ck = std::min(nc-1, std::max(0, (int)((c - origin)/cellSize)));
    for (int i = std::max(0, ci-1); i <= std::min(nc-1, ci+1); i++)
        for (int j = std::max(0, cj-1); j <= std::min(nc-1, cj+1); j++)
            for (int k = std::max(0, ck-1); k <= std::min(nc-1, ck+1); k++)
                for (unsigned int q : cells[(i*nc + j)*nc + k]){
                    if (q == skip) continue;
                    const float dx = x[q]-a, dy = y[q]-b, dz = z[q]-c;
                    if (dx*dx + dy*dy + dz*dz < rc2){ count++; if (list) list->push_back(q); }
                }
    return count;
}

void ParticleGas::randomInBall(float radius, float & a, float & b, float & c){
    do { a = (float)(2*uni(gen)-1); b = (float)(2*uni(gen)-1); c = (float)(2*uni(gen)-1); } while (a*a + b*b + c*c > 1.0f);
    a *= radius; b *= radius; c *= radius;
}

void ParticleGas::randomInSphere(float & a, float & b, float & c){ randomInBall(R, a, b, c); }

void ParticleGas::addParticle(float a, float b, float c){
    x[n] = a; y[n] = b; z[n] = c; cellInsert(n); n++;
}

// remove particle i: the last particle takes its slot
void ParticleGas::removeParticle(unsigned int i){
    cellErase(i);
    const unsigned int last = n - 1;
    if (i != last){
        cellErase(last);
        x[i] = x[last]; y[i] = y[last]; z[i] = z[last];
        if (!label.empty()) label[i] = label[last];
        if (!isVertex.empty()) isVertex[i] = isVertex[last];
        if (!cnt.empty()) cnt[i] = cnt[last];
        cellInsert(i);
    }
    n--;
}

void ParticleGas::recomputeHistogram(){
    std::fill(hist.begin(), hist.end(), 0);
    pairs = 0;
    for (unsigned int i = 0; i < n; i++)
        for (unsigned int j = i+1; j < n; j++){
            const float dx = x[i]-x[j], dy = y[i]-y[j], dz = z[i]-z[j];
            const float d2 = dx*dx + dy*dy + dz*dz;
            hist[binOf(std::sqrt(d2))]++;
            if (d2 < rc2) pairs++;
        }
}

double ParticleGas::score(std::vector<unsigned int> & h){ return pData->getScore(h); }

// the refine contact potential (contactCost in AnnealTrackers.h) and the flat-bottomed variant
double ParticleGas::contactPotential(int c) const {
    double diff = 0.0;
    if (p.potential == 1){
        if (c < 4) diff = 4.5 - c; else if (c > 9) diff = c - 9.0;
        return diff*diff;
    }
    if (c > 3) diff = c - 3.0; else diff = 4.5 - c;
    return diff*diff;
}

double ParticleGas::computeHull(const std::vector<std::array<float,3>> & pts, std::vector<uint8_t> * vflags, std::vector<std::array<double,4>> * pl){
    const size_t m = pts.size();
    if (m < 4) return 0.0;
    std::vector<coordT> c(3*m);
    for (size_t i = 0; i < m; i++){ c[3*i] = pts[i][0]; c[3*i+1] = pts[i][1]; c[3*i+2] = pts[i][2]; }
    char flags[] = "qhull FA";
    double v = 0.0;
    if (!qh_new_qhull(3, (int)m, c.data(), 0, flags, nullptr, nullptr)){
        v = qh totvol;
        if (vflags){
            vflags->assign(isVertex.size(), 0);
            pl->clear();
            facetT *facet; vertexT *vertex;
            FORALLfacets { pl->push_back({facet->normal[0], facet->normal[1], facet->normal[2], facet->offset}); }
            FORALLvertices { (*vflags)[qh_pointid(vertex->point)] = 1; }
        }
    }
    qh_freeqhull(!qh_ALL);
    int curlong, totlong; qh_memfreeshort(&curlong, &totlong);
    return v;
}

bool ParticleGas::insideHull(float a, float b, float c) const {
    for (const auto & pl : planes) if (pl[0]*a + pl[1]*b + pl[2]*c + pl[3] > -1e-6) return false;
    return true;
}

void ParticleGas::relabel(){
    std::fill(label.begin(), label.begin() + n, -1);
    std::vector<unsigned int> stack, nb;
    clusters = 0;
    for (unsigned int s = 0; s < n; s++){
        if (label[s] >= 0) continue;
        const int id = (int)clusters++;
        stack.assign(1, s); label[s] = id;
        while (!stack.empty()){
            const unsigned int q = stack.back(); stack.pop_back();
            nb.clear(); contactsAt(x[q], y[q], z[q], q, &nb);
            for (unsigned int t : nb) if (label[t] < 0){ label[t] = id; stack.push_back(t); }
        }
    }
    nextLabel = (int)clusters;
}

// number of clusters after a trial move (kind 0 move i to (a,b,c), 1 add at (a,b,c), 2 remove i)
int ParticleGas::trialClusters(int kind, unsigned int i, float a, float b, float c, bool & topologyChanged){
    int count = (int)clusters;
    int pieces = 1;
    topologyChanged = false;
    lastSplit = false; lastJoins = 0; lastJoinLabel = -1;
    std::vector<unsigned int> S, nb, stack;
    if (kind != 1){
        contactsAt(x[i], y[i], z[i], i, &S);
        if (S.empty()){ count -= 1; pieces = 0; topologyChanged = true; }
        else if (S.size() > 1){
            // quick check: the old neighbours touch each other directly (union-find on S only)
            std::vector<int> par(S.size()); for (size_t u = 0; u < S.size(); u++) par[u] = (int)u;
            std::function<int(int)> root = [&](int u){ while (par[u] != u){ par[u] = par[par[u]]; u = par[u]; } return u; };
            int comps = (int)S.size();
            for (size_t u = 0; u < S.size() && comps > 1; u++)
                for (size_t w = u+1; w < S.size() && comps > 1; w++){
                    const float dx = x[S[u]]-x[S[w]], dy = y[S[u]]-y[S[w]], dz = z[S[u]]-z[S[w]];
                    if (dx*dx + dy*dy + dz*dz < rc2){ const int a = root((int)u), b = root((int)w); if (a != b){ par[a] = b; comps--; } }
                }
            if (comps == 1) goto joined;
            // local search: from S[0], through particles within 2 rc of i, never through i
            stamp++;
            const float lim2 = 4.0f*rc2;
            stack.assign(1, S[0]); mark[S[0]] = stamp;
            while (!stack.empty()){
                const unsigned int q = stack.back(); stack.pop_back();
                nb.clear(); contactsAt(x[q], y[q], z[q], q, &nb);
                for (unsigned int t : nb){
                    if (t == i || mark[t] == stamp) continue;
                    const float dx = x[t]-x[i], dy = y[t]-y[i], dz = z[t]-z[i];
                    if (dx*dx + dy*dy + dz*dz > lim2) continue;
                    mark[t] = stamp; stack.push_back(t);
                }
            }
            bool all = true; for (unsigned int q : S) if (mark[q] != stamp){ all = false; break; }
            if (!all){
                // full search of each piece of i's cluster without i
                stamp++; pieces = 0;
                for (unsigned int s0 : S){
                    if (mark[s0] == stamp) continue;
                    const int pid = pieces++;
                    stack.assign(1, s0); mark[s0] = stamp; piece[s0] = pid;
                    while (!stack.empty()){
                        const unsigned int q = stack.back(); stack.pop_back();
                        nb.clear(); contactsAt(x[q], y[q], z[q], q, &nb);
                        for (unsigned int t : nb) if (t != i && mark[t] != stamp){ mark[t] = stamp; piece[t] = pid; stack.push_back(t); }
                    }
                }
                count += pieces - 1;
                if (pieces > 1){ topologyChanged = true; lastSplit = true; }
            }
        }
    }
    joined:
    if (kind == 2) return count;
    // the particle at its new position joins every cluster (or piece) it touches
    nb.clear(); contactsAt(a, b, c, (kind == 0) ? i : (unsigned int)-1, &nb);
    std::vector<long> ids;
    for (unsigned int q : nb){
        long id;
        if (kind == 0 && label[q] == label[i]) id = (pieces > 1) ? -1 - (long)piece[q] : (long)label[i];
        else id = label[q];
        ids.push_back(id);
    }
    std::sort(ids.begin(), ids.end()); ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    count += 1 - (int)ids.size();
    lastJoins = (int)ids.size();
    if (ids.size() == 1) lastJoinLabel = (ids[0] >= 0) ? (int)ids[0] : label[i];
    if (ids.size() != 1 || (kind == 0 && ids[0] != (long)label[i])) topologyChanged = true;
    return count;
}

std::vector<unsigned int> ParticleGas::largestCluster() const {
    std::vector<int> label(n, -1);
    std::vector<unsigned int> best, current, stack, nb;
    for (unsigned int s = 0; s < n; s++){
        if (label[s] >= 0) continue;
        current.clear(); stack.assign(1, s); label[s] = (int)s;
        while (!stack.empty()){
            const unsigned int q = stack.back(); stack.pop_back(); current.push_back(q);
            nb.clear(); contactsAt(x[q], y[q], z[q], q, &nb);
            for (unsigned int t : nb) if (label[t] < 0){ label[t] = (int)s; stack.push_back(t); }
        }
        if (current.size() > best.size()) best = current;
    }
    return best;
}

ParticleGasResult ParticleGas::run(){
    const auto t0 = std::chrono::steady_clock::now();
    const float rl = sigma/2.0f*std::sqrt(7.0f)/2.0f;
    const double vBead = 4.0/3.0*M_PI*rl*rl*rl;
    const auto N0 = (unsigned int)std::round(p.fraction*pData->getVolume()/vBead);
    if (pData->getVolume() <= 0 || N0 < 4) throw std::invalid_argument("ParticleGas: cannot size the model from the Porod volume");
    const unsigned int nMin = std::max(4u, (unsigned int)(0.5*N0)), nMax = (unsigned int)(1.5*N0) + 1;
    x.assign(nMax + 1, 0); y.assign(nMax + 1, 0); z.assign(nMax + 1, 0);
    cellOf.assign(nMax + 1, 0); slotOf.assign(nMax + 1, 0);
    label.assign(nMax + 1, -1); mark.assign(nMax + 1, 0); piece.assign(nMax + 1, 0); tracking = false;
    isVertex.assign(nMax + 1, 0); planes.clear(); hullVolume = 0;
    refining = false; cnt.clear(); costSum = 0.0;
    const double hullCap = p.hullRatio*pData->getVolume();
    auto snapshot = [&](){ scratch.resize(n); for (unsigned int q = 0; q < n; q++) scratch[q] = {x[q], y[q], z[q]}; };
    auto refreshHull = [&](){ snapshot(); hullVolume = computeHull(scratch, &isVertex, &planes); };
    for (auto & c : cells) c.clear();
    n = 0;

    // the gas: random, non-overlapping positions in the sphere of diameter dmax
    while (n < N0){
        float a, b, c; randomInSphere(a, b, c);
        if (!overlaps(a, b, c, nMax)) addParticle(a, b, c);
    }
    recomputeHistogram();
    double kl = score(hist);
    if (p.verbose) printf("  PARTICLE GAS  N %u  sigma %.2f A  contact < %.2f A  sphere radius %.1f A  bins %u  start D_KL %.4E\n",
                          N0, sigma, rc, R, maxbin, kl);

    double eps = 0.0, epsB = 0.0, epsH = 0.0, Ttrack = 0.0, wC = 0.0;
    float step = sigma;                                   // displacement step, adapted to ~40% acceptance
    unsigned long tried = 0, took = 0;
    std::vector<unsigned int> nbOld;

    // kind: 0 move, 1 add, 2 remove. Returns the change in E at the current eps (uses trial), or a huge value if invalid.
    struct Move { int kind; unsigned int i; float a, b, c; int dContacts; double kl; int clusters; bool topo; double hull; bool hullChanged;
                  bool splits; int joins; int joinLabel;
                  std::vector<unsigned int> A, B; double dCost; };
    std::vector<unsigned int> members; std::vector<uint8_t> inC;
    // hull volume after a trial move (only when tracking); qhull runs only if the move can change the hull
    auto trialHull = [&](Move & m){
        m.hullChanged = false; m.hull = hullVolume;
        if (!tracking || p.hullKT <= 0) return;
        if (m.kind == 0 && !isVertex[m.i] && insideHull(m.a, m.b, m.c)) return;
        if (m.kind == 1 && insideHull(m.a, m.b, m.c)) return;
        if (m.kind == 2 && !isVertex[m.i]) return;
        snapshot();
        if (m.kind == 0) scratch[m.i] = {m.a, m.b, m.c};
        else if (m.kind == 1) scratch.push_back({m.a, m.b, m.c});
        else if (m.kind == 2){ scratch[m.i] = scratch.back(); scratch.pop_back(); }
        else for (unsigned int q : members){ scratch[q][0] += m.a; scratch[q][1] += m.b; scratch[q][2] += m.c; }
        m.hull = computeHull(scratch, &pendingVertex, &pendingPlanes); m.hullChanged = true;
    };
    auto hullEnergy = [&](double v, unsigned int count){ const double xx = std::max(0.0, v/hullCap - 1.0); return epsH*(double)count*xx*xx; };
    // rigid translation of the cluster of particle m.i by (m.a, m.b, m.c); a cluster has no contacts outside itself,
    // so the change in contacts is the new cross contacts, and every other cluster it touches merges with it
    auto proposeCluster = [&](Move & m) -> bool {
        m.kind = 3;
        m.i = std::uniform_int_distribution<unsigned int>(0, n-1)(gen);
        const int L = label[m.i];
        members.clear(); for (unsigned int q = 0; q < n; q++) if (label[q] == L) members.push_back(q);
        if (members.size()*2 > n) return false;
        inC.assign(n, 0); for (unsigned int q : members) inC[q] = 1;
        if (uni(gen) < 0.5) randomInBall(2.0f*sigma, m.a, m.b, m.c);
        else {
            // docking: a random member moves along the line to its nearest particle outside the cluster, to a random
            // distance inside contact range (the whole cluster moves with it)
            const unsigned int bq = members[std::uniform_int_distribution<size_t>(0, members.size()-1)(gen)];
            float best = 1e30f; unsigned int bt = 0;
            for (unsigned int t = 0; t < n; t++){
                if (inC[t]) continue;
                const float dx = x[t]-x[bq], dy = y[t]-y[bq], dz = z[t]-z[bq], d2 = dx*dx + dy*dy + dz*dz;
                if (d2 < best){ best = d2; bt = t; }
            }
            const float d = std::sqrt(best), target = sigma*1.02f + (float)uni(gen)*(rc - sigma*1.02f);
            if (d <= target) return false;
            const float sc = (d - target)/d;
            m.a = (x[bt]-x[bq])*sc; m.b = (y[bt]-y[bq])*sc; m.c = (z[bt]-z[bq])*sc;
        }
        int cross = 0; std::vector<int> touched; std::vector<unsigned int> nb;
        for (unsigned int q : members){
            const float a = x[q]+m.a, b = y[q]+m.b, c = z[q]+m.c;
            if (a*a + b*b + c*c > R*R) return false;
            nb.clear(); contactsAt(a, b, c, q, &nb);
            for (unsigned int t : nb){
                if (inC[t]) continue;
                const float dx = x[t]-a, dy = y[t]-b, dz = z[t]-c;
                if (dx*dx + dy*dy + dz*dz < sigma2) return false;
                cross++; touched.push_back(label[t]);
            }
        }
        std::sort(touched.begin(), touched.end()); touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
        m.dContacts = cross;
        m.clusters = (int)clusters - (int)touched.size();
        m.topo = !touched.empty();
        trial = hist;
        for (unsigned int q : members)
            for (unsigned int j = 0; j < n; j++){
                if (inC[j]) continue;
                float dx = x[j]-x[q], dy = y[j]-y[q], dz = z[j]-z[q];
                trial[binOf(std::sqrt(dx*dx + dy*dy + dz*dz))]--;
                dx = x[j]-x[q]-m.a; dy = y[j]-y[q]-m.b; dz = z[j]-z[q]-m.c;
                trial[binOf(std::sqrt(dx*dx + dy*dy + dz*dz))]++;
            }
        m.kl = score(trial);
        trialHull(m);
        return true;
    };
    auto propose = [&](double globalShare, bool keepContact, Move & m) -> bool {
        if (tracking && clusters > 1 && uni(gen) < p.clusterMoves) return proposeCluster(m);
        const double r = uni(gen);
        m.A.clear(); m.B.clear(); m.dCost = 0.0;
        if (r < (refining ? p.refineAddRemove : p.addRemove)){
            const bool add = (n <= nMin) ? true : (n >= nMax) ? false : (uni(gen) < 0.5);
            if (add){
                m.kind = 1;
                if (uni(gen) < globalShare) randomInSphere(m.a, m.b, m.c);
                else {
                    const unsigned int j = std::uniform_int_distribution<unsigned int>(0, n-1)(gen);
                    float u, v, w; randomInBall(1.0f, u, v, w);
                    const float len = std::sqrt(u*u + v*v + w*w);
                    if (len < 1e-6f) return false;
                    const float d = sigma + (float)uni(gen)*(rc - sigma);
                    m.a = x[j] + u/len*d; m.b = y[j] + v/len*d; m.c = z[j] + w/len*d;
                }
                if (m.a*m.a + m.b*m.b + m.c*m.c > R*R || overlaps(m.a, m.b, m.c, nMax)) return false;
                const unsigned int c = contactsAt(m.a, m.b, m.c, nMax, &m.B);
                if (keepContact && c == 0) return false;
                m.dContacts = (int)c;
                trial = hist;
                for (unsigned int j = 0; j < n; j++){
                    const float dx = x[j]-m.a, dy = y[j]-m.b, dz = z[j]-m.c;
                    trial[binOf(std::sqrt(dx*dx + dy*dy + dz*dz))]++;
                }
            } else {
                m.kind = 2;
                m.i = std::uniform_int_distribution<unsigned int>(0, n-1)(gen);
                nbOld.clear();
                const unsigned int c = contactsAt(x[m.i], y[m.i], z[m.i], m.i, &nbOld);
                if (keepContact) for (unsigned int j : nbOld) if (contactsOf(j) <= 1) return false;
                m.A = nbOld;
                m.dContacts = -(int)c;
                trial = hist;
                for (unsigned int j = 0; j < n; j++){
                    if (j == m.i) continue;
                    const float dx = x[j]-x[m.i], dy = y[j]-y[m.i], dz = z[j]-z[m.i];
                    trial[binOf(std::sqrt(dx*dx + dy*dy + dz*dz))]--;
                }
            }
        } else {
            m.kind = 0;
            m.i = std::uniform_int_distribution<unsigned int>(0, n-1)(gen);
            if (uni(gen) < globalShare) randomInSphere(m.a, m.b, m.c);
            else { float u, v, w; randomInBall(step, u, v, w); m.a = x[m.i] + u; m.b = y[m.i] + v; m.c = z[m.i] + w; }
            if (m.a*m.a + m.b*m.b + m.c*m.c > R*R || overlaps(m.a, m.b, m.c, m.i)) return false;
            nbOld.clear();
            const unsigned int cOld = contactsAt(x[m.i], y[m.i], z[m.i], m.i, &nbOld);
            const unsigned int cNew = contactsAt(m.a, m.b, m.c, m.i, &m.B);
            m.A = nbOld;
            if (keepContact){
                if (cNew == 0) return false;
                for (unsigned int j : nbOld){
                    const float dx = x[j]-m.a, dy = y[j]-m.b, dz = z[j]-m.c;
                    if (contactsOf(j) <= 1 && dx*dx + dy*dy + dz*dz >= rc2) return false;
                }
            }
            m.dContacts = (int)cNew - (int)cOld;
            trial = hist;
            for (unsigned int j = 0; j < n; j++){
                if (j == m.i) continue;
                float dx = x[j]-x[m.i], dy = y[j]-y[m.i], dz = z[j]-z[m.i];
                trial[binOf(std::sqrt(dx*dx + dy*dy + dz*dz))]--;
                dx = x[j]-m.a; dy = y[j]-m.b; dz = z[j]-m.c;
                trial[binOf(std::sqrt(dx*dx + dy*dy + dz*dz))]++;
            }
        }
        if (refining){
            // change in the summed contact potential: old neighbours lose the particle, new ones gain it
            std::sort(m.A.begin(), m.A.end()); std::sort(m.B.begin(), m.B.end());
            double d = 0.0;
            if (m.kind == 0){
                for (unsigned int j : m.A) if (!std::binary_search(m.B.begin(), m.B.end(), j)) d += contactPotential(cnt[j]-1) - contactPotential(cnt[j]);
                for (unsigned int j : m.B) if (!std::binary_search(m.A.begin(), m.A.end(), j)) d += contactPotential(cnt[j]+1) - contactPotential(cnt[j]);
                d += contactPotential((int)m.B.size()) - contactPotential(cnt[m.i]);
            } else if (m.kind == 1){
                for (unsigned int j : m.B) d += contactPotential(cnt[j]+1) - contactPotential(cnt[j]);
                d += contactPotential((int)m.B.size());
            } else {
                for (unsigned int j : m.A) d += contactPotential(cnt[j]-1) - contactPotential(cnt[j]);
                d -= contactPotential(cnt[m.i]);
            }
            m.dCost = d;
        }
        m.kl = score(trial);
        if (tracking){ m.clusters = trialClusters(m.kind, m.i, m.a, m.b, m.c, m.topo); m.splits = lastSplit; m.joins = lastJoins; m.joinLabel = lastJoinLabel; }
        trialHull(m);
        return true;
    };
    auto deltaE = [&](const Move & m){
        const int dn = (m.kind == 1) ? 1 : (m.kind == 2) ? -1 : 0;
        const double db = tracking ? epsB*((double)m.clusters - (double)clusters)
                                     + hullEnergy(m.hull, n + dn) - hullEnergy(hullVolume, n) : 0.0;
        const double dc = refining ? wC*((costSum + m.dCost)/(double)(n + dn) - costSum/(double)n) : 0.0;
        return (m.kl - kl) + eps*((double)p.balance*dn - (double)m.dContacts) + db + dc;
    };
    auto commit = [&](const Move & m){
        if (refining){
            if (m.kind == 0){
                for (unsigned int j : m.A) if (!std::binary_search(m.B.begin(), m.B.end(), j)) cnt[j]--;
                for (unsigned int j : m.B) if (!std::binary_search(m.A.begin(), m.A.end(), j)) cnt[j]++;
                cnt[m.i] = (int)m.B.size();
            } else if (m.kind == 1){ for (unsigned int j : m.B) cnt[j]++; cnt[n] = (int)m.B.size(); }
            else if (m.kind == 2){ for (unsigned int j : m.A) cnt[j]--; }
            costSum += m.dCost;
        }
        if (m.kind == 3){
            for (unsigned int q : members){ cellErase(q); x[q] += m.a; y[q] += m.b; z[q] += m.c; cellInsert(q); }
        }
        else if (m.kind == 0){ cellErase(m.i); x[m.i] = m.a; y[m.i] = m.b; z[m.i] = m.c; cellInsert(m.i); }
        else if (m.kind == 1){ addParticle(m.a, m.b, m.c); if (tracking) label[n-1] = -1; }
        else removeParticle(m.i);
        hist.swap(trial); kl = m.kl; pairs += m.dContacts;
        if (tracking && m.hullChanged){ isVertex.swap(pendingVertex); planes.swap(pendingPlanes); hullVolume = m.hull; }
        if (tracking){
            if (m.kind == 3){ if (m.topo) relabel(); }
            else if (m.kind == 2){ if (m.splits) relabel(); else clusters = (unsigned int)m.clusters; }
            else if (m.splits || m.joins > 1) relabel();
            else {
                const unsigned int q = (m.kind == 1) ? n-1 : m.i;
                label[q] = (m.joins == 0) ? nextLabel++ : m.joinLabel;
                clusters = (unsigned int)m.clusters;
            }
        }
    };
    auto adaptStep = [&](const Move & m, bool accepted){
        if (m.kind != 0) return;
        tried++; if (accepted) took++;
        if (tried == 500){
            const double rate = (double)took/(double)tried;
            if (rate > 0.45) step = std::min(2.0f*R, step*1.15f);
            else if (rate < 0.35) step = std::max(0.02f*sigma, step*0.87f);
            tried = took = 0;
        }
    };

    // starting temperature: median uphill change of gas moves = acceptance 1/2
    std::vector<double> uphill;
    Move m{};
    for (int s = 0; s < 2000 && uphill.size() < 300; s++){
        if (!propose(1.0, false, m)) continue;
        const double d = deltaE(m);
        if (d > 0) uphill.push_back(d);
    }
    std::sort(uphill.begin(), uphill.end());
    const double T0 = uphill.empty() ? 1e-3*kl : uphill[uphill.size()/2]/std::log(2.0);
    const double Tend = T0*p.tempRatio;
    const double nlogn = (double)N0*std::log((double)N0);
    const auto steps = (unsigned long)std::max(20000.0, p.sweeps*nlogn);
    if (p.verbose) printf("  COOLING %lu moves  T %.3E -> %.3E  attraction 0 -> %.2f kT/contact  add/remove %.3f (balance %.1f)\n",
                          steps, T0, Tend, p.contactKT, p.addRemove, p.balance);

    const unsigned long report = std::max(1ul, steps/10);
    std::vector<ParticleGasSnapshot> snaps;
    const double lowEstimate = std::max(20000.0, p.lowTSweeps*nlogn);
    const unsigned long snapEvery = p.snapshots ? std::max(1ul, (unsigned long)((steps + lowEstimate)/p.snapshots)) : 0;
    auto recordFrame = [&](int stage, unsigned long move, double T){
        ParticleGasSnapshot sn; sn.stage = stage; sn.move = move; sn.temperature = T; sn.kl = kl; sn.step = step;
        sn.tracking = tracking; sn.contactsPerParticle = 2.0*pairs/std::max(1u, n);
        sn.hullOverPorod = tracking ? hullVolume/pData->getVolume() : 0.0;
        const std::vector<unsigned int> big = largestCluster();
        sn.outsideMain = 1.0 - (double)big.size()/std::max(1u, n);
        { std::vector<int> seen(n, 0); std::vector<unsigned int> nb, st; unsigned int c = 0;
          for (unsigned int s0 = 0; s0 < n; s0++){ if (seen[s0]) continue; c++; st.assign(1, s0); seen[s0] = 1;
            while (!st.empty()){ unsigned int q = st.back(); st.pop_back(); nb.clear(); contactsAt(x[q], y[q], z[q], q, &nb);
              for (unsigned int t : nb) if (!seen[t]){ seen[t] = 1; st.push_back(t); } } }
          sn.clusters = c; }
        for (unsigned int q = 0; q < n; q++) sn.positions.push_back({x[q], y[q], z[q]});
        sn.histogram = hist;
        snaps.push_back(std::move(sn));
    };
    unsigned long acc = 0, prop = 0;
    for (unsigned long s = 0; s < steps; s++){
        const double f = (double)s/(double)steps;
        const double T = T0*std::pow(Tend/T0, f);
        if (!tracking && f >= p.trackFrom){ tracking = true; relabel(); refreshHull(); Ttrack = T; }
        // attraction in kT of the current temperature; the cluster penalty in kT of the temperature at which tracking
        // started, so it does not fade as T -> 0 (merging fragments costs D_KL on a scale that does not shrink with T)
        eps = p.contactKT*f*(tracking ? Ttrack : T); epsB = tracking ? p.bodyKT*f*Ttrack : 0.0; epsH = tracking ? p.hullKT*f*Ttrack : 0.0;
        const bool ok = propose(p.globalShare*(1.0 - f), false, m);
        bool accepted = false;
        if (ok){
            prop++;
            const double d = deltaE(m);
            if (d <= 0 || std::exp(-d/T) > uni(gen)){ commit(m); accepted = true; acc++; }
        }
        adaptStep(m, accepted && ok);
        if (snapEvery && s % snapEvery == 0) recordFrame(0, s, T);
        if (p.verbose && (s+1) % report == 0){
            printf("  GAS %3lu%%  T %.3E  N %5u  clusters %5d  contacts/particle %5.2f  D_KL %.4E  hull %.2f Vp  step %.2f A  accepted %.3f\n",
                   (s+1)*100/steps, T, n, tracking ? (int)clusters : -1, 2.0*pairs/n, kl, hullVolume/pData->getVolume(), step, prop ? (double)acc/prop : 0.0);
            acc = prop = 0;
        }
    }

    // anneal at T_end (fragments can still coalesce by cluster moves); no move may leave a particle isolated
    if (p.verbose){ tracking = true; relabel(); printf("  CONDENSED  %u particles in %u clusters  D_KL %.4E\n", n, clusters, kl); }
    eps = p.contactKT*Ttrack; epsB = p.bodyKT*Ttrack; epsH = p.hullKT*Ttrack;
    tracking = true; relabel(); refreshHull();
    const auto lowSteps = (unsigned long)std::max(20000.0, p.lowTSweeps*(double)n*std::log((double)n));
    double energy = kl + eps*((double)p.balance*n - (double)pairs), lowest = energy;
    std::vector<std::array<float,3>> best; best.reserve(n);
    for (unsigned int q = 0; q < n; q++) best.push_back({x[q], y[q], z[q]});
    const unsigned long reportLow = std::max(1ul, lowSteps/4);
    acc = prop = 0;
    for (unsigned long s = 0; s < lowSteps; s++){
        const bool ok = propose(0.0, true, m);
        bool accepted = false;
        if (ok){
            prop++;
            const double d = deltaE(m);
            if (d <= 0 || std::exp(-d/Tend) > uni(gen)){ commit(m); energy += d; accepted = true; acc++; }
        }
        adaptStep(m, accepted && ok);
        if (snapEvery && s % snapEvery == 0) recordFrame(1, steps + s, Tend);
        if (energy < lowest){
            lowest = energy; best.clear();
            for (unsigned int q = 0; q < n; q++) best.push_back({x[q], y[q], z[q]});
        }
        if (p.verbose && (s+1) % reportLow == 0){
            printf("  LOW T %3lu%%  N %5u  contacts/particle %5.2f  D_KL %.4E  step %.2f A  accepted %.3f\n",
                   (s+1)*100/lowSteps, n, 2.0*pairs/n, kl, step, prop ? (double)acc/prop : 0.0);
            acc = prop = 0;
        }
    }

    // ------------------------------------------------------------------------------------------------ refinement
    unsigned int refineStartN = 0; double refineStartKL = 0;
    if (p.refineSweeps > 0){
        for (auto & c : cells) c.clear();
        n = 0;
        for (auto & q : best) addParticle(q[0], q[1], q[2]);
        recomputeHistogram(); kl = score(hist);
        tracking = true; relabel();
        if (clusters > 1){
            std::vector<unsigned int> keep = largestCluster(); std::vector<std::array<float,3>> kept;
            for (unsigned int q : keep) kept.push_back({x[q], y[q], z[q]});
            for (auto & c : cells) c.clear();
            n = 0; for (auto & q : kept) addParticle(q[0], q[1], q[2]);
            recomputeHistogram(); kl = score(hist); relabel();
        }
        refreshHull();
        cnt.assign(nMax + 1, 0); costSum = 0.0;
        for (unsigned int q = 0; q < n; q++){ cnt[q] = (int)contactsOf(q); costSum += contactPotential(cnt[q]); }
        refining = true;
        refineStartN = n; refineStartKL = kl;
        // contact weight from the typical size of a move's changes (as refineHomogenousBodyASAHybridEx does later in its
        // run): wC = share/(1 - share) x mean |change in D_KL| / mean |change in mean contact potential| over proposals,
        // so the share sets the potential's influence on each move, not its share of the energy's value
        double sumDKL = 0.0, sumDC = 0.0; unsigned long nD = 0;
        auto sample = [&](const Move & mv){
            const int dn = (mv.kind == 1) ? 1 : (mv.kind == 2) ? -1 : 0;
            sumDKL += std::fabs(mv.kl - kl);
            sumDC += std::fabs((costSum + mv.dCost)/(double)(n + dn) - costSum/(double)n); nD++;
        };
        auto renormalise = [&](){
            if (nD > 50 && sumDC > 0) wC = p.refineShare/(1.0 - p.refineShare)*sumDKL/sumDC;
            sumDKL = sumDC = 0.0; nD = 0;
        };
        for (int s = 0; s < 3000; s++) if (propose(0.0, true, m) && m.clusters == 1) sample(m);
        renormalise();
        // starting temperature: median uphill change of refinement moves, accepted at refineAccept
        std::vector<double> up;
        for (int s = 0; s < 4000 && up.size() < 300; s++){
            if (!propose(0.0, true, m) || m.clusters != 1) continue;
            const double d = deltaE(m); if (d > 0) up.push_back(d);
        }
        std::sort(up.begin(), up.end());
        const double Tr0 = up.empty() ? Tend : up[up.size()/2]/std::log(1.0/p.refineAccept), Tr1 = Tr0*p.refineTempDrop;
        const auto rsteps = (unsigned long)std::max(20000.0, p.refineSweeps*(double)n*std::log((double)n));
        if (p.verbose) printf("  REFINE  %lu moves  N %u  T %.3E -> %.3E  contact potential %s, share %.2f  add/remove %.2f  start D_KL %.4E  <cost> %.3f\n",
                              rsteps, n, Tr0, Tr1, p.potential ? "flat 4-9" : "refine (min at 4)", p.refineShare, p.refineAddRemove, kl, costSum/n);
        const unsigned long rep = std::max(1ul, rsteps/10), every = std::max(1ul, rsteps/50);
        const unsigned long rsnap = p.snapshots ? std::max(1ul, rsteps/(p.snapshots/2 + 1)) : 0;
        acc = prop = 0;
        for (unsigned long s = 0; s < rsteps; s++){
            const double T = Tr0*std::pow(Tr1/Tr0, (double)s/(double)rsteps);
            const bool ok = propose(0.0, true, m) && m.clusters == 1;
            bool accepted = false;
            if (ok){
                prop++;
                sample(m);
                const double d = deltaE(m);
                if (d <= 0 || std::exp(-d/T) > uni(gen)){ commit(m); accepted = true; acc++; }
            }
            adaptStep(m, accepted && ok);
            if (s < rsteps/2 && (s+1) % every == 0) renormalise();
            if (rsnap && s % rsnap == 0) recordFrame(2, steps + lowSteps + s, T);
            if (p.verbose && (s+1) % rep == 0){
                printf("  REFINE %3lu%%  T %.3E  N %5u  <cost> %.3f  contacts/particle %5.2f  D_KL %.4E  hull %.2f Vp  accepted %.3f\n",
                       (s+1)*100/rsteps, T, n, costSum/n, 2.0*pairs/n, kl, hullVolume/pData->getVolume(), prop ? (double)acc/prop : 0.0);
                acc = prop = 0;
            }
        }
        best.clear(); for (unsigned int q = 0; q < n; q++) best.push_back({x[q], y[q], z[q]});
    }

    // self-check: incremental histogram and contacts against a full recount of the current state
    long histMismatch = 0, contactMismatch = 0, countMismatchAll = 0;
    {
        const std::vector<unsigned int> incremental = hist; const long incPairs = pairs;
        recomputeHistogram();
        for (size_t b = 0; b < hist.size(); b++) histMismatch += std::labs((long)hist[b] - (long)incremental[b]);
        contactMismatch = std::labs(pairs - incPairs);
        if (refining){
            double cs = 0.0;
            for (unsigned int q = 0; q < n; q++){ const int c = (int)contactsOf(q); histMismatch += 0; if (c != cnt[q]) countMismatchAll++; cs += contactPotential(c); }
            if (std::fabs(cs - costSum) > 1e-6*std::max(1.0, cs)) countMismatchAll++;
        }
        if (p.verbose && (histMismatch || contactMismatch)) printf("  WARNING incremental P(r) differs from a recount by %ld, contacts by %ld\n", histMismatch, contactMismatch);
    }

    // the model: largest cluster of the lowest-energy state
    for (auto & c : cells) c.clear();
    n = 0;
    for (auto & q : best) addParticle(q[0], q[1], q[2]);
    std::vector<unsigned int> keep = largestCluster();
    ParticleGasResult res;
    {
        unsigned int clusters = 0; std::vector<int> seen(n, 0); std::vector<unsigned int> nb, stack;
        for (unsigned int s = 0; s < n; s++){
            if (seen[s]) continue; clusters++; stack.assign(1, s); seen[s] = 1;
            while (!stack.empty()){ unsigned int q = stack.back(); stack.pop_back(); nb.clear(); contactsAt(x[q], y[q], z[q], q, &nb);
                for (unsigned int t : nb) if (!seen[t]){ seen[t] = 1; stack.push_back(t); } }
        }
        res.clusters = clusters;
    }
    std::vector<std::array<float,3>> model;
    for (unsigned int q : keep) model.push_back({x[q], y[q], z[q]});
    for (auto & c : cells) c.clear();
    n = 0;
    for (auto & q : model) addParticle(q[0], q[1], q[2]);
    recomputeHistogram();
    res.kl = score(hist);
    res.positions = model;
    res.startN = N0;
    res.sigma = sigma;
    res.params = p;
    res.dataFile = pData->getFilename();
    res.dataRg = pData->getRg(); res.dmax = pData->getDmax(); res.porodVolume = pData->getVolume();
    res.binWidth = binWidth; res.contactDistance = rc; res.T0 = T0; res.Tend = Tend; res.bins = maxbin;
    res.snapshots = std::move(snaps);
    res.histogramMismatch = histMismatch; res.contactMismatch = contactMismatch; res.countMismatch = countMismatchAll;
    res.refineStartN = refineStartN; res.refineStartKL = refineStartKL; res.contactWeight = wC;
    {   // contact numbers and mean contact potential of the model
        res.contactHistogram.assign(1, 0); double cs = 0.0;
        for (unsigned int q = 0; q < n; q++){ const unsigned int c = contactsOf(q); if (c >= res.contactHistogram.size()) res.contactHistogram.resize(c + 1, 0);
            res.contactHistogram[c]++; cs += contactPotential((int)c); }
        res.contactEnergy = cs/std::max(1u, n);
    }
    res.finalN = (unsigned int)model.size(); res.coolingMoves = steps; res.lowTMoves = lowSteps;
    res.contactsPerParticle = 2.0*pairs/std::max(1u, n);
    res.hullOverPorod = computeHull(model, nullptr, nullptr)/pData->getVolume();
    double cx = 0, cy = 0, cz = 0; for (auto & q : model){ cx += q[0]; cy += q[1]; cz += q[2]; }
    cx /= model.size(); cy /= model.size(); cz /= model.size();
    double rg = 0; for (auto & q : model) rg += (q[0]-cx)*(q[0]-cx) + (q[1]-cy)*(q[1]-cy) + (q[2]-cz)*(q[2]-cz);
    res.rg = std::sqrt(rg/model.size());
    res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (p.verbose) printf("  MODEL  %zu particles  clusters before trimming %u  D_KL %.4E  Rg %.2f A  contacts/particle %.2f  %.1f s\n",
                          model.size(), res.clusters, res.kl, res.rg, res.contactsPerParticle, res.seconds);
    return res;
}

void ParticleGas::writePDB(const ParticleGasResult & r, const std::string & filename, const std::string & remark){
    std::ofstream out(filename);
    char line[160];
    auto rem = [&](const char * key, const std::string & value){
        snprintf(line, sizeof line, "REMARK 265 %33s : %s\n", key, value.c_str()); out << line; };
    auto num = [](double v, const char * fmt){ char b[64]; snprintf(b, sizeof b, fmt, v); return std::string(b); };
    const ParticleGasParams & q = r.params;
    out << "REMARK 265\nREMARK 265  PARTICLE GAS MODEL (off-lattice condensation against P(r))\n";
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
    rem("STARTING PARTICLES", std::to_string(r.startN) + num(q.fraction, " (%.3f x Porod volume / bead volume)"));
    rem("HARD CORE (sigma)", num(r.sigma, "%.4f (Angstroms)"));
    rem("CONTACT DISTANCE", num(r.contactDistance, "%.4f (Angstroms)") + num(q.contactRange, " (%.3f x sigma)"));
    rem("COOLING MOVES", std::to_string(r.coolingMoves) + num(q.sweeps, " (%.1f x N ln N)"));
    rem("LOW-TEMPERATURE MOVES", std::to_string(r.lowTMoves) + num(q.lowTSweeps, " (%.1f x N ln N)"));
    rem("TEMPERATURE START", num(r.T0, "%.6E"));
    rem("TEMPERATURE END", num(r.Tend, "%.6E") + num(q.tempRatio, " (x %.1E)"));
    rem("ATTRACTION", num(q.contactKT, "%.4f kT per contact pair"));
    rem("CLUSTER PENALTY", num(q.bodyKT, "%.2f kT per extra cluster"));
    rem("CLUSTERS TRACKED FROM", num(q.trackFrom, "%.3f of the cooling"));
    rem("CLUSTER MOVES", num(q.clusterMoves, "%.3f of moves"));
    rem("HULL RESTRAINT", num(q.hullRatio, "above %.3f x Porod volume") + num(q.hullKT, ", %.2f kT x N x excess^2"));
    rem("GLOBAL MOVES AT START", num(q.globalShare, "%.3f of moves"));
    rem("ADD/REMOVE", num(q.addRemove, "%.4f of moves") + num(q.balance, " (balance %.2f contacts)"));
    if (q.refineSweeps > 0){
        rem("REFINEMENT MOVES", num(q.refineSweeps, "%.1f x N ln N"));
        rem("REFINE CONTACT POTENTIAL", q.potential ? std::string("flat from 4 to 9 contacts") : std::string("refine contactCost (minimum at 4)"));
        rem("REFINE CONTACT SHARE", num(q.refineShare, "%.3f of the energy against D_KL") + num(r.contactWeight, " (final weight %.4E)"));
        rem("REFINE ADD/REMOVE", num(q.refineAddRemove, "%.3f of moves"));
        rem("REFINE TEMPERATURE", num(q.refineAccept, "start at %.2f uphill acceptance") + num(q.refineTempDrop, ", falls x %.1E"));
    } else rem("REFINEMENT", "off");
    out << "REMARK 265\nREMARK 265  SCORES\n";
    rem("D_KL", num(r.kl, "%.6E"));
    rem("PARTICLES IN MODEL", std::to_string(r.finalN));
    rem("CLUSTERS BEFORE TRIMMING", std::to_string(r.clusters));
    rem("MODEL Rg", num(r.rg, "%.3f (Angstroms)"));
    rem("CONTACTS PER PARTICLE", num(r.contactsPerParticle, "%.3f"));
    if (q.refineSweeps > 0){
        rem("PARTICLES BEFORE REFINEMENT", std::to_string(r.refineStartN));
        rem("D_KL BEFORE REFINEMENT", num(r.refineStartKL, "%.6E"));
    }
    rem("MEAN CONTACT POTENTIAL", num(r.contactEnergy, "%.4f"));
    { std::string h; for (size_t c = 0; c < r.contactHistogram.size(); c++) h += (c ? " " : "") + std::to_string(r.contactHistogram[c]);
      rem("PARTICLES WITH 0,1,2.. CONTACTS", h); }
    rem("HULL / POROD VOLUME", num(r.hullOverPorod, "%.4f"));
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
