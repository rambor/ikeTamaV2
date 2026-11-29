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
// Staged gas modelling (ikeTama --staged).
//
// Stage 1, scanGasFraction: the bead count. D_KL compares the shape of P(r), not its scale, so it only bounds the
// bead count from below: a shape needs a minimum number of beads to be represented (25 bp DNA ~0.5-0.6 x the Porod
// count), compact particles fit equally well from 0.3 x up. Short gas models at fixed fractions of the Porod count
// give D_KL against the fraction; the chosen fraction is the sparsest on the plateau (D_KL within 2x of the best)
// plus one step, and at least 0.6 x (the dry volume is 0.58-0.64 x the Porod volume for DNA, BSA and 30S). Sparse
// models scatter more run to run, but the consensus of many runs matches known structures as well or better.
//
// Stage 2, refineGasModel: low-temperature anneal of a gas model (createModelPseudoGas at the chosen fraction):
//   E = D_KL + wC x <contact potential> + pull x u^2 + hull penalty,  one body enforced (moves that split it rejected)
//   u = (N - N*)/(band N*), N kept within (1 +- band) N*; hull penalty refineHullWeight dKL ((V/(refineHullRatio Vp) - 1)/0.05)^2
//   above the cap (refineHullWeight = 0: none; the contact potential then alone keeps the body free of fringe).
// Every weight is in units of dKL, the mean |change in D_KL| per proposed move (measured during the first half of the
// run, then frozen): wC = share/(1 - share) dKL / mean |change in contact energy|, pull = refinePull x dKL. The
// temperature starts where the median uphill move is accepted at refineAccept and falls by refineTempDrop. The
// lowest-energy state of the second half is the model.
#include "../Anneal.h"
#include "../AnnealTrackers.h"
#include "../HullVolumeCache.h"
#include <unordered_map>
#include <queue>
#include <numeric>
#include <fstream>
#include <sstream>

namespace {
std::string fmt(const char * f, double v){ char b[96]; snprintf(b, sizeof b, f, v); return std::string(b); }
}

float Anneal::scanGasFraction(PointSetModel *pModel, PofRData *pData, unsigned int seeds, float sweeps,
                              std::vector<std::pair<float,double>> & curve, std::string & report){
    const std::vector<float> fractions = {0.3f, 0.4f, 0.5f, 0.6f, 0.8f, 1.0f};
    const float f0 = pgasFraction, s0 = gasSweeps, ar0 = gasAddRemove; const unsigned long seed0 = rngSeed; const bool w0 = pgasWriteFiles;
    pgasWriteFiles = false; gasAddRemove = 0.0f; gasSweeps = sweeps;
    const unsigned long base = seed0 ? seed0 : (unsigned long)std::chrono::high_resolution_clock::now().time_since_epoch().count();
    curve.clear();
    std::ostringstream rep;
    rep << "N SCAN: fraction of Porod count, beads, D_KL (geometric mean of " << seeds << " short gas models, " << sweeps << " x N ln N)\n";
    for (float f : fractions){
        double logSum = 0.0, beads = 0.0;
        for (unsigned int k = 0; k < seeds; k++){
            pgasFraction = f; setRandomSeed(base + 7919*(k+1) + (unsigned long)(f*1000));
            createModelPseudoGas(pModel, pData, "nscan");
            const unsigned int wl = pModel->getStartingWorkingLimit();
            std::vector<unsigned int> idx(pModel->getTotalNumberOfBeadsInUniverse()); pModel->copyStartingModelIntoVector(idx);
            std::vector<unsigned int> bins(maxbin, 0);
            calculateModelPrDistribution(&idx, &bins, wl, pModel->getTotalNumberOfBeadsInUniverse(), pModel);
            logSum += std::log(std::max(1e-300, (double)pData->getScore(bins))); beads += wl;
        }
        curve.push_back({f, std::exp(logSum/seeds)});
        rep << "  " << fmt("%.2f", f) << "  " << fmt("%7.0f", beads/seeds) << "  " << fmt("%.4E", curve.back().second) << "\n";
    }
    pgasFraction = f0; gasSweeps = s0; gasAddRemove = ar0; rngSeed = seed0; pgasWriteFiles = w0;

    double best = 1e300; for (auto & c : curve) best = std::min(best, c.second);
    float fFit = curve.back().first;
    for (auto & c : curve) if (c.second <= 2.0*best){ fFit = c.first; break; }
    float chosen = fFit;                                   // one step up from the sparsest fraction on the plateau
    for (size_t i = 0; i + 1 < curve.size(); i++) if (curve[i].first == fFit){ chosen = curve[i+1].first; break; }
    chosen = std::max(0.6f, std::min(chosen, 1.0f));
    rep << "  plateau D_KL " << fmt("%.4E", best) << "; sparsest fraction within 2x: " << fmt("%.2f", fFit)
        << "; chosen (one step up, at least 0.60): " << fmt("%.2f", chosen);
    if (fFit >= curve.back().first) rep << "\n  WARNING the fit still improves at 1.0 x Porod count: the Porod volume may be underestimated";
    report = rep.str();
    std::cout << report << std::endl;
    return chosen;
}

bool Anneal::refineGasModel(PointSetModel *pModel, PofRData *pData, std::string name, const std::string & headerExtra){
    std::cout << " --------------------------------------------------- " << std::endl;
    std::cout << "        LOW-TEMPERATURE REFINEMENT OF THE GAS MODEL  " << std::endl;
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    dmModel = pModel; dmData = pData;     // direct mode (bins not stored): also when no gas stage ran before
    maxbin = pModel->populateBins(pData);
    unsigned short int * pBin = pModel->getPointerToBins();
    maxbin += 1;
    totalBins = pData->getShannonBins();
    maxbin = (maxbin > totalBins) ? maxbin : totalBins;
    pData->setScoringFunction(maxbin);
    std::vector<unsigned int> binCount(maxbin), binCountBackUp(maxbin);

    const unsigned int total = pModel->getTotalNumberOfBeadsInUniverse();
    const unsigned int noNeighbor = pModel->getNeighborLimit();
    const unsigned int * nbr = pModel->getDirectPointerToNeighborhood();
    const unsigned int K = pModel->getSizeOfNeighborhood();
    std::mt19937 gen(seedForRun(101));

    std::vector<unsigned int> bead_indices(total);
    pModel->copyStartingModelIntoVector(bead_indices);
    unsigned int workingLimit = pModel->getStartingWorkingLimit();
    std::sort(bead_indices.begin(), bead_indices.begin() + workingLimit);
    std::sort(bead_indices.begin() + workingLimit, bead_indices.end());
    const unsigned int target = workingLimit;
    const auto nLo = (unsigned int)std::floor((1.0 - refineBand)*target), nHi = (unsigned int)std::ceil((1.0 + refineBand)*target);

    char flags[] = "qhull FA";
    ContactTracker occ(nbr, K, noNeighbor, total);
    if (refinePotential == 1) occ.useFlatPotential();
    occ.reset(bead_indices.begin(), workingLimit);
    SortedSelection sel(bead_indices, workingLimit, total);
    HullVolumeCache hull(pModel, flags, bead_indices, workingLimit);
    EulerTour tour(bead_indices.begin(), workingLimit, pModel);
    if (tour.getNumberOfComponents() != 1){
        logger("REFINE", "starting model is not one body: skipped");
        return false;
    }
    calculateModelPrDistribution(&bead_indices, &binCount, workingLimit, total, pModel);
    binCountBackUp = binCount;
    double kl = pData->getScore(binCount), volume = hull.currentVolume(), ec = occ.energy();
    const double startKL = kl, startEc = ec; const unsigned int startN = workingLimit;
    const double hullCap = refineHullRatio*pData->getVolume();

    double dKL = 0, wC = 0, sumDKL = 0, sumDE = 0; unsigned long nD = 0;
    auto energyOf = [&](double k, double e, double v, unsigned int n){
        const double u = ((double)n - (double)target)/(refineBand*target);
        const double x = std::max(0.0, v/hullCap - 1.0)/0.05;
        return k + wC*e + refinePull*dKL*u*u + refineHullWeight*dKL*x*x;
    };

    struct Trial { int kind = 0; unsigned int out = 0, in = 0; double kl = 0, volume = 0, ec = 0; unsigned int c = 0; };
    Trial t;
    auto candidate = [&](unsigned int exclude) -> unsigned int {
        std::uniform_int_distribution<unsigned int> anyBead(0, workingLimit - 1);
        for (int tries = 0; tries < 1000; tries++){
            const unsigned int x = getUseableNeighborWeighted(occ, pModel, bead_indices[anyBead(gen)], gen);
            if (x != noNeighbor && x != exclude) return x;
        }
        return noNeighbor;
    };
    // a trial changes the bins, selection, hull, tour and contact tracker; undo() restores them
    auto propose = [&]() -> bool {
        std::uniform_int_distribution<unsigned int> anyBead(0, workingLimit - 1);
        t.kind = 0;
        if (uni(gen) < refineAddRemove){
            if (workingLimit <= nLo) t.kind = 1; else if (workingLimit >= nHi) t.kind = 2; else t.kind = uni(gen) < 0.5 ? 1 : 2;
        }
        if (t.kind == 1){
            t.in = candidate(noNeighbor); if (t.in == noNeighbor) return false;
            sel.add(t.in); addToPr(t.in, bead_indices, workingLimit, pBin, total, binCount);
            t.volume = hull.afterAdd(t.in, bead_indices, workingLimit);
            t.c = tour.addNode(t.in, pModel);
            occ.add(t.in);
        } else if (t.kind == 2){
            const unsigned int r = anyBead(gen); t.out = bead_indices[r];
            removeFromPr(t.out, bead_indices, workingLimit, pBin, total, binCount); sel.removeAt(r);
            t.volume = hull.afterRemove(t.out, bead_indices, workingLimit);
            t.c = tour.removeNode(t.out);
            occ.remove(t.out);
        } else {
            t.out = bead_indices[anyBead(gen)];
            t.in = candidate(t.out); if (t.in == noNeighbor) return false;
            const unsigned int position = sel.find(t.out);
            removeFromPr(t.out, bead_indices, workingLimit, pBin, total, binCount);
            sel.swapAt(position, t.in);
            addToPr(t.in, bead_indices, workingLimit, pBin, total, binCount);
            t.volume = hull.afterSwap(t.out, t.in, bead_indices, workingLimit);
            tour.removeNode(t.out); t.c = tour.addNode(t.in, pModel);
            occ.remove(t.out); occ.add(t.in);
        }
        t.kl = pData->getScore(binCount);
        t.ec = occ.energy();
        return true;
    };
    auto undo = [&](){
        binCount = binCountBackUp;
        hull.reject();
        if (t.kind == 1){ occ.remove(t.in); sel.undoAdd(t.in); tour.removeNode(t.in); return; }
        if (t.kind == 2){ occ.add(t.out); sel.undoRemove(); tour.addNode(t.out, pModel); return; }
        occ.remove(t.in); occ.add(t.out);
        sel.undoSwap(t.out, t.in);
        tour.removeNode(t.in); tour.addNode(t.out, pModel);
    };
    auto commit = [&](){ hull.accept(); binCountBackUp = binCount; kl = t.kl; volume = t.volume; ec = t.ec; };
    auto sample = [&](){ sumDKL += std::fabs(t.kl - kl); sumDE += std::fabs(t.ec - ec); nD++; };
    auto renormalise = [&](){
        if (nD > 50 && sumDE > 0){ dKL = sumDKL/nD; wC = refineShare/(1.0 - refineShare)*dKL/(sumDE/nD); }
        sumDKL = sumDE = 0.0; nD = 0;
    };

    // weights, then the starting temperature
    for (int s = 0; s < 3000; s++){ if (!propose()) continue; if (t.c == 1) sample(); undo(); }
    renormalise();
    double energy = energyOf(kl, ec, volume, workingLimit);
    std::vector<double> uphill;
    for (int s = 0; s < 3000 && uphill.size() < 300; s++){
        if (!propose()) continue;
        if (t.c == 1){ const double e = energyOf(t.kl, t.ec, t.volume, workingLimit); if (e > energy) uphill.push_back(e - energy); }
        undo();
    }
    std::sort(uphill.begin(), uphill.end());
    const double T0 = uphill.empty() ? 1e-3*kl : uphill[uphill.size()/2]/std::log(1.0/refineAccept), T1 = T0*refineTempDrop;
    const auto steps = (unsigned long)std::max(20000.0, refineSweeps*(double)workingLimit*std::log((double)workingLimit));
    logger("REFINE BEADS", formatNumber(workingLimit) + " (kept within " + formatNumber(nLo) + " to " + formatNumber(nHi) + ")");
    logger("REFINE MOVES", formatNumber((unsigned int)steps));
    logger("CONTACT POTENTIAL", refinePotential ? "flat from 4 to 9 contacts" : "refine contactCost (minimum at 4)");
    printf("  START  D_KL %.4E  <contact cost> %.3f  hull %.2f Vp  T %.3E -> %.3E\n", kl, ec, volume/pData->getVolume(), T0, T1);

    std::vector<unsigned int> lowest(bead_indices.begin(), bead_indices.begin() + workingLimit);
    double lowestE = 1e300; unsigned long accepted = 0, tried = 0;
    const unsigned long report = std::max(1ul, steps/10), every = std::max(1ul, steps/50);
    for (unsigned long s = 0; s < steps; s++){
        const double T = T0*std::pow(T1/T0, (double)s/(double)steps);
        if (!propose()) continue;
        if (t.c != 1){ undo(); continue; }                // one body: a move that splits it is never accepted
        tried++;
        if (s < steps/2) sample();
        energy = energyOf(kl, ec, volume, workingLimit);
        const double e = energyOf(t.kl, t.ec, t.volume, workingLimit);
        if (e <= energy || std::exp((energy - e)/T) > uni(gen)){ commit(); accepted++; energy = e; }
        else undo();
        if (s < steps/2 && (s+1) % every == 0) renormalise();
        if (s >= steps/2 && energy < lowestE){ lowestE = energy; lowest.assign(bead_indices.begin(), bead_indices.begin() + workingLimit); }
        if ((s+1) % report == 0){
            const auto & h = occ.histogram(); unsigned int low = h[0] + h[1] + h[2];
            printf("  REFINE %3lu%%  T %.3E  N %5u  D_KL %.4E  <cost> %.3f  <3 contacts %4.1f%%  hull %.2f Vp  accepted %.3f\n",
                   (s+1)*100/steps, T, workingLimit, kl, ec, 100.0*low/workingLimit, volume/pData->getVolume(),
                   tried ? (double)accepted/tried : 0.0);
            accepted = tried = 0;
        }
    }

    // the model
    const unsigned int wl = (unsigned int)lowest.size();
    std::vector<unsigned int> model(total);
    { std::vector<uint8_t> in(total, 0); for (auto x : lowest) in[x] = 1;
      std::copy(lowest.begin(), lowest.end(), model.begin()); unsigned int k = wl;
      for (unsigned int i = 0; i < total; i++) if (!in[i]) model[k++] = i; }
    std::vector<unsigned int> bins(maxbin, 0);
    calculateModelPrDistribution(&model, &bins, wl, total, pModel);
    const double finalKL = pData->getScore(bins);
    ContactTracker fin(nbr, K, noNeighbor, total); if (refinePotential == 1) fin.useFlatPotential();
    fin.reset(model.begin(), wl);
    const double finalVolume = calculateCVXHULLVolume(flags, &model, wl, pModel);
    EulerTour finalTour(model.begin(), wl, pModel);
    pModel->setStartingSet(model); pModel->setStartingWorkingLimit(wl);

    std::string file = name;
    pModel->writeModelToFile(wl, model, file, (unsigned int)steps);
    // parameters and scores in the header
    std::ostringstream hdr;
    auto rem = [&](const std::string & k, const std::string & v){ char b[200]; snprintf(b, sizeof b, "REMARK 265 %33s : %s\n", k.c_str(), v.c_str()); hdr << b; };
    hdr << "REMARK 265\nREMARK 265  STAGED GAS MODEL (ikeTama --staged): gas model, then low-temperature refinement\n";
    std::istringstream ex(headerExtra); std::string line; while (std::getline(ex, line)) hdr << "REMARK 265  " << line << "\n";
    hdr << "REMARK 265\n";
    rem("P(r) FILE", pData->getFilename());
    rem("POROD VOLUME", fmt("%.0f (Angstroms^3)", pData->getVolume()));
    rem("REAL Rg", fmt("%.3f (Angstroms)", pData->getRg()));
    rem("SEED", std::to_string(rngSeed));
    rem("GAS MODEL FRACTION", fmt("%.3f x Porod count", pgasFraction));
    rem("REFINE MOVES", std::to_string(steps) + fmt(" (%.1f x N ln N)", refineSweeps));
    rem("CONTACT POTENTIAL", refinePotential ? "flat from 4 to 9 contacts" : "refine contactCost (minimum at 4)");
    rem("CONTACT SHARE", fmt("%.3f of a typical move's change", refineShare) + fmt(" (weight %.4E)", wC));
    rem("BEAD BAND", fmt("+- %.3f", refineBand) + fmt(" of the target, pull %.2f dKL at the edge", refinePull));
    rem("ADD/REMOVE", fmt("%.3f of moves", refineAddRemove));
    rem("TEMPERATURE", fmt("%.4E", T0) + fmt(" -> %.4E", T1));
    rem("HULL RESTRAINT", refineHullWeight > 0 ? fmt("above %.2f x Porod volume", refineHullRatio) + fmt(", weight %.1f", refineHullWeight) : std::string("off"));
    hdr << "REMARK 265\n";
    rem("BEADS (GAS MODEL -> REFINED)", std::to_string(startN) + " -> " + std::to_string(wl));
    rem("D_KL (GAS MODEL -> REFINED)", fmt("%.4E", startKL) + fmt(" -> %.4E", finalKL));
    rem("CONTACT COST (GAS -> REFINED)", fmt("%.4f", startEc) + fmt(" -> %.4f", fin.energy()));
    { std::string hs; const auto & h = fin.histogram(); for (unsigned int c = 0; c < 13; c++) hs += (c ? " " : "") + std::to_string(h[c]);
      rem("BEADS WITH 0..12 CONTACTS", hs); }
    rem("HULL / POROD VOLUME", fmt("%.4f", finalVolume/pData->getVolume()));
    rem("BODIES", std::to_string(finalTour.getNumberOfComponents()));
    { std::ifstream in(file); std::stringstream body; body << in.rdbuf(); in.close();
      std::ofstream out(file); out << hdr.str() << body.str(); }
    lastStagedFile = file; lastStagedKL = finalKL;
    printf("  REFINED  N %u -> %u  D_KL %.4E -> %.4E  <cost> %.3f -> %.3f  hull %.2f Vp  wrote %s\n",
           startN, wl, startKL, finalKL, startEc, fin.energy(), finalVolume/pData->getVolume(), file.c_str());
    return finalTour.getNumberOfComponents() == 1;
}

unsigned int Anneal::seedLatticeFromPositions(PointSetModel *pModel, const std::vector<std::array<float,3>> & positions, unsigned int target){
    const unsigned int total = pModel->getTotalNumberOfBeadsInUniverse();
    const unsigned int K = pModel->getSizeOfNeighborhood(), noNeighbor = pModel->getNeighborLimit();
    const unsigned int * nbr = pModel->getDirectPointerToNeighborhood();
    target = std::min(target, total);

    // distance from each lattice point to the nearest atom (grid of atoms, cell = 2 x the largest atom spacing)
    float cell = 4.0f*pModel->getBeadRadius();
    if (positions.size() > 1){
        double mn = 1e30; for (size_t i = 1; i < std::min<size_t>(positions.size(), 200); i++){
            const auto & a = positions[0], & b = positions[i];
            mn = std::min(mn, (double)std::sqrt((a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1]) + (a[2]-b[2])*(a[2]-b[2]))); }
        cell = std::max(cell, (float)(2.0*mn));
    }
    std::unordered_map<long long, std::vector<unsigned int>> grid;
    auto key = [&](int a, int b, int c){ return ((long long)(a + 4096) << 26) | ((long long)(b + 4096) << 13) | (long long)(c + 4096); };
    for (unsigned int i = 0; i < positions.size(); i++)
        grid[key((int)std::floor(positions[i][0]/cell), (int)std::floor(positions[i][1]/cell), (int)std::floor(positions[i][2]/cell))].push_back(i);
    std::vector<float> dist(total, 1e30f);
    for (unsigned int b = 0; b < total; b++){
        const vector3 & v = pModel->getBead(b)->getVec();
        const int cx = (int)std::floor(v.x/cell), cy = (int)std::floor(v.y/cell), cz = (int)std::floor(v.z/cell);
        float best = 1e30f;
        for (int a = cx-1; a <= cx+1; a++) for (int q = cy-1; q <= cy+1; q++) for (int r = cz-1; r <= cz+1; r++){
            auto it = grid.find(key(a, q, r)); if (it == grid.end()) continue;
            for (unsigned int i : it->second){
                const float dx = v.x - positions[i][0], dy = v.y - positions[i][1], dz = v.z - positions[i][2];
                best = std::min(best, dx*dx + dy*dy + dz*dz);
            }
        }
        dist[b] = best;
    }
    std::vector<unsigned int> order(total); std::iota(order.begin(), order.end(), 0u);
    std::partial_sort(order.begin(), order.begin() + target, order.end(), [&](unsigned int a, unsigned int b){ return dist[a] < dist[b]; });
    std::vector<uint8_t> in(total, 0);
    for (unsigned int i = 0; i < target; i++) in[order[i]] = 1;

    // one body: keep the largest piece, then add the free neighbours nearest to the atoms until the target is reached
    std::vector<int> comp(total, -1); std::vector<unsigned int> sizes; int largest = -1;
    for (unsigned int i = 0; i < target; i++){
        const unsigned int s0 = order[i]; if (comp[s0] >= 0) continue;
        const int id = (int)sizes.size(); sizes.push_back(0);
        std::vector<unsigned int> stack{s0}; comp[s0] = id;
        while (!stack.empty()){
            const unsigned int b = stack.back(); stack.pop_back(); sizes[id]++;
            for (unsigned int k = 0; k < K; k++){ const unsigned int nb = nbr[(size_t)b*K + k]; if (nb == noNeighbor) break;
                if (in[nb] && comp[nb] < 0){ comp[nb] = id; stack.push_back(nb); } }
        }
        if (largest < 0 || sizes[id] > sizes[largest]) largest = id;
    }
    std::vector<unsigned int> body;
    for (unsigned int i = 0; i < target; i++) if (comp[order[i]] == largest) body.push_back(order[i]); else in[order[i]] = 0;
    using Item = std::pair<float, unsigned int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> frontier;
    auto pushNeighbours = [&](unsigned int b){ for (unsigned int k = 0; k < K; k++){ const unsigned int nb = nbr[(size_t)b*K + k];
        if (nb == noNeighbor) break; if (!in[nb]) frontier.push({dist[nb], nb}); } };
    for (unsigned int b : body) pushNeighbours(b);
    while (body.size() < target && !frontier.empty()){
        const unsigned int b = frontier.top().second; frontier.pop();
        if (in[b]) continue;
        in[b] = 1; body.push_back(b); pushNeighbours(b);
    }
    std::vector<unsigned int> indices(body);
    indices.reserve(total);
    for (unsigned int b = 0; b < total; b++) if (!in[b]) indices.push_back(b);
    pModel->setStartingSet(indices);
    pModel->setStartingWorkingLimit((unsigned int)body.size());
    pModel->setBeadAverageAndStdev((unsigned int)body.size(), body.size()*0.2f);
    logger("LATTICE SEED", formatNumber((unsigned int)body.size()) + " beads from " + formatNumber((unsigned int)positions.size()) +
           " atoms (largest piece " + formatNumber(largest >= 0 ? sizes[largest] : 0u) + ")");
    return (unsigned int)body.size();
}
