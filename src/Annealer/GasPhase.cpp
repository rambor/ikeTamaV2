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
//
// Gas-phase initial model (ikeTama --gas), an alternative to createInitialModelCVXHull that samples the landscape
// before settling in:
//
//   1. GAS: N0 beads (from the Porod volume, as the CVX search) scattered over the universe. Energy
//          E = D_KL(P(r)) + mu V_hull / N     (no connectivity, no contacts)
//      Moves: relocation of a bead to a free lattice point anywhere inside the current convex hull (global), with a
//      small share of moves next to an occupied bead (lets the hull grow where the data want it). The number of beads is
//      fixed by default (gasAddRemove = 0): D_KL alone favours fewer beads, and with additions and removals N drifts to
//      the lower bound (BSA_b: 810 -> ~565 beads, worse models after refinement); with gasAddRemove > 0 beads are added
//      or removed at that rate within [lowerN, upperN]. Temperature falls geometrically by 10^3 over
//      gasSweeps x N ln N moves, so the length follows the number of beads, not the size of the universe. The state
//      of lowest energy is kept, connected or not.
//   2. LOW-TEMPERATURE ANNEAL: from that state, beads move next to occupied beads (local moves) while the
//      connectivity weight is ramped from 0, until the gas has condensed into one body; the temperature is held at the
//      acceptance rate of the ASA (updateASAConstantTemp, as the CVX search), which also sets the starting
//      temperature of refineHomogenousBodyASAHybridEx. The lowest-energy connected state is the initial model.
//      If no connected state is reached, the largest body is kept and regrown to the same number of beads.
//
// mu is set so that the hull term is gasHullShare of the energy and renormalised as D_KL falls (as the CVX search).
#include "../Anneal.h"
#include "../HullVolumeCache.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
// largest connected body of the occupied points (12-neighbour lattice), as lattice indices
std::vector<unsigned int> largestBody(const std::vector<unsigned int> & beads, unsigned int wl, PointSetModel * pModel, const ContactTracker & occ){
    const unsigned int * nbr = pModel->getDirectPointerToNeighborhood();
    const unsigned int K = pModel->getSizeOfNeighborhood(), limit = pModel->getNeighborLimit();
    std::vector<uint8_t> seen(pModel->getTotalNumberOfBeadsInUniverse(), 0);
    std::vector<unsigned int> best, cur;
    for (unsigned int b = 0; b < wl; b++){
        const unsigned int s = beads[b]; if (seen[s]) continue;
        cur.clear(); std::queue<unsigned int> q; q.push(s); seen[s] = 1;
        while (!q.empty()){
            const unsigned int i = q.front(); q.pop(); cur.push_back(i);
            for (unsigned int k = 0; k < K; k++){
                const unsigned int j = nbr[(size_t)K*i + k];
                if (j == limit) break;
                if (j > limit || seen[j] || !occ.occupied(j)) continue;
                seen[j] = 1; q.push(j);
            }
        }
        if (cur.size() > best.size()) best.swap(cur);
    }
    std::sort(best.begin(), best.end());
    return best;
}
}

bool Anneal::createInitialModelGasPhase(PointSetModel *pModel, PofRData *pData, std::string name) {
    std::cout << " --------------------------------------------------- " << std::endl;
    std::cout << "               GAS PHASE INITIAL MODEL                " << std::endl;
    std::uniform_real_distribution<float> distribution(0.0,1.0);
    contactCutOff = interconnectivityCutOff;
    maxbin = pModel->populateBins(pData);
    dmModel = pModel; dmData = pData;                  // direct mode (bins not stored)
    unsigned short int * pBin = pModel->getPointerToBins();
    maxbin += 1;
    totalBins = pData->getShannonBins();
    maxbin = (maxbin > totalBins) ? maxbin : totalBins;
    pData->setScoringFunction(maxbin);
    std::vector<unsigned int> binCount(maxbin), binCountBackUp(maxbin);

    const unsigned int totalBeadsInSphere = pModel->getTotalNumberOfBeadsInUniverse();
    const unsigned int noNeighbor = pModel->getNeighborLimit();
    std::vector<unsigned int> bead_indices(totalBeadsInSphere), best_indices;
    for (unsigned int i = 0; i < totalBeadsInSphere; i++) bead_indices[i] = i;
    std::mt19937 gen(seedForRun(0));

    // number of beads: as createInitialModelCVXHull (Porod volume, beads of radius r sqrt(7)/2)
    lowerV = (unsigned int)(pData->getVolume() - pData->getVolume()*0.39);
    upperV = (unsigned int)(pData->getVolume() + pData->getVolume()*0.05);
    const float radius_larger = pModel->getBeadRadius()*std::sqrt(7.0f)/2.0f;
    const double vBead = 4.0/3.0*M_PI*radius_larger*radius_larger*radius_larger;
    const auto lowerN = (unsigned int)std::round(lowerV/vBead), upperN = (unsigned int)std::round(upperV/vBead);
    if (pData->getVolume() <= 0 || upperN < 4 || upperN > totalBeadsInSphere){
        std::ostringstream msg;
        msg << "\n  ERROR createInitialModelGasPhase: cannot size the initial model from the P(r) file " << pData->getFilename()
            << "\n        VOLUME : " << pData->getVolume() << " A^3 gives " << upperN << " beads of radius " << pModel->getBeadRadius()
            << " (need 4 to " << totalBeadsInSphere << ").\n        Set a Porod volume (VOLUME) in the P(r) file.";
        throw std::invalid_argument(msg.str());
    }
    unsigned int workingLimit = upperN;
    std::shuffle(bead_indices.begin(), bead_indices.end(), gen);      // the gas: random points of the universe
    std::sort(bead_indices.begin(), bead_indices.begin() + workingLimit);

    char flags[] = "qhull FA";
    ContactTracker occ(pModel->getDirectPointerToNeighborhood(), pModel->getSizeOfNeighborhood(), noNeighbor, totalBeadsInSphere);
    occ.reset(bead_indices.begin(), workingLimit);
    SortedSelection selection(bead_indices, workingLimit, totalBeadsInSphere);
    auto hull = std::make_unique<HullVolumeCache>(pModel, flags, bead_indices, workingLimit);

    calculateModelPrDistribution(&bead_indices, &binCount, workingLimit, totalBeadsInSphere, pModel);
    std::copy(binCount.begin(), binCount.end(), binCountBackUp.begin());
    double kl = pData->getScore(binCount), volume = hull->currentVolume();
    const double share = gasHullShare;
    double mu = kl*share/((1.0 - share)*volume/workingLimit);
    auto energyOf = [&](double k, double v, unsigned int n){ return k + mu*v/(double)n; };
    double energy = energyOf(kl, volume, workingLimit);

    logger("GAS BEADS", formatNumber(workingLimit) + " (" + formatNumber(lowerN) + " to " + formatNumber(upperN) + ")");
    logger("UNIVERSE", formatNumber(totalBeadsInSphere));
    logger("STARTING D_KL", formatNumber((float)kl, 5));
    logger("STARTING HULL", formatNumber((float)volume, 0));

    // a free lattice point: inside the current hull (global), or with probability gasLocal next to an occupied bead
    auto candidate = [&](unsigned int exclude, bool local = false) -> unsigned int {
        if (!local && distribution(gen) >= gasLocal){
            std::uniform_int_distribution<unsigned int> anyPoint(0, totalBeadsInSphere - 1);
            for (int t = 0; t < 400; t++){
                const unsigned int x = anyPoint(gen);
                if (x != exclude && !occ.occupied(x) && hull->contains(x)) return x;
            }
        }
        std::uniform_int_distribution<unsigned int> anyBead(0, workingLimit - 1);
        for (int t = 0; t < 1000; t++){
            const unsigned int x = getUseableNeighborWeighted(occ, pModel, bead_indices[anyBead(gen)], gen);
            if (x != noNeighbor && x != exclude) return x;
        }
        return noNeighbor;
    };

    // one trial move; returns the energy after it (state already changed) or NAN if no move was possible.
    // kind: 0 relocate, 1 add, 2 remove.  undo() restores the state before the move.
    struct Trial { int kind = -1; unsigned int out = 0, in = 0, position = 0; double kl = 0, volume = 0; };
    Trial t;
    auto propose = [&](int kind) -> double {
        t = Trial(); t.kind = kind;
        std::uniform_int_distribution<unsigned int> anyBead(0, workingLimit - 1);
        if (kind == 1){
            // a new bead goes next to an occupied bead (a bead dropped anywhere in the hull almost always raises D_KL)
            t.in = candidate(noNeighbor, true); if (t.in == noNeighbor) return NAN;
            selection.add(t.in);
            addToPr(t.in, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
            t.volume = hull->afterAdd(t.in, bead_indices, workingLimit);
        } else if (kind == 2){
            const unsigned int r = anyBead(gen); t.out = bead_indices[r];
            removeFromPr(t.out, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
            selection.removeAt(r);
            t.volume = hull->afterRemove(t.out, bead_indices, workingLimit);
        } else {
            t.out = bead_indices[anyBead(gen)];
            t.in = candidate(t.out); if (t.in == noNeighbor) return NAN;
            t.position = selection.find(t.out);
            removeFromPr(t.out, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
            selection.swapAt(t.position, t.in);
            addToPr(t.in, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
            t.volume = hull->afterSwap(t.out, t.in, bead_indices, workingLimit);
        }
        t.kl = pData->getScore(binCount);
        return energyOf(t.kl, t.volume, workingLimit);
    };
    auto undo = [&](){
        if (t.kind == 1) selection.undoAdd(t.in);
        else if (t.kind == 2) selection.undoRemove();
        else selection.undoSwap(t.out, t.in);
        std::copy(binCountBackUp.begin(), binCountBackUp.end(), binCount.begin());
        hull->reject();
    };
    auto commit = [&](double e){
        if (t.kind == 1) occ.add(t.in);
        else if (t.kind == 2) occ.remove(t.out);
        else { occ.remove(t.out); occ.add(t.in); }
        hull->accept();
        std::copy(binCount.begin(), binCount.end(), binCountBackUp.begin());
        kl = t.kl; volume = t.volume; energy = e;
    };
    auto pickKind = [&]() -> int {
        if (distribution(gen) >= gasAddRemove) return 0;
        if (workingLimit < lowerN) return 1;
        if (workingLimit >= upperN) return 2;
        return distribution(gen) < 0.5 ? 1 : 2;
    };

    // starting temperature: median uphill change of 200 trial moves = acceptance 1/2
    std::vector<double> uphill;
    for (int s = 0; s < 400 && uphill.size() < 200; s++){
        const double e = propose(pickKind()); if (std::isnan(e)) continue;
        if (e > energy) uphill.push_back(e - energy);
        undo();
    }
    std::sort(uphill.begin(), uphill.end());
    const double T0 = uphill.empty() ? 1e-3*energy : uphill[uphill.size()/2]/std::log(2.0);
    const double Tend = T0*1e-3;

    const double nlogn = (double)workingLimit*std::log((double)workingLimit);
    const auto steps = (unsigned long)std::max(20000.0, gasSweeps*nlogn);
    logger("GAS STEPS", formatNumber((unsigned int)steps) + " (" + formatNumber(gasSweeps, 0) + " x N ln N)");
    printf("  GAS TEMPERATURE %.4E -> %.4E\n", T0, Tend);

    double bestEnergy = energy, bestKL = kl, bestV = volume; unsigned int bestWL = workingLimit;
    best_indices.assign(bead_indices.begin(), bead_indices.begin() + workingLimit);
    unsigned long accepted = 0;
    const unsigned long report = std::max(1ul, steps/20), renorm = std::max(1ul, steps/100);
    for (unsigned long s = 0; s < steps; s++){
        const double T = T0*std::pow(Tend/T0, (double)s/(double)steps);
        const double e = propose(pickKind());
        if (std::isnan(e)) continue;
        if (e <= energy || std::exp((energy - e)/T) > distribution(gen)){ commit(e); accepted++; }
        else undo();
        if (energy < bestEnergy){
            bestEnergy = energy; bestKL = kl; bestV = volume; bestWL = workingLimit;
            best_indices.assign(bead_indices.begin(), bead_indices.begin() + workingLimit);
        }
        if ((s+1) % renorm == 0){                      // keep the hull term at its share of the energy as D_KL falls
            mu = kl*share/((1.0 - share)*volume/workingLimit);
            energy = energyOf(kl, volume, workingLimit);
            bestEnergy = energyOf(bestKL, bestV, bestWL);  // the best state judged with the same mu
            if (energy < bestEnergy){ bestEnergy = energy; bestKL = kl; bestV = volume; bestWL = workingLimit;
                best_indices.assign(bead_indices.begin(), bead_indices.begin() + workingLimit); }
        }
        if ((s+1) % report == 0){
            printf("  GAS %3lu%%  T %.3E  N %5u  D_KL %.4E  HULL %9.0f  E %.4E  ACCEPTED %.3f\n",
                   (s+1)*100/steps, T, workingLimit, kl, volume, energy, (double)accepted/(double)report);
            accepted = 0;
        }
    }
    logger("HULL VOLUMES COMPUTED", formatNumber(hull->recomputed));
    logger("HULL VOLUMES REUSED", formatNumber(hull->reused));

    // ------------------------------------------------------------------ low-temperature anneal: condense into one body
    // restore the best gas state
    std::vector<unsigned int> rest; rest.reserve(totalBeadsInSphere);
    { std::vector<uint8_t> in(totalBeadsInSphere, 0); for (unsigned int i = 0; i < bestWL; i++) in[best_indices[i]] = 1;
      for (unsigned int i = 0; i < totalBeadsInSphere; i++) if (!in[i]) rest.push_back(i); }
    std::copy(best_indices.begin(), best_indices.end(), bead_indices.begin());
    std::copy(rest.begin(), rest.end(), bead_indices.begin() + bestWL);
    workingLimit = bestWL;
    occ.reset(bead_indices.begin(), workingLimit);
    SortedSelection selection2(bead_indices, workingLimit, totalBeadsInSphere);
    hull = std::make_unique<HullVolumeCache>(pModel, flags, bead_indices, workingLimit);
    calculateModelPrDistribution(&bead_indices, &binCount, workingLimit, totalBeadsInSphere, pModel);
    std::copy(binCount.begin(), binCount.end(), binCountBackUp.begin());
    kl = pData->getScore(binCount); volume = hull->currentVolume();
    mu = kl*share/((1.0 - share)*volume/workingLimit);

    EulerTour tour(bead_indices.begin(), workingLimit, pModel);
    unsigned int components = tour.getNumberOfComponents();
    const unsigned int gasComponents = components;
    printf("  GAS LOWEST D_KL %.4E  HULL %.0f  BEADS %u\n", kl, volume, workingLimit);
    logger("GAS BODIES", formatNumber(components));

    const auto condenseSteps = (unsigned long)std::max(20000.0, gasCondenseSweeps*nlogn);
    // each extra body costs bodyKT x kT: the penalty is ramped from 0 to 50 kT over the first 60% at a fixed low
    // temperature (10 x the end of the gas phase), then held while the temperature is set by the ASA acceptance rate
    // (updateASAConstantTemp), which gives the starting temperature of the refinement. Splitting the body costs 50 kT
    // at any temperature, so the condensed body stays one body.
    const unsigned long rampSteps = (unsigned long)(0.6*condenseSteps);
    double bodyKT = 0.0;
    double lowTemp = 10.0*Tend, invT = 1.0/lowTemp;
    auto energyC = [&](double k, double v, unsigned int n, unsigned int c){ return k + mu*v/(double)n + bodyKT*lowTemp*(double)(c - 1); };
    energy = energyC(kl, volume, workingLimit, components);
    float acceptRate = 0.5f; const float inv500 = 1.0f/500.0f, inv500slash499 = 499.0f/500.0f;

    std::vector<unsigned int> lowest; unsigned int lowestWL = 0; double lowestEnergy = 0; bool haveConnected = false;
    if (components == 1){ lowest.assign(bead_indices.begin(), bead_indices.begin() + workingLimit); lowestWL = workingLimit; lowestEnergy = kl + mu*volume/workingLimit; haveConnected = true; }
    const unsigned long reportC = std::max(1ul, condenseSteps/10);
    for (unsigned long s = 0; s < condenseSteps; s++){
        bodyKT = 50.0*std::min(1.0, (double)s/(double)rampSteps);
        std::uniform_int_distribution<unsigned int> anyBead(0, workingLimit - 1);
        // the bead to move: beads with few occupied neighbours (dust) are picked first
        unsigned int out = bead_indices[anyBead(gen)];
        for (int tries = 0; tries < 8 && distribution(gen) < (float)occ.contacts(out)/12.0f; tries++) out = bead_indices[anyBead(gen)];
        unsigned int in = noNeighbor;
        for (int tries = 0; tries < 1000 && (in == noNeighbor || in == out); tries++)
            in = getUseableNeighborWeighted(occ, pModel, bead_indices[anyBead(gen)], gen);
        if (in == noNeighbor || in == out) continue;
        const unsigned int position = selection2.find(out);
        removeFromPr(out, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
        selection2.swapAt(position, in);
        addToPr(in, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
        const double testKL = pData->getScore(binCount);
        const double testV = hull->afterSwap(out, in, bead_indices, workingLimit);
        tour.removeNode(out);
        const unsigned int testC = tour.addNode(in, pModel);
        const double e = energyC(testKL, testV, workingLimit, testC);
        if (e <= energy || std::exp((energy - e)*invT) > distribution(gen)){
            occ.remove(out); occ.add(in); hull->accept();
            std::copy(binCount.begin(), binCount.end(), binCountBackUp.begin());
            kl = testKL; volume = testV; components = testC; energy = e;
            acceptRate = inv500slash499*acceptRate + inv500;
        } else {
            selection2.undoSwap(out, in);
            std::copy(binCountBackUp.begin(), binCountBackUp.end(), binCount.begin());
            hull->reject();
            tour.removeNode(in); components = tour.addNode(out, pModel);
            acceptRate = inv500slash499*acceptRate;
        }
        if (s >= rampSteps)                                                // set the temperature for the refinement
            updateASAConstantTemp((unsigned int)(s - rampSteps), (float)(condenseSteps - rampSteps), acceptRate, lowTemp, invT);
        energy = energyC(kl, volume, workingLimit, components);           // penalty and temperature changed
        const double fit = kl + mu*volume/(double)workingLimit;           // the lowest connected state by D_KL + hull
        if (components == 1 && (!haveConnected || fit < lowestEnergy)){
            lowest.assign(bead_indices.begin(), bead_indices.begin() + workingLimit); lowestWL = workingLimit; lowestEnergy = fit; haveConnected = true;
        }
        if ((s+1) % reportC == 0)
            printf("  CONDENSE %3lu%%  T %.3E  BODY PENALTY %4.1f kT  BODIES %5u  D_KL %.4E  HULL %9.0f  ACCEPT %.3f\n", (s+1)*100/condenseSteps, lowTemp, bodyKT, components, kl, volume, acceptRate);
    }

    if (!haveConnected){                                  // keep the largest body and regrow it to the same size
        std::vector<unsigned int> body = largestBody(bead_indices, workingLimit, pModel, occ);
        logger("NOT CONDENSED", "largest body " + formatNumber((unsigned int)body.size()) + " of " + formatNumber(workingLimit) + " beads; regrowing");
        const unsigned int target = workingLimit;
        ContactTracker grow(pModel->getDirectPointerToNeighborhood(), pModel->getSizeOfNeighborhood(), noNeighbor, totalBeadsInSphere);
        grow.reset(body.begin(), (unsigned int)body.size());
        while (body.size() < target){
            // best of a few free neighbours by D_KL
            unsigned int bestX = noNeighbor; double bestKL = 1e300;
            std::vector<unsigned int> trial(body); std::vector<unsigned int> bc(maxbin);
            for (int c = 0; c < 6; c++){
                std::uniform_int_distribution<unsigned int> anyBead(0, (unsigned int)body.size() - 1);
                const unsigned int x = getUseableNeighborWeighted(grow, pModel, body[anyBead(gen)], gen);
                if (x == noNeighbor) continue;
                trial = body; trial.insert(std::lower_bound(trial.begin(), trial.end(), x), x);
                std::fill(bc.begin(), bc.end(), 0);
                calculateModelPrDistribution(&trial, &bc, (unsigned int)trial.size(), totalBeadsInSphere, pModel);
                const double k = pData->getScore(bc);
                if (k < bestKL){ bestKL = k; bestX = x; }
            }
            if (bestX == noNeighbor) break;
            body.insert(std::lower_bound(body.begin(), body.end(), bestX), bestX); grow.add(bestX);
        }
        lowest = body; lowestWL = (unsigned int)body.size();
    }

    // hand over as createInitialModelCVXHull does
    std::vector<unsigned int> lowest_bead_indices(totalBeadsInSphere);
    { std::vector<uint8_t> in(totalBeadsInSphere, 0); for (unsigned int i = 0; i < lowestWL; i++) in[lowest[i]] = 1;
      std::copy(lowest.begin(), lowest.begin() + lowestWL, lowest_bead_indices.begin());
      unsigned int k = lowestWL; for (unsigned int i = 0; i < totalBeadsInSphere; i++) if (!in[i]) lowest_bead_indices[k++] = i; }
    std::set<unsigned int> centeringhullpts, lowestSet(lowest_bead_indices.begin(), lowest_bead_indices.begin() + lowestWL);
    getHullPoints(centeringhullpts, lowestSet, pModel);
    { unsigned int wlc = lowestWL; pModel->centerLatticeModel(&wlc, lowest_bead_indices, centeringhullpts); lowestWL = wlc; }
    EulerTour finalTour(lowest_bead_indices.begin(), lowestWL, pModel);
    highTempStartForCooling = (float)lowTemp;
    pModel->setStartingSet(lowest_bead_indices);
    pModel->setStartingWorkingLimit(lowestWL);
    pModel->setBeadAverageAndStdev(lowestWL, lowestWL*0.2f);

    std::vector<unsigned int> bc(maxbin);
    calculateModelPrDistribution(&lowest_bead_indices, &bc, lowestWL, totalBeadsInSphere, pModel);
    logger("GAS PHASE BODIES", formatNumber(gasComponents) + " -> " + formatNumber(finalTour.getNumberOfComponents()));
    logger("INITIAL MODEL BEADS", formatNumber(lowestWL));
    printf("  INITIAL MODEL D_KL %.4E  START TEMPERATURE (REFINE) %.4E\n", pData->getScore(bc), lowTemp);
    if (finalTour.getNumberOfComponents() == 1){
        pModel->writeModelToFile(lowestWL, lowest_bead_indices, name, (unsigned int)steps);
        return true;
    }
    name += "_failed";
    pModel->writeModelToFile(lowestWL, lowest_bead_indices, name, (unsigned int)steps);
    return false;
}

// ---------------------------------------------------------------------------------------------------------------------
// Pseudo-gas model (ikeTama --pgas): a single anneal, no initial CVX search and no refinement stage.
//   N = pgasFraction x (Porod volume / bead volume) beads start as a gas scattered over the universe.
//   E = D_KL + mu V_hull / N  +  eps_c(T) x (pgasBalance N - contact pairs)  +  eps_b(T) x (bodies - 1)
//       + eps_h(T) x N x max(0, V_hull / (pgasHullRatio V_Porod) - 1)^2
//   The hull restraint holds the envelope to the Porod volume (without it 30S spread to a hull of 2.9 V_Porod with
//   the same D_KL; the BSA crystal hull is 1.25 V_Porod). eps_h = pgasHullKT x f x kT, ramped like the attraction.
//   eps_c = pgasContactKT x f x kT and eps_b = pgasBodyKT x f x kT, f = fraction of the cooling done (0 -> 1), and the
//   temperature falls geometrically by pgasTempRatio: at the start the beads are a free gas on D_KL + hull, and the
//   attraction (in units of kT) grows as the system cools until it condenses. The attraction counts missing contacts:
//   an added bead lowers the energy only with more than pgasBalance contacts, so N neither inflates (every contact
//   attracting) nor collapses (D_KL alone). A share gasAddRemove of the moves adds or removes a bead (N within
//   0.61 to 1.05 x the Porod volume); relocations go next to an occupied bead with a share growing from gasLocal to 1,
//   the rest to any free point inside the current hull.
//   Low-temperature anneal: the largest body is kept (small fragments are trapped by their own contacts), and
//   pgasPolishSweeps x N ln N local moves and add/removes run at T_end with the final attraction; any move that splits
//   the body is rejected. The lowest-energy state is the model.
bool Anneal::createModelPseudoGas(PointSetModel *pModel, PofRData *pData, std::string name) {
    std::cout << " --------------------------------------------------- " << std::endl;
    std::cout << "               PSEUDO-GAS MODEL                       " << std::endl;
    std::uniform_real_distribution<float> distribution(0.0,1.0);
    contactCutOff = interconnectivityCutOff;
    maxbin = pModel->populateBins(pData);
    dmModel = pModel; dmData = pData;
    unsigned short int * pBin = pModel->getPointerToBins();
    maxbin += 1;
    totalBins = pData->getShannonBins();
    maxbin = (maxbin > totalBins) ? maxbin : totalBins;
    pData->setScoringFunction(maxbin);
    std::vector<unsigned int> binCount(maxbin), binCountBackUp(maxbin);

    const unsigned int totalBeadsInSphere = pModel->getTotalNumberOfBeadsInUniverse();
    const unsigned int noNeighbor = pModel->getNeighborLimit();
    const unsigned int * nbr = pModel->getDirectPointerToNeighborhood();
    const unsigned int K = pModel->getSizeOfNeighborhood();
    std::vector<unsigned int> bead_indices(totalBeadsInSphere);
    for (unsigned int i = 0; i < totalBeadsInSphere; i++) bead_indices[i] = i;
    std::mt19937 gen(seedForRun(0));

    const float radius_larger = pModel->getBeadRadius()*std::sqrt(7.0f)/2.0f;
    const double vBead = 4.0/3.0*M_PI*radius_larger*radius_larger*radius_larger;
    const auto N = (unsigned int)std::round(pgasFraction*pData->getVolume()/vBead);
    if (pData->getVolume() <= 0 || N < 4 || N > totalBeadsInSphere){
        std::ostringstream msg;
        msg << "\n  ERROR createModelPseudoGas: cannot size the model from the P(r) file " << pData->getFilename()
            << "\n        VOLUME : " << pData->getVolume() << " A^3 gives " << N << " beads (need 4 to " << totalBeadsInSphere << ").";
        throw std::invalid_argument(msg.str());
    }
    unsigned int workingLimit = N;
    const auto lowerN = (unsigned int)std::round(0.61*pData->getVolume()/vBead), upperN = (unsigned int)std::round(1.05*pData->getVolume()/vBead);
    std::shuffle(bead_indices.begin(), bead_indices.end(), gen);
    std::sort(bead_indices.begin(), bead_indices.begin() + workingLimit);

    char flags[] = "qhull FA";
    ContactTracker occ(nbr, K, noNeighbor, totalBeadsInSphere);
    occ.reset(bead_indices.begin(), workingLimit);
    auto sel = std::make_unique<SortedSelection>(bead_indices, workingLimit, totalBeadsInSphere);
    auto hull = std::make_unique<HullVolumeCache>(pModel, flags, bead_indices, workingLimit);
    auto tour = std::make_unique<EulerTour>(bead_indices.begin(), workingLimit, pModel);
    unsigned int components = tour->getNumberOfComponents();

    calculateModelPrDistribution(&bead_indices, &binCount, workingLimit, totalBeadsInSphere, pModel);
    std::copy(binCount.begin(), binCount.end(), binCountBackUp.begin());
    double kl = pData->getScore(binCount), volume = hull->currentVolume();
    long pairs = 0; for (unsigned int i = 0; i < workingLimit; i++) pairs += occ.contacts(bead_indices[i]); pairs /= 2;

    const double share = gasHullShare;
    double mu = kl*share/((1.0 - share)*volume/workingLimit);
    double epsC = 0.0, epsB = 0.0, epsH = 0.0;
    const double hullCap = pgasHullRatio*pData->getVolume();
    // hull release: once the gas has condensed (one body, hull within 5% of the cap) or at pgasHullReleaseBy of the
    // cooling, both hull terms (restraint and the mu V/N pressure) are scaled by pgasHullRelease (0 = removed, 1 = kept),
    // so the hull shapes the condensation and the body can then reshape on the data
    double hullScale = 1.0; bool released = false;
    auto energyOf = [&](double k, double v, long p, unsigned int c){
        const double x = std::max(0.0, v/hullCap - 1.0);
        return k + hullScale*mu*v/(double)workingLimit + epsC*((double)pgasBalance*workingLimit - (double)p) + epsB*(double)(c - 1)
               + epsH*(double)workingLimit*x*x; };
    double energy = energyOf(kl, volume, pairs, components);

    logger("PSEUDO-GAS BEADS", formatNumber(workingLimit) + " (" + formatNumber(pgasFraction, 2) + " x Porod volume)");
    logger("ADD/REMOVE", formatNumber(gasAddRemove, 3) + " of moves, beads " + formatNumber(lowerN) + " to " + formatNumber(upperN));
    logger("UNIVERSE", formatNumber(totalBeadsInSphere));
    logger("STARTING D_KL", formatNumber((float)kl, 5));
    logger("STARTING BODIES", formatNumber(components));

    auto adjacent = [&](unsigned int a, unsigned int b){
        const unsigned int * p = nbr + (size_t)K*a;
        for (unsigned int k = 0; k < K; k++){ if (p[k] == noNeighbor) break; if (p[k] == b) return true; }
        return false;
    };
    auto candidate = [&](unsigned int exclude, bool local) -> unsigned int {
        if (!local){
            std::uniform_int_distribution<unsigned int> anyPoint(0, totalBeadsInSphere - 1);
            for (int t = 0; t < 400; t++){
                const unsigned int x = anyPoint(gen);
                if (x != exclude && !occ.occupied(x) && hull->contains(x)) return x;
            }
        }
        std::uniform_int_distribution<unsigned int> anyBead(0, workingLimit - 1);
        for (int t = 0; t < 1000; t++){
            const unsigned int x = getUseableNeighborWeighted(occ, pModel, bead_indices[anyBead(gen)], gen);
            if (x != noNeighbor && x != exclude) return x;
        }
        return noNeighbor;
    };

    // kind 0 relocate, 1 add (next to an occupied bead or in the hull, as relocations), 2 remove
    struct Trial { int kind = 0; unsigned int out = 0, in = 0; double kl = 0, volume = 0; long pairs = 0; unsigned int c = 0; };
    Trial t;
    auto pickKind = [&]() -> int {
        if (gasAddRemove <= 0.0f || distribution(gen) >= gasAddRemove) return 0;
        if (workingLimit <= lowerN) return 1;
        if (workingLimit >= upperN) return 2;
        return distribution(gen) < 0.5 ? 1 : 2;
    };
    auto propose = [&](float localShare) -> bool {
        std::uniform_int_distribution<unsigned int> anyBead(0, workingLimit - 1);
        t.kind = pickKind();
        if (t.kind == 1){
            t.in = candidate(noNeighbor, distribution(gen) < localShare);
            if (t.in == noNeighbor) return false;
            t.pairs = pairs + (long)occ.contacts(t.in);
            sel->add(t.in);
            addToPr(t.in, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
            t.kl = pData->getScore(binCount);
            t.volume = hull->afterAdd(t.in, bead_indices, workingLimit);
            t.c = tour->addNode(t.in, pModel);
            return true;
        }
        if (t.kind == 2){
            const unsigned int r = anyBead(gen); t.out = bead_indices[r];
            t.pairs = pairs - (long)occ.contacts(t.out);
            removeFromPr(t.out, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
            sel->removeAt(r);
            t.kl = pData->getScore(binCount);
            t.volume = hull->afterRemove(t.out, bead_indices, workingLimit);
            t.c = tour->removeNode(t.out);
            return true;
        }
        t.out = bead_indices[anyBead(gen)];
        t.in = candidate(t.out, distribution(gen) < localShare);
        if (t.in == noNeighbor) return false;
        t.pairs = pairs - (long)occ.contacts(t.out) + (long)occ.contacts(t.in) - (adjacent(t.in, t.out) ? 1 : 0);
        const unsigned int position = sel->find(t.out);
        removeFromPr(t.out, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
        sel->swapAt(position, t.in);
        addToPr(t.in, bead_indices, workingLimit, pBin, totalBeadsInSphere, binCount);
        t.kl = pData->getScore(binCount);
        t.volume = hull->afterSwap(t.out, t.in, bead_indices, workingLimit);
        tour->removeNode(t.out);
        t.c = tour->addNode(t.in, pModel);
        return true;
    };
    auto undo = [&](){
        std::copy(binCountBackUp.begin(), binCountBackUp.end(), binCount.begin());
        hull->reject();
        if (t.kind == 1){ sel->undoAdd(t.in); components = tour->removeNode(t.in); return; }
        if (t.kind == 2){ sel->undoRemove(); components = tour->addNode(t.out, pModel); return; }
        sel->undoSwap(t.out, t.in);
        tour->removeNode(t.in); components = tour->addNode(t.out, pModel);
    };
    auto commit = [&](){
        if (t.kind == 1) occ.add(t.in);
        else if (t.kind == 2) occ.remove(t.out);
        else { occ.remove(t.out); occ.add(t.in); }
        hull->accept();
        std::copy(binCount.begin(), binCount.end(), binCountBackUp.begin());
        kl = t.kl; volume = t.volume; pairs = t.pairs; components = t.c;
    };

    // starting temperature: median uphill change of trial moves of the free gas = acceptance 1/2
    std::vector<double> uphill;
    for (int s = 0; s < 400 && uphill.size() < 200; s++){
        if (!propose(gasLocal)) continue;
        const double e = energyOf(t.kl, t.volume, t.pairs, t.c);
        if (e > energy) uphill.push_back(e - energy);
        undo();
    }
    std::sort(uphill.begin(), uphill.end());
    const double T0 = uphill.empty() ? 1e-3*energy : uphill[uphill.size()/2]/std::log(2.0);
    const double Tend = T0*pgasTempRatio;
    const double nlogn = (double)workingLimit*std::log((double)workingLimit);
    const auto steps = (unsigned long)std::max(20000.0, gasSweeps*nlogn);
    logger("PSEUDO-GAS STEPS", formatNumber((unsigned int)steps) + " (" + formatNumber(gasSweeps, 0) + " x N ln N)");
    printf("  TEMPERATURE %.4E -> %.4E   ATTRACTION 0 -> %.2f kT/contact   BODY PENALTY 0 -> %.1f kT\n", T0, Tend, pgasContactKT, pgasBodyKT);
    printf("  HULL RESTRAINT above %.2f x Porod volume (%.0f A^3), 0 -> %.2f kT x N x excess^2\n", pgasHullRatio, hullCap, pgasHullKT);

    const unsigned long report = std::max(1ul, steps/20), renorm = std::max(1ul, steps/100);
    unsigned long accepted = 0;
    for (unsigned long s = 0; s < steps; s++){
        const double f = (double)s/(double)steps;
        const double T = T0*std::pow(Tend/T0, f);
        if (!released && pgasHullRelease < 1.0f && ((components == 1 && volume <= 1.05*hullCap) || f >= pgasHullReleaseBy)){
            released = true; hullScale = pgasHullRelease;
            printf("  HULL RELEASED at %.0f%% of the cooling (bodies %u, hull %.2f Vp): hull terms x %.3g\n",
                   100.0*f, components, volume/pData->getVolume(), (double)pgasHullRelease);
        }
        epsC = pgasContactKT*f*T; epsB = pgasBodyKT*f*T; epsH = hullScale*pgasHullKT*f*T;   // attraction in kT grows as T falls
        energy = energyOf(kl, volume, pairs, components);
        const float localShare = (float)(gasLocal + (1.0 - gasLocal)*f);
        if (!propose(localShare)) continue;
        const double e = energyOf(t.kl, t.volume, t.pairs, t.c);
        if (e <= energy || std::exp((energy - e)/T) > distribution(gen)){ commit(); accepted++; }
        else undo();
        if ((s+1) % renorm == 0) mu = kl*share/((1.0 - share)*volume/workingLimit);
        if ((s+1) % report == 0){
            printf("  PGAS %3lu%%  T %.3E  ATTR %.2f kT  N %5u  BODIES %5u  CONTACTS/BEAD %5.2f  D_KL %.4E  HULL %9.0f (%.2f Vp)  ACCEPTED %.3f\n",
                   (s+1)*100/steps, T, pgasContactKT*f, workingLimit, components, 2.0*pairs/workingLimit, kl, volume, volume/pData->getVolume(), (double)accepted/(double)report);
            accepted = 0;
        }
    }

    // ---------------------------------------------- low-temperature anneal at T_end, one body enforced
    // the largest body is kept (fragments that are left are trapped by their own contacts and cannot merge by single
    // bead moves), then local relocations and the add/remove moves run at the final temperature and attraction, and any
    // move that splits the body is rejected. The lowest-energy state is the model.
    std::vector<unsigned int> body;
    if (components == 1) body.assign(bead_indices.begin(), bead_indices.begin() + workingLimit);
    else body = largestBody(bead_indices, workingLimit, pModel, occ);
    std::sort(body.begin(), body.end());
    logger("BODIES AFTER COOLING", formatNumber(components) + ((components == 1) ? std::string("") :
           " (kept the largest, " + formatNumber((unsigned int)body.size()) + " of " + formatNumber(workingLimit) + " beads)"));
    { std::vector<uint8_t> in(totalBeadsInSphere, 0); for (auto x : body) in[x] = 1;
      std::copy(body.begin(), body.end(), bead_indices.begin());
      unsigned int k = (unsigned int)body.size(); for (unsigned int i = 0; i < totalBeadsInSphere; i++) if (!in[i]) bead_indices[k++] = i; }
    workingLimit = (unsigned int)body.size();
    occ.reset(bead_indices.begin(), workingLimit);
    sel = std::make_unique<SortedSelection>(bead_indices, workingLimit, totalBeadsInSphere);
    hull = std::make_unique<HullVolumeCache>(pModel, flags, bead_indices, workingLimit);
    tour = std::make_unique<EulerTour>(bead_indices.begin(), workingLimit, pModel);
    components = tour->getNumberOfComponents();
    std::fill(binCount.begin(), binCount.end(), 0);
    calculateModelPrDistribution(&bead_indices, &binCount, workingLimit, totalBeadsInSphere, pModel);
    std::copy(binCount.begin(), binCount.end(), binCountBackUp.begin());
    kl = pData->getScore(binCount); volume = hull->currentVolume();
    pairs = 0; for (unsigned int i = 0; i < workingLimit; i++) pairs += occ.contacts(bead_indices[i]); pairs /= 2;
    if (!released && pgasHullRelease < 1.0f){ released = true; hullScale = pgasHullRelease; }
    epsC = pgasContactKT*Tend; epsB = pgasBodyKT*Tend; epsH = hullScale*pgasHullKT*Tend;
    energy = energyOf(kl, volume, pairs, components);

    const auto polishSteps = (unsigned long)std::max(20000.0, pgasPolishSweeps*(double)workingLimit*std::log((double)workingLimit));
    logger("LOW-TEMPERATURE STEPS", formatNumber((unsigned int)polishSteps) + " (" + formatNumber(pgasPolishSweeps, 1) + " x N ln N)");
    std::vector<unsigned int> lowest(bead_indices.begin(), bead_indices.begin() + workingLimit);
    double lowestEnergy = energy; unsigned int lowestWL = workingLimit;
    const unsigned long reportP = std::max(1ul, polishSteps/5);
    accepted = 0;
    for (unsigned long s = 0; s < polishSteps; s++){
        if (!propose(1.0f)) continue;
        const double e = energyOf(t.kl, t.volume, t.pairs, t.c);
        if (t.c == 1 && (e <= energy || std::exp((energy - e)/Tend) > distribution(gen))){ commit(); energy = e; accepted++; }
        else undo();
        if (energy < lowestEnergy){
            lowest.assign(bead_indices.begin(), bead_indices.begin() + workingLimit); lowestWL = workingLimit; lowestEnergy = energy; }
        if ((s+1) % reportP == 0){
            printf("  LOW T %3lu%%  N %5u  CONTACTS/BEAD %5.2f  D_KL %.4E  HULL %9.0f  ACCEPTED %.3f\n",
                   (s+1)*100/polishSteps, workingLimit, 2.0*pairs/workingLimit, kl, volume, (double)accepted/(double)reportP);
            accepted = 0;
        }
    }

    std::vector<unsigned int> lowest_bead_indices(totalBeadsInSphere);
    { std::vector<uint8_t> in(totalBeadsInSphere, 0); for (unsigned int i = 0; i < lowestWL; i++) in[lowest[i]] = 1;
      std::copy(lowest.begin(), lowest.begin() + lowestWL, lowest_bead_indices.begin());
      unsigned int k = lowestWL; for (unsigned int i = 0; i < totalBeadsInSphere; i++) if (!in[i]) lowest_bead_indices[k++] = i; }
    std::set<unsigned int> centeringhullpts, lowestSet(lowest_bead_indices.begin(), lowest_bead_indices.begin() + lowestWL);
    getHullPoints(centeringhullpts, lowestSet, pModel);
    { unsigned int wlc = lowestWL; pModel->centerLatticeModel(&wlc, lowest_bead_indices, centeringhullpts); lowestWL = wlc; }
    EulerTour finalTour(lowest_bead_indices.begin(), lowestWL, pModel);
    highTempStartForCooling = (float)Tend;
    pModel->setStartingSet(lowest_bead_indices);
    pModel->setStartingWorkingLimit(lowestWL);
    pModel->setBeadAverageAndStdev(lowestWL, lowestWL*0.2f);

    std::vector<unsigned int> bc(maxbin);
    calculateModelPrDistribution(&lowest_bead_indices, &bc, lowestWL, totalBeadsInSphere, pModel);
    logger("MODEL BEADS", formatNumber(lowestWL));
    logger("MODEL BODIES", formatNumber(finalTour.getNumberOfComponents()));
    printf("  MODEL D_KL %.4E\n", pData->getScore(bc));
    if (finalTour.getNumberOfComponents() != 1) name += "_failed";
    if (pgasWriteFiles) pModel->writeModelToFile(lowestWL, lowest_bead_indices, name, (unsigned int)steps);
    return finalTour.getNumberOfComponents() == 1;
}
