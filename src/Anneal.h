//
// Copyright 2020 Robert P. Rambo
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

#ifndef IKETAMA_ANNEAL_H
#define IKETAMA_ANNEAL_H

#include "thirdparty/Eigen/Core"
#include "thirdparty/Eigen/Geometry"
#include "thirdparty/power_sasa.h"

#include <string>
#include <vector>
#include <algorithm>
#include <ctime>
#include <random>
#include <utility>
#include <chrono>
#include <array>
#include <cstring>

#include "PointSetModel.h"
#include "KDE.h"
#include "../EulerTour/EulerTour.h"
#include "Component.h"
#include <sastools/utils.h>
#include "AnnealTrackers.h"

#ifdef __cplusplus
extern "C" {
#endif
#include <libqhull/qhull_a.h>
#ifdef __cplusplus
}
#endif

class Component; // forward declaration
struct ProbabilityBead;

class Anneal {
    friend struct AnnealTestAccess;   // unit tests (test/unit_tests.cpp)

    // --- schedule: (fraction of run, contact share of the typical energy change), piecewise linear
    struct WeightSchedule {
        std::vector<std::pair<double,double>> pts;
        double at(double t) const {
            if (t <= pts.front().first) return pts.front().second;
            for (size_t i = 1; i < pts.size(); i++)
                if (t <= pts[i].first) {
                    double u = (t - pts[i-1].first) / (pts[i].first - pts[i-1].first);
                    return pts[i-1].second + u * (pts[i].second - pts[i-1].second);
                }
            return pts.back().second;
        }
    };


    struct Trial{
        double value;
        std::vector<unsigned int> indices;
        Trial() = default;

        Trial(double val, std::vector<unsigned int>  & vec) : value(val) {
            //indices = std::vector<unsigned int>(vec);
            indices = std::move(vec);
        }

        bool operator<(const Trial & a) const{
            return value < a.value;
        }
    };

//    struct find_pt_by_key : std::unary_function< KDE::ProbabilityBead, bool>{
//        find_pt_by_key(unsigned int keyToFind) : key(keyToFind){}
//        bool operator () (KDE::ProbabilityBead p) { return p.index == key; }
//    private:
//        unsigned int key;
//    };

    float percentAddRemove, beta, eta, lambda, alpha, mu, asaAcceptanceRate, complementASAAcceptanceRate, intASAAcceptanceRate, intComplementASAAcceptanceRate;
    float highT, highTempStartForCooling, interconnectivityCutOff;
    double targetContacts=2.1;//79;
    unsigned int lowerV, upperV, highTempRounds, ccmultiple;
    bool isRefine=false;

    std::string filenameprefix;
    std::vector<double> contactsDistribution;

//    std::vector<Component> components;
    unsigned int totalComponents=0, distributionlimit=13;
    float contactCutOff, violation_limit, probe_radius, delta_r = 1.4f;
    unsigned int maxbin, totalBins;

    std::vector<Component> components;

    // random seed: 0 = seed from the clock / random_device as before; otherwise runs are reproducible
    // gas phase (createInitialModelGasPhase)
    float gasSweeps = 10.0f;          // gas moves = gasSweeps x N ln N (N beads)
    float gasCondenseSweeps = 10.0f;  // low-temperature condensation moves = gasCondenseSweeps x N ln N
    float gasHullShare = 0.1f;        // share of the energy carried by the hull term (renormalised as D_KL falls)
    float gasLocal = 0.2f;            // share of gas moves placed next to an occupied bead (the rest: anywhere in the hull)
    float gasAddRemove = 0.0f;        // share of gas moves that add or remove a bead (0: N fixed from the Porod volume;
                                      // D_KL alone favours fewer beads and N drifts down, BSA_b 810 -> ~565)
    // pseudo-gas model (createModelPseudoGas): one anneal, attraction grows as the temperature falls
    float pgasFraction = 0.8f;        // starting beads = pgasFraction x Porod volume / bead volume (gasAddRemove lets N move in [0.61, 1.05] x)
    float pgasContactKT = 1.0f;       // contact attraction at the end of the anneal, kT per contact pair (ramped from 0)
    float pgasBodyKT = 20.0f;         // penalty per extra body at the end of the anneal, kT (ramped from 0)
    float pgasTempRatio = 1.0e-3f;    // T_end / T_start (geometric cooling)
    float pgasHullRatio = 1.3f;       // hull restraint: free up to pgasHullRatio x Porod volume (BSA crystal: 1.25)
    float pgasHullKT = 5.0f;          // ... then pgasHullKT x N x (V_hull/(ratio V_Porod) - 1)^2 kT at the end of cooling (ramped from 0)
    float pgasHullRelease = 0.0f;     // after condensation the hull terms are scaled by this (0, default = removed; 1 = kept):
                                      // the hull forms the initial shape and is then let go (30S: imprint 10.7% -> 5.2% of beads on the hull)
    float pgasHullReleaseBy = 0.7f;   // ... at the latest at this fraction of the cooling
    float pgasPolishSweeps = 2.0f;    // low-temperature anneal (one body enforced) after cooling, x N ln N moves
    float pgasBalance = 4.5f;         // attraction counts missing contacts, eps (balance N - pairs): an added bead lowers the
                                      // energy only with more than 'balance' contacts (0: every contact attracts, N grows)
    unsigned long rngSeed = 0;
    unsigned int seedForRun(unsigned int offset){
        if (rngSeed != 0) return (unsigned int)(rngSeed + offset);
        if (offset == 0) { std::random_device rd; return rd(); }
        return (unsigned int)std::chrono::high_resolution_clock::now().time_since_epoch().count();
    }

    // symmetry: coordinates of every lattice point and its mates, computed once per model (see ensureSymmetryCache)
    PointSetModel * symCacheModel = nullptr;
    unsigned int symCacheN = 0, symCacheSubUnits = 0;
    std::vector<vector3> symCoords;             // symCoords[s*N + i] = mate s of lattice point i (s = 0 is the point)
    ClashTracker clashes;
    // interface requirement (symmetry): contacts between the asymmetric unit and the mates that connect the assembly
    // (Cn: rotations by +-360/n; Dn: also the two-fold). Penalty ifaceWeight * (missing contacts)^2; ifaceMin = 0: off.
    ClashTracker interfaces;
    bool ifaceOn = false, ifaceHard = false, ifaceArmed = true; mutable bool ifaceBlocked = false; unsigned int ifaceMin = 4; double ifaceWeight = 0.01; float ifaceLimit = -1.0f;
    std::vector<unsigned int> ifMates;          // mate indices that connect the assembly
    std::vector<unsigned int> ifOcc; std::vector<int> ifPos;   // occupied lattice points of the asymmetric unit
    void ensureInterfaceTable(PointSetModel * pModel);
    // gap (A) between the asymmetric unit and its connecting mates, beyond bead contact; used as a gradient while the
    // contact requirement is not met (otherwise the penalty is flat and a gap of several beads never closes)
    double ifaceGap() const {
        const unsigned int N = symCacheN; float best = 1e30f;
        for (unsigned int s : ifMates){ const vector3 * M = &symCoords[(size_t)s*N];
            for (unsigned int i : ifOcc){ const vector3 & a = symCoords[i];
                for (unsigned int j : ifOcc){ const vector3 & b = M[j]; const float dx=a.x-b.x, dy=a.y-b.y, dz=a.z-b.z; const float d=dx*dx+dy*dy+dz*dz; if (d < best) best = d; } } }
        return std::sqrt((double)best);
    }

    inline double ifacePenalty() const {
        if (!ifaceOn || !ifaceArmed) return 0.0; const unsigned int c = interfaces.count(); if (c >= ifaceMin) return 0.0;
        if (ifaceHard){ ifaceBlocked = true; return 1e30; }                      // refinement: once met, the requirement is a hard constraint
        const double m = (double)(ifaceMin - c), g = std::max(0.0, ifaceGap() - ifaceLimit)/ifaceLimit;
        return ifaceWeight*(m*m + g*g);
    }

    inline void ifAddOcc(unsigned int a){ if (ifPos[a] < 0){ ifPos[a] = (int)ifOcc.size(); ifOcc.push_back(a); } }
    inline void ifRemoveOcc(unsigned int a){ const int p = ifPos[a]; if (p < 0) return; const unsigned int last = ifOcc.back(); ifOcc[p] = last; ifPos[last] = p; ifOcc.pop_back(); ifPos[a] = -1; }
    inline void trkAdd(unsigned int a){ clashes.add(a); if (ifaceOn){ interfaces.add(a); ifAddOcc(a); } }
    inline void trkRemove(unsigned int a){ clashes.remove(a); if (ifaceOn){ interfaces.remove(a); ifRemoveOcc(a); } }
    template<class It> void trkReset(PointSetModel * pModel, It begin, unsigned int wl){ clashes.reset(begin, wl); ensureInterfaceTable(pModel);
        if (ifaceOn){ interfaces.reset(begin, wl); ifOcc.clear(); ifPos.assign(symCacheN, -1); for (unsigned int b = 0; b < wl; b++) ifAddOcc(*(begin + b)); } }
    float clashLimit = -1.0f;
    void ensureSymmetryCache(PointSetModel * pModel);
    void ensureClashTable(PointSetModel * pModel);
    void addToPrSymAt(unsigned int index, const std::vector<unsigned int> & beadsInUse, unsigned int workingLimit, std::vector<unsigned int> & prBins, PofRData *pData);
    void removeFromPrSymAt(unsigned int index, const std::vector<unsigned int> & beadsInUse, unsigned int workingLimit, std::vector<unsigned int> & prBins, PofRData *pData);

public:
    // fixed seed for reproducible runs (0 restores clock/random_device seeding)
    void setRandomSeed(unsigned long seed){ rngSeed = seed; }
    // symmetric models: minimum number of contacts (pair counts) between the asymmetric unit and its neighbouring mates
    // (0 switches the requirement off) and the weight of the penalty for each missing contact (squared)
    void setInterfaceRequirement(unsigned int minContacts = 4, double weight = 0.01){ ifaceMin = minContacts; ifaceWeight = weight; ifaceLimit = -1.0f; }
    unsigned int interfaceContacts() const { return ifaceOn ? interfaces.count() : 0; }

    Anneal(float highT,
           float percent,
           unsigned int highTempRounds,
           std::string prefix,
           float alpha,
           float beta,
           float eta,
           float lambda,
           float mu,
           unsigned int multiple,
           float accRate,
           float interconn
    );


    float getAsaAcceptanceRate(){ return asaAcceptanceRate;}

    void updateASAConstantTemp(unsigned int index, float evalMax, float acceptRate, double &temp, double &inv_temp);
    void updateASATemp(unsigned int index, float evalMax, float acceptRate, double &temp, double &inv_temp);


    void populateContactsDistribution(std::vector<double> & distribution, std::set<unsigned int> *beads_in_use, PointSetModel *pModel);

    float surfaceToVolume(const unsigned int total, std::vector<float> & weights, std::vector<Eigen::Vector3f> & coordinates);
    float calculateCVXHULLVolume(char * flags, std::vector<unsigned int> *bead_indices, unsigned int upTo, PointSetModel *pModel);

    unsigned int numberOfContactsFromSet(std::set<unsigned int> *beads_in_use, PointSetModel *pModel, unsigned int selectedIndex);
    unsigned int numberOfContactsFromSetSym(std::set<unsigned int> *beads_in_use, PointSetModel *pModel, unsigned int selectedIndex);

    void fillPrBinsAndAssignTotalBin(PointSetModel * pModel, PofRData * pData);

    inline void beadToPoint(pointT *ptestPoint, Bead *pBead) {
        ptestPoint[0] = pBead->getX();
        ptestPoint[1] = pBead->getY();
        ptestPoint[2] = pBead->getZ();
    }

    unsigned int getMaxBin(){ return maxbin;}
    unsigned int gettotalBinsDerivedFromData(){ return totalBins;}
    unsigned int getTotalBins(){ return totalBins;}

    float getHighTempStartForCooling(){return highTempStartForCooling;}
    float getPercentAddRemove(){ return percentAddRemove;}
    float getAlpha(){ return alpha;}
    float getLambda(){ return lambda;}
    float getMu(){ return mu;}
    float getEta(){ return eta;}
    float getBeta(){ return beta;}


    void getHullPoints(std::set<unsigned int> &hullpts, std::set<unsigned int> &beads_in_use, PointSetModel * pModel);

    void ceMapOptimization(PointSetModel *pModel, PofRData *pData, unsigned int topN, unsigned int minN, unsigned int maxN, std::vector<ProbabilityBead> & lattice);
    void ceMapOptimizationSym(PointSetModel *pModel, PofRData *pData, unsigned int topN, const unsigned int minN, const unsigned int maxN, std::vector<ProbabilityBead> & lattice);
    void calculateModelPrDistributionDirect(std::vector<unsigned int> *bead_indices, std::vector<unsigned int> *binCount, const unsigned int workingLimit, PointSetModel *pModel, PofRData *pData);
    void calculateModelPrDistributionSymCE(std::vector<unsigned int> *subUnit_indices,
                                           std::set<unsigned int> & subUnit_indices_tree,
                                           std::map<unsigned int, std::vector<vector3> > &map,
                                           std::vector<double> & contactsDistributionOfModel,
                                           std::vector<unsigned int> *binCount,
                                           const unsigned int indicesWorkingLimit,
                                           unsigned int &violations,
                                           PointSetModel *pModel, PofRData *pData);


    bool createInitialModelCVXHull(PointSetModel *pModel, PofRData *pData, std::string name);
    // gas-phase initial model (Annealer/GasPhase.cpp): global moves on KL + hull volume, then low-temperature condensation
    bool createInitialModelGasPhase(PointSetModel *pModel, PofRData *pData, std::string name);
    void setGasPhase(float sweeps, float condenseSweeps){ gasSweeps = sweeps; gasCondenseSweeps = condenseSweeps; }
    void setGasAddRemove(float share){ gasAddRemove = share; }
    void setPseudoGasBalance(float b){ pgasBalance = b; }
    void setPseudoGasPolish(float sweeps){ pgasPolishSweeps = sweeps; }
    void setGasHullShare(float share){ gasHullShare = share; }
    float getPgasFraction() const { return pgasFraction; }
    float getGasSweeps() const { return gasSweeps; }
    unsigned long getRngSeed() const { return rngSeed; }
    // staged gas modelling: stage 1 estimates the bead count, stage 2 refines at it
    bool pgasWriteFiles = true;           // createModelPseudoGas writes its model (off during the N scan)
    float scanGasFraction(PointSetModel *pModel, PofRData *pData, unsigned int seeds, float sweeps,
                          std::vector<std::pair<float,double>> & curve, std::string & report);
    bool refineGasModel(PointSetModel *pModel, PofRData *pData, std::string name, const std::string & headerExtra);
    // starting set on the lattice from an off-lattice model (positions centred on the origin): the target lattice
    // points nearest to any atom, made one body (largest piece, grown back by the nearest free neighbours)
    unsigned int seedLatticeFromPositions(PointSetModel *pModel, const std::vector<std::array<float,3>> & positions, unsigned int target);
    float refineSweeps = 20.0f;           // refinement moves = refineSweeps x N ln N
    float refineShare = 0.3f;             // contact potential: share of a typical move's energy change (vs D_KL)
    int refinePotential = 0;              // 0 refine contactCost (minimum at 4 contacts), 1 flat from 4 to 9
    float refineBand = 0.1f;              // bead count kept within (1 +- band) x the target
    float refinePull = 5.0f;              // restoring term at the band edge, in typical D_KL changes per move
    float refineAddRemove = 0.1f;         // share of refinement moves that add or remove a bead
    float refineAccept = 0.3f;            // starting temperature: median uphill move accepted at this rate
    float refineTempDrop = 1.0e-2f;       // refinement temperature falls by this factor
    float refineHullRatio = 1.3f;         // refinement hull restraint: free up to this x Porod volume ...
    float refineHullWeight = 0.0f;        // ... then weight x dKL x ((V/(ratio Vp) - 1)/0.05)^2; 0 (default) = no hull term: the
                                          // contact potential keeps the fringe away, and a cap would impose a convex envelope (30S)
    std::string lastStagedFile; double lastStagedKL = 0;
    void setPseudoGasHull(float ratio, float kT){ pgasHullRatio = ratio; pgasHullKT = kT; }
    void setPseudoGasHullRelease(float factor, float by){ pgasHullRelease = factor; pgasHullReleaseBy = by; }
    bool createModelPseudoGas(PointSetModel *pModel, PofRData *pData, std::string name);
    void setPseudoGas(float sweeps, float fraction, float contactKT, float bodyKT, float tempRatio){
        gasSweeps = sweeps; pgasFraction = fraction; pgasContactKT = contactKT; pgasBodyKT = bodyKT; pgasTempRatio = tempRatio; }
    std::string refineHomogenousBodyASAHybridEx(PointSetModel *pModel, PofRData *pData, std::string outputname);

    bool createInitialModelSymmetry(PointSetModel *pModel, PofRData *pData);
    std::string refineSymModel(PointSetModel *pModel, PofRData *pData, std::string nameTo);

    bool initializeModelToRefineSym(PointSetModel *pModel, PofRData *pData, std::string name, std::string PDBFilename);
    std::string refineSymModelRefine(PointSetModel *pModel, PofRData *pData, std::string nameTo);

    bool createInitialModelCVXHullDirect(PointSetModel *pModel, PofRData *pData, std::string name);
    std::string refineHomogenousBodyASAHybridDirect(PointSetModel *pModel, PofRData *pData, std::string outputname);

    bool createSeedFromPDB(PointSetModel *pModel, PofRData *pData, std::string name, std::string PDBFilename);
    std::string refineHomogenousBodyASACVXSeeded(PointSetModel *pModel, PofRData *pData, std::string outputname);

    void calculateModelParametersSymmetry(std::set<unsigned int> *subUnit_indices, PointSetModel *pModel);

    void recalculateDeadLimit(unsigned int workingLimit, std::vector<unsigned int> &bead_indices, std::set<unsigned int> &hull, PointSetModel * pModel);
    void calculateModelPrDistribution(std::vector<unsigned int> *bead_indices, std::vector<unsigned int> *binCount, unsigned int workingLimit, unsigned int totalBeadsInSphere, PointSetModel *pModel);
    void calculateModelPrDistributionSym(std::vector<unsigned int> *subUnit_indices, std::vector<unsigned int> *binCount, const unsigned int indicesWorkingLimit, unsigned int &violation,  PointSetModel *pModel, PofRData *pData);

    void populateLayeredDeadlimitUsingSet(std::set<unsigned int> & beads_in_use, std::set<unsigned int> & hull, PointSetModel * pModel);

    void addToContactsDistribution(unsigned int addMe, std::vector<double> & distribution, std::set<unsigned int> *beads_in_use, PointSetModel *pModel);
    double connectivityPotential(unsigned int numberOfComponents);

    void printParameters(std::vector<float> * accept, std::vector<double> * temp, std::vector<float> * divergence, std::vector<unsigned int> * wl);

    void removeFromContactsDistribution(
            unsigned int removeMe,
            std::vector<double> & distribution,
            std::set<unsigned int> *beads_in_use,
            PointSetModel *pModel);

    void removeLatticePositionToModelDirect(
            std::vector<unsigned int> & bead_indices,
            std::vector<unsigned int> & pBinCount,
            unsigned int * pWorkingLimit,
            const unsigned int * pLatticePointToRemove,
            PointSetModel * pModel,
            PofRData * pData);

    unsigned int getConnectedNeighborFromSet(
            std::set<unsigned int> *beads_in_use,
            PointSetModel *pModel,
            unsigned int & selectedIndex);

    unsigned int getUseableNeighborFromSet(std::set<unsigned int> *beads_in_use,
                                                   PointSetModel *pModel,
                                                   unsigned int & selectedIndex,
                                                   std::mt19937 & gen);

    unsigned int getUseableNeighborFromSetCE(std::set<unsigned int> *beads_in_use,
                                           PointSetModel *pModel,
                                           unsigned int & selectedIndex);


    unsigned int getUseableNeighborWeighted(std::set<unsigned int> *beads_in_use,
                                                    PointSetModel *pModel,
                                                    unsigned int & selectedIndex,
                                                    std::mt19937 & gen
                                                    );

    float getProbabilityOfSelectedIndex(std::set<unsigned int> *beads_in_use,
                                                       PointSetModel *pModel,
                                                       unsigned int & selectedIndex);

    // same as the std::set versions above (same candidates, same order, same random draws), occupancy from the tracker
    unsigned int getUseableNeighborFromSet(const ContactTracker & occupancy, PointSetModel *pModel, unsigned int selectedIndex, std::mt19937 & gen);
    unsigned int getUseableNeighborWeighted(const ContactTracker & occupancy, PointSetModel *pModel, unsigned int selectedIndex, std::mt19937 & gen);
    float getProbabilityOfSelectedIndex(const ContactTracker & occupancy, unsigned int selectedIndex){
        return (float)occupancy.freeNeighbours(selectedIndex)/12.0f;
    }

    unsigned int removeFromPrSym(
            unsigned int const &removeMeSubUnitIndex,
            std::vector<unsigned int> & beadsInUse,
            unsigned int const &workingLimit,
            std::vector<unsigned int> & prBins,
            PointSetModel *pModel,
            PofRData *pData);


    unsigned int addToPrSym(unsigned int addMeSubUnitIndex, std::vector<unsigned int> & beadsInUse, unsigned int const &workingLimit, std::vector<unsigned int> & prBins, PointSetModel *pModel, PofRData *pData);

    unsigned int getViolations(std::vector<unsigned int> *subUnit_indices, const unsigned int indicesWorkingLimit, PointSetModel *pModel);
    unsigned int getViolationsFromSet(std::set<unsigned int> *subUnit_indices, std::vector<double> & contactsDistributionOfModel, unsigned int indicesWorkingLimit, PointSetModel *pModel);

    void addLatticPositionToModelDirect(std::vector<unsigned int> * pIndices,
                                        unsigned int * pWorkingLimit,
                                        std::vector<unsigned int>::iterator * pItIndex);

    void addToPrDirect(const unsigned int addMe,
                       std::vector<unsigned int> & beadsInUse,
                       const unsigned int upperLimit,
                       std::vector<unsigned int> & prBins,
                       PointSetModel * pModel,
                       PofRData * pData );

    void restoreAddingFromBackUpDirect(
            unsigned int * pWorkingLimit,
            std::vector<unsigned int> * pBinCountBackUp,
            std::vector<unsigned int> * pBinCount);

    void restoreRemovingLatticePointFromBackUpDirect(
            unsigned int * pWorkingLimit,
            std::vector<unsigned int> * pBinCountBackUp,
            std::vector<unsigned int> * pBinCount);

    void removeFromPrDirect(unsigned int removeMe,
                            std::vector<unsigned int> & beadsInUse,
                            const unsigned int upperLimit,
                            std::vector<unsigned int> & prBins,
                            PointSetModel * pModel,
                            PofRData * pData);

    void fillPrBinsAndAssignTotalBinDirect(PointSetModel * pModel, PofRData * pData);

    float calculateKLDivergenceAgainstPDBPR(std::vector<unsigned int> &modelPR, std::vector<double> &targetPR);

    void setContactsDistribution(std::vector<unsigned int> & contactsDistributionSeed);
    bool setAnchorPoints(std::string anchorFileName, std::string pdbFile, PointSetModel *pModel);

    bool canRemoveIfNotCenteredAnchor(unsigned int index);

    float connectivityPotentialPhases(unsigned int mainConnectivity);

    double estimateMagnitudeOfDifferenceContactsPotential(unsigned int workingLimit,
                                                          std::vector<unsigned int> & bead_indices,
                                                          std::vector<unsigned int> & binCount,
                                                          PointSetModel * pModel);
    /**
    *
    */
    inline void addLatticPositionToModel(std::vector<unsigned int> * pIndices,
                                         unsigned int * pWorkingLimit,
                                         std::vector<unsigned int>::iterator * pItIndex){


        //std::copy(pIndices->begin(), pIndices->end(), pBackUpState->begin()); // make backup
        // make the swap at the border (workingLimit)
        std::iter_swap(pIndices->begin() + *pWorkingLimit, *pItIndex); // this swaps to working position and changes backup
        // increment workingLimit to include new position
        *pWorkingLimit += 1;
        std::sort(pIndices->begin(), pIndices->begin() + *pWorkingLimit);
    }

    /**
     * addMe must be present in beadsInUse
     * pBin is a pointer to the vector of binned distances in Model
     * prBin is the vector holding counts per bin
     * upperLimit is usually the working Limit of the set
     */
    // direct mode (no stored bins): model and data used to bin distances on the fly; set by fillPrBinsAndAssignTotalBin
    PointSetModel * dmModel = nullptr; PofRData * dmData = nullptr;
    void directPr(const unsigned int bead, const unsigned int * ptr, const unsigned int upperLimit, std::vector<unsigned int> & prBins, int sign);
    inline void addToPr(const unsigned int addMe, const std::vector<unsigned int> & beadsInUse, const unsigned int upperLimit, const unsigned short int * const pBin, const unsigned int & totalBeadsInUniverse, std::vector<unsigned int> & prBins ){

        // beadsInUse must be sorted
        unsigned int row;
        unsigned int row2;


        unsigned int i=0;
        // add down column
        const unsigned int * const ptr = beadsInUse.data();
        if (pBin == nullptr){ directPr(addMe, ptr, upperLimit, prBins, +1); return; }   // universe too large for stored bins

        while(ptr[i] < addMe && i < upperLimit){
            row = ptr[i];
            row2 = (row*totalBeadsInUniverse - (row*(row+1)/2)) + (addMe - row);// to prevent underFlow subtract 1 last
            prBins[ *(pBin + row2 - 1 ) ]++;
            i++;
        }
        // out of first loop, i = addMe
        i++;
        // Add across row
        row2 = addMe*(unsigned int)totalBeadsInUniverse - addMe*(addMe+1)/2 - addMe;
        while (i < upperLimit){
            prBins[ *(pBin + (row2 + ptr[i]) - 1 ) ]++;
            i++;
        }
    }

    inline void restoreAddingFromBackUp(std::vector<unsigned int> * pIndices,
                                        const std::vector<unsigned int> * pBackUpState,
                                        unsigned int * pWorkingLimit,
                                        const std::vector<unsigned int> * pBinCountBackUp,
                                        std::vector<unsigned int>::iterator * pBinCountBegin){

        std::copy(pBackUpState->begin(), pBackUpState->end(), pIndices->begin());
        *pWorkingLimit -= 1;
        std::copy(pBinCountBackUp->begin(), pBinCountBackUp->end(), *pBinCountBegin); //copy to bin count
    }

    /**
     *
     */
    inline void removeLatticePositionToModelByIndex(
            std::vector<unsigned int> & bead_indices,
            std::vector<unsigned int> & pBinCount,
            unsigned short int * const pBin,
            unsigned int * pWorkingLimit,
            unsigned int totalBeadsInSphere,
            const unsigned int latticeIndexToRemove){

        const auto itIndex = bead_indices.begin() + latticeIndexToRemove;
        // remove original from P(r)
        // copy(beginBinCount, endBinCount, binCountBackUp.begin()); //copy to bin count
        removeFromPr(*itIndex, bead_indices, *pWorkingLimit, pBin, totalBeadsInSphere, pBinCount);
        // reduce the workingLimit
        // if wl = 10
        // 0 1 2 3 4 5 6 7 8 9 10
        // remove 4, wl-=1
        // 0 1 2 3 9 5 6 7 8 4 10
        // sort to 9
        // 0 1 2 3 5 6 7 8 9 4 10
        //
        *pWorkingLimit -= 1;
        // swap selected point to the workingLimit
        std::iter_swap(itIndex, bead_indices.begin() + *pWorkingLimit);
        // still need to sort, swap changes the order
        // to save some time, sort should only be from swapped point to workingLimit
        std::sort(bead_indices.begin(), bead_indices.begin() + *pWorkingLimit);
    }


    /**
      * requires a sorted beadsInuse vector
      * removeMe is the index of the bead from origination
    */
    inline void removeFromPr(const unsigned int removeMe, std::vector<unsigned int> & beadsInUse, const unsigned int upperLimit, unsigned short int * const pBin, const unsigned int & totalBeadsInUniverse, std::vector<unsigned int> & prBins ){
        // beads in Use is sorted
        unsigned int row;
        unsigned int row2;

        unsigned int i=0;

        //const int * ptr = &(beadsInUse.front());
        const unsigned int * ptr = beadsInUse.data();
        if (pBin == nullptr){ directPr(removeMe, ptr, upperLimit, prBins, -1); return; }   // universe too large for stored bins (as addToPr)

        while(ptr[i] < removeMe && i < upperLimit){
            row = ptr[i];
            row2 = (row*totalBeadsInUniverse - (row*(row+1)/2)) + (removeMe - row);// - 1;
            prBins[ *(pBin + row2 - 1 ) ]--;
            i++;
        }

        // when loop ends beadsInUse[i] => removeMe
        i++;
        // remove across row
        row2 = removeMe*totalBeadsInUniverse - removeMe*(removeMe+1)/2 - removeMe; // assume this is always positive
        while (i < upperLimit){
            //prBins[ *(pBin + row2 + beadsInUse[i] - 1 ) ]--;
            prBins[ *(pBin + (row2 + ptr[i]) - 1 ) ]--;
            i++;
        }
    }

    inline void restoreRemovingLatticePointFromBackUp(std::vector<unsigned int>::iterator * pBeginIt,
                                                      unsigned int * pWorkingLimit,
                                                      std::vector<unsigned int> * pBinCountBackUp,
                                                      std::vector<unsigned int>::iterator * pBinCountBegin){
        // value we want to recover is at wl = 9
        // wl += 1 => 10
        // 0 1 2 3 9 5 6 7 8 4 10
        // sort to wl
        // 0 1 2 3 4 5 6 7 8 9 10
        //
        *pWorkingLimit += 1;
        // if I have 5000 lattice points copy from backup is O(n) versus sorting to number of lattice points in working limit
        // sorting is n*log(n) with n = 200?  should be much smaller
        std::sort(*pBeginIt, *pBeginIt+*pWorkingLimit); // swapped index is at workingLimit
        std::copy(pBinCountBackUp->begin(), pBinCountBackUp->end(), *pBinCountBegin); //copy to bin count
    }

    /**
   *
   * Average Contacts per bin
   * @param distribution
   * @return
   */
    inline double calculateAvgContactsPotential(std::vector<unsigned int> &binCount, unsigned int wl) {

        double avgCon = 2.0*binCount[0]/(float)wl;
        //double diff = 10.0*exp(-avgCon/1.7);

        double ratio = 5.345392309/avgCon;
        double r6 = ratio*ratio*ratio*ratio*ratio*ratio;
        double diff = r6*r6 - r6;

//        if (avgCon < targetContacts){ // lower bound, can't be less than
//            diff = (avgCon-targetContacts);
//            diff *= diff;
//        } else {
//            diff = 0;
//        }

        return diff + 0.25;
    }

    double calculateAvgContactsPotential(double avgCon) {

        // double ratio = 4.89994294978/avgCon;
        // double r6 = ratio*ratio*ratio*ratio*ratio*ratio;
        // double diff = r6*r6 - r6;
        //
        // return diff + 0.25;
        return avgCon;
    }


    /**
       *
       * calculate Kulback Liebler divergence of contacts distribution
       * @param distribution
       * @return
       */
    inline double calculateKLDivergenceContactsDistribution(std::vector<double> &distribution) {

        double kl=0.0, totalCounts = 0.0, avg = 0.0;
        for(unsigned int i=0; i< 13; i++){
            totalCounts += distribution[i];
            avg += i*distribution[i];
        }

        double avgCon = avg/totalCounts;
        double diff = 0, baseline = 0.000001;

        if (avgCon < targetContacts){ // lower bound, can't be less than
            diff = (avgCon-targetContacts);
            diff *= diff;
            diff += baseline;
        } else {
            double slope = -0.001*baseline/(12.0 - targetContacts); // drop tenth of baseline over 12 units
            double intercept = baseline - slope*targetContacts;
            diff = slope*avgCon + intercept;
        }

        return diff;
    }

 /**
  *
  */
     void removeLatticePositionToModel(
            std::vector<unsigned int> & bead_indices,
            std::vector<unsigned int> & pBinCount,
            unsigned short int * const pBin,
            unsigned int * pWorkingLimit,
            unsigned int totalBeadsInSphere,
            const unsigned int * pLatticePointToRemove){

        auto pBeginIt = bead_indices.begin();
        auto itIndex = std::find(pBeginIt, pBeginIt + *pWorkingLimit, *pLatticePointToRemove);
        // remove original from P(r)
        // copy(beginBinCount, endBinCount, binCountBackUp.begin()); //copy to bin count
        removeFromPr(*pLatticePointToRemove, bead_indices, *pWorkingLimit, pBin, totalBeadsInSphere, pBinCount);
        // reduce the workingLimit
        // if wl = 10
        // 0 1 2 3 4 5 6 7 8 9 10
        // remove 4, wl-=1
        // 0 1 2 3 9 5 6 7 8 4 10
        // sort to 9
        // 0 1 2 3 5 6 7 8 9 4 10
        //
        *pWorkingLimit -= 1;
        // swap selected point to the workingLimit
        std::iter_swap(itIndex, pBeginIt + *pWorkingLimit);
        // still need to sort, swap changes the order
        // to save some time, sort should only be from swapped point to workingLimit
        std::sort(pBeginIt, pBeginIt + *pWorkingLimit);
    }

    /*
    *
    *
    *
    */
    unsigned int removeLatticePositionToModelSym(
            std::vector<unsigned int> & bead_indices,
            std::vector<unsigned int> & modelPrBins,
            unsigned int * pWorkingLimit,
            const unsigned int * pLatticePointToRemove,
            PointSetModel * pModel,
            PofRData *pData){
        auto pBeginIt = bead_indices.begin();
        auto itIndex = std::find(pBeginIt, pBeginIt + *pWorkingLimit, *pLatticePointToRemove);
        // remove original from P(r)
        // copy(beginBinCount, endBinCount, binCountBackUp.begin()); //copy to bin count
        unsigned int violations = removeFromPrSym(*pLatticePointToRemove, bead_indices, *pWorkingLimit, modelPrBins, pModel, pData);
        // reduce the workingLimit
        // if wl = 10
        // 0 1 2 3 4 5 6 7 8 9 10
        // remove 4
        // 0 1 2 3 9 5 6 7 8 4 10
        //
        // 0 1 2 3 5 6 7 8 9 4 10
        //
        *pWorkingLimit -= 1;
        // swap selected point to the workingLimit
        std::iter_swap(itIndex, pBeginIt + *pWorkingLimit);
        // still need to sort, swap changes the order
        // to save some time, sort should only be from swapped point to workingLimit
        // std::sort(pBeginIt, pBeginIt + *pWorkingLimit);
        return violations;
    }

    // coupon collector's problem
    unsigned int getCoupons(unsigned int numberOfPoints){
        auto couponbase = (double) numberOfPoints;
        return (unsigned int)(couponbase*std::log(couponbase) + 0.5772156649*couponbase + 0.5);
    }

    /**
     * mean contact potential over the beads in use (full recount). The potential is contactCost() in AnnealTrackers.h;
     * the annealing loops use ContactTracker::energy(), which returns the same value incrementally.
     */
    double calculateNumberOfPairwiseContacts(
        unsigned int workingLimit,
        PointSetModel *pModel,
        std::set<unsigned int> &beads_in_use_tree,
        std::vector<unsigned int> & bead_indices) {

        double tempAverageContacts=0;
        for (unsigned int i=0; i<workingLimit; i++){
            tempAverageContacts += contactCost(numberOfContactsFromSet(&beads_in_use_tree, pModel, bead_indices[i]));
        }
        return tempAverageContacts/(double)workingLimit;
    }

};


#endif //IKETAMA_ANNEAL_H
