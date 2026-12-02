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
// GasMD: off-lattice shape modelling as a cooling gas of atoms with velocities (ikeTama --gasMD).
//
// N atoms (N = fraction x Porod count, the ikeTama bead convention) of unit mass start as a hot gas inside the sphere
// of diameter dmax, each with a Maxwell-Boltzmann velocity, and move by Langevin dynamics (BAOAB integrator) under
//
//   U = sum over pairs of a Lennard-Jones potential                 (well depth 1, minimum at d0, cut at 2.5 s)
//     + lambda x N x ln(S + floor)                                 (the data energy)
//     + w_h x N x max(0, V_hull / (1.3 Vp) - 1)^2                  (hull phase, until released)
//     - G(t) x sum over all pairs 1 / sqrt(r^2 + d0^2)             (optional long-range attraction, off by default)
//     + soft spherical wall at 0.65 dmax
//
// d0 is set so that the close-packed solid of N atoms fills the Porod volume. S is ikeTama's real-space P(r) score on
// a smoothed histogram (each pair distance shared between the two nearest bin centres), so every atom feels the exact
// gradient of the fit. The logarithm follows relative improvements of the fit down to the floor, below which the pull
// stops growing (the data's resolution; it also keeps the dynamics stable). The hull force acts on the hull vertices
// (exact gradient of the hull volume, qhull).
//
// Three phases:
//   cool    temperature falls geometrically from T0 (a gas, above the LJ critical point ~1.3) to T1 (a solid). The hull
//           restraint shapes the condensing gas and is released once there is one body within 1.05 x the cap, or at
//           hullReleaseBy of the cooling. Low friction keeps the atoms' momentum: they carry over barriers. Once one
//           cluster holds most atoms, the others are pulled towards it (capture): P(r) alone cannot tell one body from
//           a body plus fragments.
//   refine  an anneal: reheated to refineT0 (soft enough to reshape) and cooled geometrically to T1, with a lower floor
//           and the data force every step; atoms are added (next to the surface) and removed (loosely bound ones) by
//           Metropolis moves at the current temperature, within a band around the starting number
//   quench  damped dynamics at T = 0: the model is a local minimum, not a thermal snapshot
//
// The data force changes slowly and, while cooling, is applied as an impulse every dataEvery steps (multiple time
// stepping). The model is the largest cluster of the final state.
#ifndef IKETAMA_GASMD_H
#define IKETAMA_GASMD_H

#include <vector>
#include <string>
#include <array>
#include <random>
#include <cstdint>

class PofRData;

struct GasMDParams {
    int kernel = 1;               // model histogram kernel: 1 linear (hat), 2 quadratic B-spline (continuous data force)
    float minRadiusBins = 0.0f;   // > 0: the pair spacing d0 is at least 2 x this x bin width (a hard radius under the soft one)
    unsigned long cullEvery = 0;  // block cull (see run): interval in steps (0: off)
    float cullFrac = 0.05f, cullFrom = 0.1f, cullUntil = 0.8f, cullTol = 0.1f;
    unsigned int cullMin = 4;
    float targetRadiusBins = 0.495f; // rescaled cull: the cull stops where the pair size would pass 2 x this x bin width
                                     // (0.495: diameter 0.99 bin width), i.e. at nTarget = sqrt(2) Vp (atomScale / (2 r bw))^3
                                     // atoms; with cull and atoms = 0 the run starts from cullStart x nTarget (0: no cap)
    float cullStart = 1.75f;
    bool regrow = false;          // at the cap (or with no room to cull): each cull puts the same number of new atoms back, one
                                  // pair spacing from random atoms where there is room (mostly the surface); kept if log S
                                  // (averaged as for the cull) is no worse than regrowTol above the last kept state
    float regrowTol = 0.0f;
    // resolution ladder (GasMD::ladder): the P(r) is first fitted with ladderStart Shannon channels (bin width Dmax /
    // channels, beads 0.99 bin width across), then the channels grow by ladderStep up to the data's own; each level
    // starts from the last level's model, filled up with new beads to ladderGrow x its cap, warmed to ladderT0 and
    // cooled over ladderSteps (0: 500 x ladderStart^2) with the cull. channels > 0: this run's bin width (kernel 2)
    float channels = 0.0f;
    unsigned int ladderStart = 0, ladderStep = 3;
    unsigned long ladderSteps = 0;
    float ladderT0 = 0.6f, ladderGrow = 1.0f;
    // final cull (ladder): after the last level, one more stage at the data resolution with the atom size fixed at
    // targetRadiusBins (no rescaling: the body thins rather than growing its atoms) and the cull on, finalCullFrac per cull
    // late cull (ladder): in the last ladderCullLast levels the atom size is fixed at targetRadiusBins (no rescaling) and
    // the cull thins the body by the data, from ladderCullFrom of each level's cooling (cold enough that the fit
    // reference is not a warm one), finalCullFrac per cull, kept within finalCullTol; the next level keeps the thinning
    unsigned int ladderCullLast = 0;
    float ladderCullFrom = 0.5f;
    bool finalCull = false;
    float finalCullFrac = 0.05f, finalCullTol = 0.2f;
    // partner attraction scaled down while hot: x 1 / (1 + (T / partnerT)^2) (0: off); weak while the gas is a liquid,
    // so the data rather than surface tension sets the outline, full strength as it freezes
    float partnerT = 0.0f;
    // degassing bubbles: in the cull window, when there is nothing to cull, every cullEvery steps a bubble forms at a
    // random atom: for bubbleSteps steps every atom within bubbleRadius x d0 is pushed radially outward with
    // bubbleForce x (1 - r/R) (well depths / s); the result is kept if the averaged log S is no worse than bubbleTol above
    // the last kept state, else restored
    bool bubble = false;
    float bubbleRadius = 2.5f, bubbleForce = 20.0f, bubbleTol = 0.1f;
    unsigned int bubbleSteps = 50;
    unsigned int bubblePer = 0;   // bubbles per event = ceil(N / bubblePer) at random atoms, so the frequency grows with the
                                  // atom count (0: one bubble per event)
    bool cull = false;            // the cull protocol: interval coolSteps/60, anchored, tolerance 0.5, one body, start and cap
                                  // from targetRadiusBins (explicit cullEvery / cullTol still win)
    float finalRadiusBins = 0.0f; // after the cull (cullUntil): the pair size relaxes to 2 x this x bin width and stays fixed
                                  // for the rest of the cooling (equilibration) and the refinement (0.495: diameter 0.99 bin width); 0: off
    bool cullAnchor = false;
    bool cullConnected = false;   // also restore when the body is in more than one piece after re-equilibration      // compare every cull with the fit of the first (full) set, not the last kept one
    float softEndBins = 0.0f;     // > 0 (well potential): the soft radius shrinks over the cooling from its start to
                                  // 2 x this x bin width, whatever the number of atoms (0: off)
    bool well = false;            // pair potential: hard core (2 x minRadiusBins x bin width) + flat well out to d0 (soft radius)
    bool rescale = true;              // pair size follows N to fill the Porod volume (default; --gmdNoRescale for a fixed size)
    unsigned int rescaleSteps = 300;  // rescale: the pair size relaxes to its new value over about this many steps (1: at once)
    bool addInside = false;       // add moves may start from any atom (default: atoms with at most 8 contacts)
    float muStart = -1e9f;        // > -1e8: mu fades linearly from muStart to mu over the cooling         // the pair size follows the number of atoms (solid fills the Porod volume); data weight
                                  // and add/remove band refer to the Porod count fraction x Vp / v (not the start)
    unsigned int atoms = 0;       // number of atoms (0: fraction x Porod count)
    float fraction = 0.3f;        // atoms = fraction x Porod count (Porod volume / ikeTama bead volume)
    float radiusBins = 0.0f;      // atom radius = radiusBins x bin width (e.g. 0.495: diameter 0.99 bin width); 0: off
    bool latticeSize = false;     // atom diameter d0 = 2 x the lattice bead radius (bin width x sqrt(3)/6), as the lattice models
    float atomScale = 1.0f;       // pair minimum d0 = atomScale x the spacing at which N close-packed atoms fill the Porod volume
                                  // (< 1: smaller atoms, which must form an open network to fill the volume)
    unsigned long coolSteps = 0;       // MD steps while the temperature falls (0: automatic, 500 x n_s^2 with n_s = Dmax / bin width)
    unsigned long holdSteps = 0;       // 0: automatic, coolSteps / 20 (at least 1000). Refinement: MD steps at the final temperature (add/remove on, no hull, lower floor)    // MD steps at the final temperature
    // transition hold: the cooling pauses for transHold steps at transT (the clock of the cooling stops: hull release,
    // gravity and every other cooling-fraction rule see the same schedule, only later). transT <= 0 with transHold > 0:
    // found by GasMD::condense from a pilot cooling (the temperature halfway down the drop in log S)
    unsigned long transHold = 0;
    float transT = 0.0f;
    bool pilot = false;           // stop after the cooling (no refinement, no quench): records the score trace
    // sawtooth cooling: the cooling is split into sawCycles cycles; cycle c jumps to T0 x sawDecay^c and cools to T1
    // (geometrically), so each reheat is gentler than the last (0 or 1: a single cooling)
    float melt = 0.0f;            // melt-then-freeze: the first melt share of the cooling is held at T0 (a liquid: the atoms swap
                                  // neighbours), the rest cools geometrically to T1 (0: cool from the start)
    unsigned int sawCycles = 0;
    float sawDecay = 0.85f;
    float T0 = 2.0f;              // starting temperature (Lennard-Jones units: well depth = 1)
    float T1 = 0.05f;             // final temperature
    float dataWeight = 1.0f;      // lambda: data energy = lambda x N x ln(S + scoreFloor)
    double scoreFloor = 1.0e-6;   // below this the fit stops pulling harder (the data's resolution): cohesion shapes the details
    float friction = 0.5f;        // Langevin friction, per unit time (time unit: s x sqrt(m / well depth))
    float dt = 0.005f;            // time step, in time units
    unsigned int dataEvery = 4;   // recompute the data force every this many steps
    float contactRange = 1.3f;    // contact (clusters, contacts per atom) within contactRange x d0
    float gravity = 0.0f;         // softened 1/r attraction between all atoms (pulls droplets together), in well depths
                                  // per atom at the data Rg; fades to 0 over the cooling, off while holding
    float capture = 2.0f;         // once most atoms are one body, atoms of the other clusters are pulled towards the nearest
                                  // atom of the body with this force (well depths / s); 0: off
    unsigned int captureEvery = 20;    // steps between cluster updates for the capture force
    // partner attraction (cooling): each atom is pulled with partnerForce (well depths / s) towards `partners` partner
    // atoms, the mean of the unit vectors to them; the partners are redrawn every partnerEvery steps, for each atom
    // either its nearest atoms (with probability partnerNear) or a random set of the gas. The pull is discounted
    // linearly with the atom's smooth contact count c, max(0, 1 - c/partnerMin): satisfied atoms feel none (0: off)
    unsigned int partners = 0;
    float partnerForce = 1.0f;
    float partnerNear = 0.5f;
    unsigned int partnerEvery = 200;
    float partnerMin = 6.0f;
    // coordination relaxed at the end: over the last coordRelax share of the refinement the weight fades linearly to 0,
    // and the quench runs without it (0: on to the end)
    float coordRelax = 0.0f;
    // contact count range (in d0): full weight within coordInner, fading to 0 at coordOuter (at most the pair cut-off)
    float coordInner = 1.2f, coordOuter = 1.5f;
    float partnerRefine = 0.0f;   // in the refinement anneal: partner attraction at this share of partnerForce (0: cooling only)
    // hull phase: the convex hull of the atoms is restrained to hullRatio x Porod volume with
    // hullWeight x N x max(0, V/(hullRatio Vp) - 1)^2 (force on the hull vertices, exact gradient of the volume);
    // released (scaled by hullRelease) once there is one body inside 1.05 x the cap, or at hullReleaseBy of the cooling
    float hullWeight = 10.0f;     // well depths (0: no hull phase)
    float hullRatio = 1.3f;
    float hullReleaseBy = 0.7f;
    float hullRelease = 0.0f;
    // refinement (holdSteps at T1): atoms are added and removed by Metropolis moves at the current temperature
    float refineT0 = 0.4f;        // refinement anneal: reheat to refineT0 and cool geometrically to T1 (<= T1: held at T1)
    double refineFloor = 1.0e-7;  // score floor during the refinement (finer detail from the data; data force every step)
    float exchange = 0.02f;       // add/remove attempts per event, as a share of the atoms (0: off)
    unsigned int exchangeEvery = 100;  // MD steps between add/remove events
    float band = 0.1f;            // atoms stay within (1 +- band) x the starting number
    float mu = 0.0f;              // chemical potential (well depths): > 0 favours adding atoms
    float exchangeCool = 0.0f;    // > 0: add/remove also in the cooling, from this share of it on (0: refinement only)
    bool exchangeData = false;    // add/remove judged by the data term and mu only (no Lennard-Jones binding): the data sets the number
    bool exchangeConnected = false;   // no removal that would split the atom's body (as the lattice connectivity)
    unsigned int addTries = 1;    // add move: random directions tried for a free spot next to the chosen surface atom
    bool exchangeAny = false;     // any atom may be removed (default: atoms with at most 4 contacts)
    // valence-limited attraction: an atom is attracted only to its `valence` nearest atoms (its satisfaction group;
    // an incomplete group reaches out to the Lennard-Jones cutoff); other pairs only repel (0: plain Lennard-Jones)
    unsigned int valence = 0;
    // U-shaped coordination potential: coordWeight x sum over atoms of (coordMin - c)^2 below coordMin and
    // (c - coordMax)^2 above coordMax (coordMax 0: no upper wall); c is a smooth contact count (1 within 1.2 d0,
    // cosine switch to 0 at 1.5 d0). Drives poorly connected atoms (1 or 2 neighbours) to condense locally.
    float coordWeight = 0.0f;
    float coordMin = 4.0f;
    float coordMax = 0.0f;
    bool coordDelay = false;      // hold the coordination potential off until the hull restraint is released, then ramp it in
    unsigned long coordRamp = 2000;    // MD steps of the ramp
    // fade-out removal during the refinement: a group of the most loosely bound atoms (fadeShare x N) fades out of the
    // P(r) and the pair forces over fadeSteps while the body relaxes around it, then is removed with the Metropolis
    // rule on the change of potential energy (minus fadeBias per atom); a rejected group fades back in (0: off)
    float fadeShare = 0.0f;
    unsigned int fadeSteps = 150;
    float fadeBias = 0.0f;
    // search during the refinement (adaptive simulated annealing): every searchEvery steps, searchShare x N Metropolis
    // relocations of loosely bound atoms (fewest contacts) to free sites next to surface atoms, on the change of total
    // potential energy, at a search temperature adapted to keep the acceptance near searchAccept for the first
    // searchHold of the refinement, then cooled geometrically to ~0 (0: off)
    float searchShare = 0.0f;
    unsigned int searchEvery = 20;
    float searchAccept = 0.44f;
    float searchHold = 0.7f;
    // relocation in the refinement: every searchEvery steps, relocateShare x N Metropolis moves of random atoms to free
    // sites next to surface atoms, at the current MD temperature (no adaptive temperature; 0: off)
    float relocateShare = 0.0f;
    bool relocateLoose = false;   // pick the atoms to move from the quarter with the fewest contacts (default: any atom)
    // jump-and-relax (hybrid Monte Carlo) in the refinement: jumpAtoms atoms (any, or loose ones with relocateLoose) are
    // moved to the most enclosed of 12 free sites next to the surface, the body relaxes for jumpRelax MD steps, and the
    // jump is kept by the Metropolis rule on the change of potential energy at the MD temperature, otherwise the
    // positions and velocities before the jump are restored (0: off)
    unsigned int jumpRelax = 0;
    unsigned int jumpAtoms = 1;
    // start from these positions (centred) instead of a gas: no cooling, the run is the refinement and the quench
    std::vector<std::array<float,3>> start;
    unsigned long quenchSteps = 1000;  // final energy minimisation: damped dynamics at T = 0
    float quenchFriction = 5.0f;
    float maxDataForce = 50.0f;   // cap on the data force on one atom (well depth / s)
    unsigned long seed = 1;
    unsigned int snapshots = 0;   // record this many evenly spaced snapshots (0: none), for animations
    unsigned int reports = 20;    // progress lines
    bool verbose = true;
};

struct GasMDSnapshot {
    unsigned long step = 0;
    double temperature = 0, kinetic = 0, score = 0;
    unsigned int clusters = 0;
    double contactsPerAtom = 0, rg = 0, binWidth = 0;
    std::vector<std::array<float,3>> positions;
};

struct GasMDResult {
    std::vector<std::array<float,3>> positions;   // the model: largest cluster of the final state, centred
    std::vector<std::array<float,3>> allPositions;   // every atom of the final state, same centring (to continue a run)
    double score = 0;             // ikeTama's P(r) score (hard bins) of the model
    double smoothScore = 0;       // the smoothed score of the final state
    unsigned int nTarget = 0, startN = 0, finalN = 0, clusters = 0, added = 0, removed = 0, faded = 0, fadeRejected = 0;
    unsigned long searchTried = 0, searchAccepted = 0, relocTried = 0, relocAccepted = 0, jumpTried = 0, jumpAccepted = 0;
    double jumpMeanDU = 0;                      // mean relaxed energy change of the jumps
    double relocDownhill = 0;                   // total energy gained by accepted relocations
    double searchTemperature = 0;               // search temperature at the end of its adaptive stage
    double hullOverPorod = 0, releasedAt = -1;   // hull of the model / Porod volume; cooling fraction at the hull release (-1: never)
    double contactsPerAtom = 0, rg = 0, seconds = 0, d0 = 0, s = 0, wallRadius = 0;
    GasMDParams params;
    std::string dataFile;
    double dataRg = 0, dmax = 0, porodVolume = 0, binWidth = 0;
    unsigned int bins = 0;
    std::vector<unsigned int> contactHistogram;
    std::vector<GasMDSnapshot> snapshots;
    unsigned int cullAccepted = 0, cullRejected = 0, culled = 0, regrowAccepted = 0, regrowRejected = 0, regrown = 0, bubbleAccepted = 0, bubbleRejected = 0, bubbles = 0;
    std::vector<std::array<double,3>> trace;    // cooling: (step, T, smoothed score S) every 20 steps
    double transT = 0, transHigh = 0, transLow = 0;   // transition hold: temperature, log10 S plateaus above and below it
    unsigned long transStep = 0;                // step of the cooling clock at which the hold started
    unsigned long fixStep = 0;                  // finalRadiusBins: step at which the pair size was fixed (0: never)
};

struct GasMDTransition {
    bool found = false;
    double T = 0, logHigh = 0, logLow = 0;      // halfway temperature; running-median log10 S of the gas and of the condensed state
    unsigned long step = 0;
};

class GasMD {
public:
    GasMD(PofRData *data, GasMDParams params);
    GasMDResult run();
    // the condensation transition in a cooling's score trace: running median (+-window steps) of log10 S, the gas level
    // (at the start) and the condensed level (the lowest median); the transition is where the median first falls halfway
    static GasMDTransition transition(const GasMDResult & r, unsigned long window = 500);
    // run with the transition hold: a pilot cooling (same seed) finds transT when it is not given, then the full run
    static GasMDResult condense(PofRData *data, GasMDParams params);
    // resolution ladder (see ladderStart): one run per level, the snapshots of all levels in the final result
    static GasMDResult ladder(PofRData *data, GasMDParams params);
    static void writePDB(const GasMDResult & r, const std::string & filename, const std::string & remark = "");
    static void writeFrames(const GasMDResult & r, const std::string & filename);   // snapshots, one MODEL each

    // ---- exposed for tests
    void setPositions(const std::vector<double> & xyz);           // 3N coordinates (Angstroms)
    unsigned int atoms() const { return n; }
    double pairEnergy(std::vector<double> * forces);              // Lennard-Jones energy (and forces, added)
    double dataEnergy(std::vector<double> * forces);              // lambda N ln S (and forces, added), exact
    double smoothScore();                                         // S of the current positions
    double hardScore();                                           // ikeTama's score of the current positions
    float getD0() const { return d0; }
    float getS() const { return s; }

private:
    PofRData *pData;
    GasMDParams p;
    std::mt19937 gen;

    unsigned int n = 0, maxbin = 0, zeroBin = 0, scoreBins = 0, nPorod = 0, nTarget = 0;
    double muNow = 0, dHard = 0, wTail = 0;
    double vpStore = 0;   // scoreBins: bins in the score (zeroBin, +1 with the B-spline kernel)
    float d0 = 0, s = 0, rcut = 0, wallR = 0, binWidth = 0, invBin = 0;
    std::vector<double> x, v, fPair, fData, fCap;    // 3N each
    std::vector<double> wgt;                         // per-atom weight in the pair forces and P(r) (1; between 0 and 1 while fading)
    std::vector<int> bonds;                          // valence: the nearest atoms of each atom (valence slots, -1 empty)
    void updateBonds();
    bool bonded(int i, int j) const;
    std::vector<float> target;                       // data probability per bin (maxbin, zero beyond zeroBin)

    // cell list for the pair potential and contacts
    float cellSize = 0, origin = 0; int nc = 0;
    std::vector<int> head, next;
    void buildCells(float size);

    // the smoothed histogram and the hard (ikeTama) histogram in one pass over all pairs; with forces, the data force
    // is computed from the coefficients of the previous pass when lagged is set (one pass instead of two)
    void histograms(std::vector<double> & smooth, std::vector<unsigned int> * hard, std::vector<double> * forces, const std::vector<double> * coeff);
    double scoreOf(const std::vector<double> & h) const;
    void coefficients(const std::vector<double> & h, double S, std::vector<double> & a) const;
    std::vector<double> coeff;                       // dE_data/dh per bin, from the last data pass
    double lastS = 0;
    unsigned int nRef = 0;                           // starting atoms: data energy prefactor (fixed when atoms are added or removed)
    double floorNow = 0;                             // score floor in use
    unsigned int lastClusters = 0;
    double coordNow = 0;                             // coordination potential weight in use
    double relocPair = 0, relocCoord = 0, relocData = 0; long relocN = 0;   // energy changes of proposed relocations/search moves
    unsigned long exTried[2] = {0,0}, exNoCandidate[2] = {0,0}, exClash = 0, exSplit = 0, exBand[2] = {0,0};   // add/remove statistics
    double exSumDE[2] = {0,0};
    double gravityNow = 0;                           // the 1/r attraction constant now (0 in tests)

    double wallEnergy(std::vector<double> * forces) const;
    unsigned int clusterLabels(std::vector<int> & label, std::vector<unsigned int> & contacts);
    unsigned int updateCapture(double strength);    // returns the size of the largest cluster
    std::vector<int> partnerIdx;                     // partners x N partner atoms (cooling)
    std::vector<double> fPart;                       // partner attraction, held between updates (3N)
    void smoothContacts(std::vector<double> & c);   // smooth contact count of each atom (as the coordination potential)
    void updatePartners(bool redraw, double strength);
    double pairEnergyOf(const double * y, int skip) const;   // pair energy of a point with all atoms (brute force)
    void binShare(double d, double w, std::vector<double> & h) const;   // add a distance (weight w) to a smoothed histogram
    unsigned int exchangeMoves(double T, std::vector<double> & h, unsigned int & added, unsigned int & removed);
    bool hollowSite(unsigned int i, const std::vector<unsigned int> & cont, double * y);   // free site next to the surface, most enclosed of 12
    unsigned int searchMoves(double Ts, std::vector<double> & h, unsigned int & tried, std::vector<double> * uphill = nullptr,
                             bool anyAtom = false, float share = -1.0f);
public:
    double hullVolume(std::vector<double> * grad);            // convex hull volume (and its gradient, added) of the atoms
    double hullEnergy(std::vector<double> * forces, double weight);   // hull restraint energy (and forces, added)
    double coordEnergy(std::vector<double> * forces);         // coordination potential (and forces, added)
private:
    double radiusOfGyration(const std::vector<unsigned int> * subset = nullptr) const;
    void removeDrift();
};

#endif
