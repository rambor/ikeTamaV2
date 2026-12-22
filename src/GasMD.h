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
// GasMD: the off-lattice stage of the hybrid (ikeTama --gasMD).
//
// The hybrid (main.cpp) builds lattice models at coarse resolution; GasMD takes the last one to the data's resolution
// as a cooling liquid of beads. N = fraction x Porod count beads of one size (sizeRatio < 1: half of them, at random,
// larger by 1 / sizeRatio, with the same total bead volume) start from the lattice model (thinned at random or filled
// next to it to reach N) at a melt temperature, and move by Langevin dynamics (BAOAB) under
//
//   U = lambda x N x ln(S + floor)                    the data: S = misfit of the smoothed model histogram to the plain
//                                                     P(r) bin areas, generalized Kullback-Leibler (default) or squared
//     + emptyWeight x N x sum_k (1 - h_k)^2, h_k < 1  every bin up to dmax keeps at least one pair
//     + WCA hard core between beads                   no overlap, no attraction
//     + K x sum_k (rho_(k) / m - q_k)^2               the library histogram of local density
//     + K x sum_k (c_(k) / mean(c) - p_k)^2           (contacts) the contact-count target, GasMDContacts.inc
//     + soft spherical wall at 0.65 dmax
//
// rho_i is the bead volume within 3 s of bead i (weight 1 up to 1.5 s, a cosine switch to 0 at 3 s); rho_(k) is the
// k-th smallest, m the model's own median, and q_k the quantile (k + 1/2) / N of rho / median in hard-sphere fills of
// 3859 structures (src/GasMDHistogram.inc, interpolated in log N). The histogram constrains only the shape of the
// distribution of local density (a protein's low-density tail of surface, clefts and thin lobes is expected), not its
// scale: no density is imposed, the data set the size and the shape. K = the starting body's median / 2. The contact
// count c_i is the number of beads within 1.15-1.45 x the summed radii (cosine switch); its target p_k comes from bead
// models fitted at fixed N to the P(r) of 80 structures.
//
// The smoothed histogram shares each pair distance between the two nearest bin centres and weighs each pair by the
// product of its beads' volumes, so the data force is the exact gradient; it is capped per bead and applied every
// dataEvery steps (multiple time stepping). Once most beads form one body, beads of other pieces are pulled towards it
// (capture). The temperature falls geometrically from T0 to T1 over coolSteps and holds for holdSteps (longer, up to
// twice, until the model is one piece). The model is the largest piece (contact within contactRange x d0) at the end.
//
// Last-bin check (always on): ikeTama's hard bins need a pair beyond (zeroBin - 1) x bin width, which the smoothed
// histogram cannot see (a pair just short of it is shared into the last bin). When the longest pair is short, its two
// ends are pushed apart (reachPush); with a free bead count the last bead keeping such a pair is never removed.
//
// Options (defaults: fixed N, no spring; validated Dec 21 on BSA, dsDNA and 30S with sizeRatio 0.8 and contacts):
//   freeN   while the gas cools, beads are added and removed by Metropolis on the fit (tryBeadChanges), between nMin
//           and nMax x the starting count
//   anchor  dmax spring: the two beads farthest apart at the start are held at dmax (springEnergy); never removed
//
// Experiment hooks read from the environment (not for production runs): GMD_HALFBIN (bead radius 0.495 x bin width
// instead of the lattice bead), GMD_COOL (overrides coolSteps).
#ifndef IKETAMA_GASMD_H
#define IKETAMA_GASMD_H

#include <vector>
#include <string>
#include <array>
#include <random>
#include <cstdint>

class PofRData;

struct GasMDParams {
    float fraction = 1.0f;        // beads = fraction x Porod count (Porod volume / ikeTama bead volume)
    float anchor = 0.0f;              // optional dmax spring: stiffness x 1/s^2 holding the two beads farthest apart at the start at dmax (0: off; 20 tested)
    bool freeN = false;               // optional free bead count while cooling (default: fixed N)
    float nMin = 0.6f, nMax = 1.2f;   // free bead count limits x the starting count (floor 0.6 by default, adjustable, e.g. down to 0.4)
    unsigned long coolSteps = 60000;   // MD steps while the temperature falls
    unsigned long holdSteps = 3000;    // MD steps at the final temperature
    float T0 = 0.6f;              // melt temperature of the lattice model (hard-core energy units)
    float T1 = 0.2f;              // final temperature
    float dataWeight = 1.0f;      // lambda: data energy = lambda x N x ln(S + scoreFloor)
    std::string divergence = "kl";   // P(r) misfit S: kl (generalized Kullback-Leibler) or squared (sum of squares / bin width)
    double scoreFloor = -1.0;     // below this the fit stops pulling harder (the data's resolution); < 0: 1e-4 for kl, 1e-6 for squared
    float emptyWeight = 100.0f;   // empty bins up to dmax: emptyWeight x N x sum (1 - h_k)^2 where h_k < 1
    std::string histogram = "library";   // local-density target: library (default); experiments: gaussian (the library's median and SD), none
    bool contacts = false;        // ranked target for the contact count relative to the model's mean (GasMDContacts.inc; on in the validated setting)
    float sizeRatio = 1.0f;       // one bead size; < 1: two sizes, half the beads with diameter d0 / sizeRatio (0.8: the mixed mode)
    float friction = 0.5f;        // Langevin friction, per time unit (time unit: s x sqrt(m / energy unit))
    float dt = 0.005f;            // time step, in time units
    unsigned int dataEvery = 4;   // recompute the data force every this many steps
    float maxDataForce = 2.5f;    // cap on the data force on one bead (energy units / s)
    float contactRange = 2.0f;    // contact (pieces, contacts per bead) within contactRange x d0: a random liquid is one piece at 2 d0
    float capture = 2.0f;         // beads of other pieces are pulled towards the nearest bead of the body (energy units / s; 0: off)
    unsigned int captureEvery = 20;    // steps between updates of the pieces
    std::vector<std::array<float,3>> start;   // the lattice model (required)
    unsigned long seed = 1;
    unsigned int snapshots = 0;   // record this many evenly spaced snapshots (0: none), for animations
    unsigned int reports = 20;    // progress lines
    bool verbose = true;
};

struct GasMDSnapshot {
    unsigned long step = 0;
    double temperature = 0, kinetic = 0, score = 0;
    unsigned int clusters = 0;
    double contactsPerAtom = 0, rg = 0;
    std::vector<std::array<float,3>> positions;
};

struct GasMDResult {
    std::vector<std::array<float,3>> positions;   // the model: largest piece of the final state, centred
    std::vector<float> radii;                     // bead radius of each model bead
    std::vector<float> frameRadii;                // bead radius of every bead, in snapshot order (frames B column)
    double score = 0;             // ikeTama's P(r) score (hard bins) of the model
    double smoothScore = 0;       // the smoothed score of the final state
    unsigned int startN = 0, finalN = 0, clusters = 0;
    double contactsPerAtom = 0, rg = 0, seconds = 0, d0 = 0, s = 0, wallRadius = 0, startMedianRho = 0, medianRho = 0;
    GasMDParams params;
    std::string dataFile;
    double dataRg = 0, dmax = 0, porodVolume = 0, binWidth = 0;
    unsigned int bins = 0;
    std::vector<unsigned int> contactHistogram;
    unsigned int emptyBins = 0;   // bins up to dmax without a model distance (hard histogram), at the end
    double longestPair = 0;       // the longest bead pair at the end (Angstroms; the last-bin check keeps it beyond lastBinReach)
    double lastBinReach = 0;      // (zeroBin - 1) x bin width: the last data bin starts here
    unsigned long reachPushes = 0, removalVetoes = 0;   // last-bin check: data blocks with a push; removals refused (free N)
    unsigned long additions = 0, removals = 0;          // free N: accepted trial moves
    double anchorDistance = 0;    // dmax spring: the anchors' distance at the end (0: spring off)
    std::vector<GasMDSnapshot> snapshots;
};

class GasMD {
public:
    GasMD(PofRData *data, GasMDParams params);
    GasMDResult run();
    static void writePDB(const GasMDResult & r, const std::string & filename, const std::string & remark = "");
    static void writeFrames(const GasMDResult & r, const std::string & filename, bool append = false);   // snapshots, one MODEL each

    // ---- exposed for tests (run() uses the same functions)
    void setPositions(const std::vector<double> & xyz);           // 3N coordinates (Angstroms)
    unsigned int atoms() const { return n; }
    const std::vector<double> & positions() const { return x; }   // 3N coordinates (Angstroms)
    double pairEnergy(std::vector<double> * forces);              // hard core + library histogram (and forces, added)
    double dataEnergy(std::vector<double> * forces);              // lambda N ln S + empty-bin energy (and forces, added), exact
    double emptyEnergy(const std::vector<double> & h) const;      // emptyWeight N sum over bins up to dmax of (1 - h_k)_+^2
    double smoothScore();                                         // S of the current positions
    std::vector<double> referenceHistogram(std::vector<double> * forces = nullptr);   // the scalar pass (tests): histogram, data forces
    double referenceScore(){ return scoreOf(referenceHistogram()); }
    void fastDataForces(std::vector<double> * forces){ std::vector<double> h, a; smoothHist(h); coefficients(h, scoreOf(h), a); dataForces(a, *forces, nullptr, nullptr); }
    // NOT USED (kept for reference and its test): the plain bins as the smoothed histogram counts them: each bin's height,
    // distributed inside the bin as the P(r) curve (r, P(r); linear between points), is shared between the two nearest bin
    // centres. Returns bins + 1 values (the last: spill). Dec 20: this target made BSA round; GasMD fits the plain bins.
    static std::vector<double> shareTarget(const std::vector<double> & bins, double width, std::vector<std::pair<double,double>> curve);
    double hardScore();                                           // ikeTama's score of the current positions
    // the options of run(), one step at a time
    void pickAnchors();                                           // dmax spring: the two beads farthest apart become the anchors
    double springEnergy(std::vector<double> * forces) const;      // anchor/s^2 (d - dmax)^2 of the anchors (and forces, added); 0 when off
    unsigned int anchorA() const { return anA; }
    unsigned int anchorB() const { return anB; }
    double longestPair(unsigned int & a, unsigned int & b) const; // the longest pair among the 64 beads farthest from the centroid
    double lastBinReach() const { return reachL; }                // (zeroBin - 1) x bin width
    bool reachPush(std::vector<double> & forces);                 // last-bin check: pushes the longest pair apart (forces, added) when short
    bool removalKeepsReach(unsigned int i) const;                 // false: removing bead i would leave no pair beyond lastBinReach
    void tryBeadChanges(double T);                                // free N: 4 Metropolis trials (additions / removals) at temperature T
    unsigned int minAtoms() const { return nLow; }                // free N limits (both n when N is fixed)
    unsigned int maxAtoms() const { return nHigh; }
    unsigned int largeBeads() const { unsigned int c = 0; for (double q : scale) c += (q > 1.0); return c; }
    float getD0() const { return d0; }
    float getS() const { return s; }

private:
    PofRData *pData;
    GasMDParams p;
    std::mt19937 gen;
    std::normal_distribution<double> gauss{0.0, 1.0};  // velocities and Langevin noise (one stream for the whole run)

    unsigned int n = 0, maxbin = 0, zeroBin = 0;
    float d0 = 0, s = 0, rcut = 0, wallR = 0, binWidth = 0, invBin = 0;
    std::vector<double> x, v, fPair, fData, fCap, fEmpty;   // 3N each (fEmpty: the empty-bin pull, uncapped)
    std::vector<float> target;                       // data probability per bin (maxbin, zero beyond zeroBin)

    std::vector<double> scale, vol, vw;              // per bead: size (1 small, 1/sizeRatio big), P(r) weight (size^3), volume / mean volume
    double maxScale = 1.0;
    double S(unsigned int i, unsigned int j) const { return 0.5*(scale[i] + scale[j]); }

    // library histogram of local density
    std::vector<double> qT;                          // target quantiles 1..99 of rho / median for N beads
    std::vector<double> rhoF, hF;                    // local density and dE/drho per bead
    double rhoScale = 1.0;                           // energy scale K = rhoScale / 2 (run: the starting body's median)
    double startMedianRho = 0.0, medianRho = 0.0;    // the starting body's median; the model's median (last call)
    double densityTerms(std::vector<double> * forces, bool histogram);   // hard core (+ the histogram and contact terms)
    std::vector<double> qC, cF, hC;                  // contact target quantiles; contact count and dE/dc per bead
    double meanContacts = 0.0;                       // the model's mean contact count (last call)

    // cell list for the pair terms and contacts
    float cellSize = 0, origin = 0; int nc = 0;
    std::vector<int> head, next;
    void buildCells(float size);
    // Verlet list for the pair terms (pairs within 3 s + skin); per entry d w / dr / r of the density and contact kernels
    double skinV = 0.0; std::vector<double> xBuilt, nbDr, nbDc; std::vector<int> nbStart, nbJ;
    void buildNeighbours();
    void setQuantiles();                             // library quantile targets for the current N

    // the smoothed histogram and the hard (ikeTama) histogram in one pass over all pairs; with forces and coefficients
    // a = dE/dh per bin, the force of the data energy is added
    void histograms(std::vector<double> & smooth, std::vector<unsigned int> * hard, std::vector<double> * forces, const std::vector<double> * a);
    // the same, fast (float positions, vectorised): the smoothed histogram; the data forces of one or two coefficient sets
    void smoothHist(std::vector<double> & smooth);
    void dataForces(const std::vector<double> & a1, std::vector<double> & f1, const std::vector<double> * a2, std::vector<double> * f2);
    std::vector<float> xf, yf, zf, vf;               // positions and bead volumes as float arrays (packed by the fast passes)
    void packFloat();
    double scoreOf(const std::vector<double> & h) const;
    void coefficients(const std::vector<double> & h, double S, std::vector<double> & a, bool data = true, bool empty = true) const;
    std::vector<double> coeff;                       // dE_data/dh per bin, from the last data pass
    double lastS = 0;

    double wallEnergy(std::vector<double> * forces) const;
    unsigned int clusterLabels(std::vector<int> & label, std::vector<unsigned int> & contacts);
    unsigned int updateCapture(double strength);    // returns the size of the largest piece
    double radiusOfGyration(const std::vector<unsigned int> * subset = nullptr) const;
    void removeDrift();

    // the MD forces: fData (the data, capped, + the empty-bin pull) and fPair (hard core, histograms, wall, spring, capture)
    void computeDataForce();
    void computeForces();

    // dmax spring (anchor > 0)
    bool anchored = false; unsigned int anA = 0, anB = 0; double kA = 0, dmaxA = 0;
    // last-bin check: a pair beyond reachL keeps the last data bin occupied; pushes up to reachT = reachL + 0.1 w
    double reachL = 0, reachT = 0;
    std::vector<unsigned int> outerBeads() const;                 // the 64 beads farthest from the centroid
    double pairDistance(unsigned int i, unsigned int j) const;
    // free N: limits, the starting mean bead volume, counters
    unsigned int nStart = 0, nLow = 0, nHigh = 0; double vm0 = 1.0;
    unsigned long tried[2] = {0, 0}, taken[2] = {0, 0}, noRoom = 0, atLimit = 0, reachPushes = 0, reachVetoes = 0;
};

#endif
