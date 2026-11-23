// ParticleGas: off-lattice gas-phase shape modelling ("MD-like condensation") against P(r).
//
// N particles (N = fraction x Porod volume / bead volume, the ikeTama bead convention) start as a gas inside the
// sphere of diameter dmax. They have a hard core sigma (the lattice neighbour distance, bin width / sqrt 3) and are in
// contact within contactRange x sigma. The anneal minimises
//
//   E = D_KL(model P(r) | data P(r))                         P(r) updated incrementally, O(N) per move
//     + eps_b x (clusters - 1)                               the contact graph must condense into one body
//     + eps_h x N x max(0, V_hull / (hullRatio V_Porod) - 1)^2   convex hull restrained to the Porod volume
//     + eps_c x (balance x N - contact pairs)                optional attraction / chemical potential
//
// The temperature falls geometrically by tempRatio over sweeps x N ln N moves. The restraints start at trackFrom of the
// cooling (before that the particles are a free gas fitted to P(r)) and ramp up from 0 in units of kT at that point,
// so relative to the falling temperature they grow without limit: the gas condenses as it cools. (Scaling them with the
// current kT fails: they fade as T -> 0 while the D_KL cost of joining fragments does not, so rods break into beads.)
//
// Moves: displacement by a step adapted to ~40% acceptance (the MD-like part), relocation anywhere in the sphere with a
// share globalShare x (1 - f) (gas moves), rigid translation of a whole cluster (random, or docking onto the nearest
// particle of another cluster) so that fragments can coalesce, and optional add/remove. Clusters are tracked exactly:
// a move is checked locally for whether the moved particle's old neighbours stay connected, with a full search only
// when they do not. The convex hull (qhull) is recomputed only when a move can change it.
// Afterwards a low-temperature anneal at T_end keeps every particle in contact; the lowest-energy state is kept and its
// largest connected cluster is the model.
#ifndef IKETAMA_PARTICLEGAS_H
#define IKETAMA_PARTICLEGAS_H

#include <vector>
#include <string>
#include <random>
#include <array>
#include <cstdint>
#include <cmath>
#include <cfloat>

class PofRData;

struct ParticleGasParams {
    float fraction = 1.0f;        // starting particles = fraction x Porod volume / bead volume
    float sweeps = 1000.0f;       // cooling moves = sweeps x N ln N
    float lowTSweeps = 100.0f;    // low-temperature anneal moves = lowTSweeps x N ln N
    float contactKT = 0.0f;       // attraction per contact pair, in kT at the tracking temperature (ramped from 0)
    float balance = 0.0f;         // chemical potential in contacts per particle (only matters with addRemove > 0)
    float bodyKT = 100.0f;        // penalty per extra cluster at the end of cooling, in kT at the temperature when tracking starts
    float hullRatio = 1.3f;       // convex hull restrained to at most hullRatio x Porod volume ...
    float hullKT = 50.0f;         // ... with hullKT x N x excess^2, in kT at the tracking temperature (ramped like the cluster penalty)
    float clusterMoves = 0.05f;   // share of moves that translate a whole cluster (while there is more than one)
    float trackFrom = 0.2f;       // fraction of the cooling after which clusters are counted (before, the gas is all clusters)
    float addRemove = 0.0f;       // share of moves that add or remove a particle
    float contactRange = 1.5f;    // contact if distance < contactRange x sigma
    float tempRatio = 1.0e-4f;    // T_end / T_start
    float globalShare = 0.3f;     // share of relocations anywhere in the sphere at the start (falls to 0)
    unsigned long seed = 1;
    bool verbose = true;
    // refinement after condensation: low-temperature anneal of the one body on D_KL + contact potential + hull restraint,
    // with add/remove so that poorly connected particles are pruned (refineSweeps = 0: off)
    float refineSweeps = 0.0f;    // refinement moves = refineSweeps x N ln N
    float refineShare = 0.1f;     // contact potential weight: this share of the energy against D_KL (renormalised in the first half)
    float refineAddRemove = 0.2f; // share of refinement moves that add or remove a particle
    int potential = 0;            // contact potential: 0 as in refine (contactCost, minimum at 4 contacts), 1 flat from 4 to 9
    float refineTempDrop = 1.0e-2f;  // refinement temperature falls by this factor
    float refineAccept = 0.3f;    // starting temperature: uphill moves accepted at this rate (median)
    unsigned int snapshots = 0;   // record this many evenly spaced snapshots of the run (0: none), for animations
};

struct ParticleGasSnapshot {
    int stage = 0;                // 0 cooling, 1 low-temperature anneal
    unsigned long move = 0;
    double temperature = 0, kl = 0, step = 0, hullOverPorod = 0, contactsPerParticle = 0, outsideMain = 0;
    bool tracking = false;
    unsigned int clusters = 0;
    std::vector<std::array<float,3>> positions;
    std::vector<unsigned int> histogram;
};

struct ParticleGasResult {
    std::vector<std::array<float,3>> positions;  // the model (largest cluster of the lowest-energy state)
    double kl = 0;                // D_KL of the model
    unsigned int startN = 0, clusters = 0;
    double contactsPerParticle = 0, rg = 0, seconds = 0, hullOverPorod = 0;
    float sigma = 0;
    // recorded in the model file header
    ParticleGasParams params;
    std::string dataFile;
    double dataRg = 0, dmax = 0, porodVolume = 0, binWidth = 0, contactDistance = 0, T0 = 0, Tend = 0;
    unsigned int bins = 0, finalN = 0;
    unsigned long coolingMoves = 0, lowTMoves = 0;
    // self-check at the end of the low-temperature anneal: incremental P(r) histogram and contact count vs a full recount
    long histogramMismatch = 0, contactMismatch = 0, countMismatch = 0;
    unsigned int refineStartN = 0;                 // particles when the refinement started
    double refineStartKL = 0, contactEnergy = 0, contactWeight = 0;
    std::vector<unsigned int> contactHistogram;    // particles with 0, 1, 2, ... contacts in the model
    std::vector<ParticleGasSnapshot> snapshots;
};

class ParticleGas {
public:
    ParticleGas(PofRData *data, ParticleGasParams params);
    ParticleGasResult run();
    static void writePDB(const ParticleGasResult & r, const std::string & filename, const std::string & remark = "");

private:
    PofRData *pData;
    ParticleGasParams p;
    std::mt19937 gen;
    std::uniform_real_distribution<double> uni{0.0, 1.0};

    float sigma, sigma2, rc, rc2, R, binWidth, invBin;
    // PofRData::convertToBin, inlined (lower < d <= upper; distances on a bin edge go to the lower bin)
    inline unsigned short binOf(float d) const {
        const float r = d*invBin, f = std::floor(r);
        return (r - f <= 1000*FLT_EPSILON) ? (unsigned short)(f > 0 ? f - 1 : 0) : (unsigned short)f;
    }
    unsigned int maxbin;

    // particles [0, n)
    std::vector<float> x, y, z;
    unsigned int n = 0;
    std::vector<unsigned int> hist, trial;

    // cell list
    float cellSize, origin; int nc;
    std::vector<std::vector<unsigned int>> cells;
    std::vector<unsigned int> cellOf, slotOf;

    long pairs = 0;

    // clusters of the contact graph: labels are exact while tracking; a move is tested by checking whether the old
    // neighbours of the moved particle stay connected without it (locally first, then by a full search) and how many
    // clusters its new position touches
    bool tracking = false;
    bool refining = false;
    std::vector<int> cnt;          // contacts of each particle (refinement only)
    double costSum = 0;            // sum of the contact potential over particles
    double contactPotential(int c) const;
    unsigned int clusters = 0;
    int nextLabel = 0;
    std::vector<int> label;
    std::vector<unsigned int> mark; unsigned int stamp = 0;
    std::vector<int> piece;
    void relabel();

    // convex hull: volume, which particles are vertices, facet planes (a point inside all planes cannot change the hull)
    double hullVolume = 0;
    std::vector<uint8_t> isVertex;
    std::vector<std::array<double,4>> planes;
    double computeHull(const std::vector<std::array<float,3>> & pts, std::vector<uint8_t> * vflags, std::vector<std::array<double,4>> * pl);
    std::vector<uint8_t> pendingVertex; std::vector<std::array<double,4>> pendingPlanes;
    std::vector<std::array<float,3>> scratch;
    bool insideHull(float a, float b, float c) const;
    bool lastSplit = false; int lastJoins = 0, lastJoinLabel = -1;
    int trialClusters(int kind, unsigned int i, float a, float b, float c, bool & topologyChanged);

    int cellIndex(float a, float b, float c) const;
    void cellInsert(unsigned int i);
    void cellErase(unsigned int i);
    bool overlaps(float a, float b, float c, unsigned int skip) const;
    unsigned int contactsAt(float a, float b, float c, unsigned int skip, std::vector<unsigned int> * list = nullptr) const;
    unsigned int contactsOf(unsigned int i) const { return contactsAt(x[i], y[i], z[i], i); }
    void randomInSphere(float & a, float & b, float & c);
    void randomInBall(float radius, float & a, float & b, float & c);
    void addParticle(float a, float b, float c);
    void removeParticle(unsigned int i);
    void recomputeHistogram();
    double score(std::vector<unsigned int> & h);
    std::vector<unsigned int> largestCluster() const;
};

#endif
