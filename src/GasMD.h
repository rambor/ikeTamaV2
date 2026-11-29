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
// of diameter dmax, each with a Maxwell-Boltzmann velocity. They move by Langevin dynamics (BAOAB integrator) under
//
//   U = sum over pairs of a Lennard-Jones potential                 (well depth 1, minimum at d0, cut at 2.5 s)
//     + lambda x N x ln(S + floor)                                 (the data energy)
//     - G(t) x sum over all pairs 1 / sqrt(r^2 + d0^2)             (weak long-range attraction: droplets drift together)
//     + soft spherical wall at 0.65 dmax                           (keeps the gas in the box)
//
// d0, the distance of the pair minimum, is set so that the close-packed solid of N atoms fills the Porod volume.
// S is ikeTama's real-space P(r) score (sum over bins of (model - data probability)^2 / bin width) on a smoothed
// histogram: each pair distance is shared between the two nearest bin centres, so S is differentiable and every atom
// feels the exact gradient of the data energy. The logarithm makes the data force follow relative improvements of the
// fit, from the gas (S ~ 1e-3) down to the floor; below the floor (the data's resolution) the pull stops growing, so
// the dynamics stay stable and cohesion shapes the finest details.
//
// The thermostat temperature falls geometrically from T0 (above the Lennard-Jones critical point, ~1.3: a gas) to T1
// (a solid) over the cooling steps, and then holds at T1. Low friction keeps the atoms' momentum: they carry over
// barriers that trap single-particle moves, and droplets drift together and merge. The long-range attraction G fades to
// 0 over the cooling. P(r) alone cannot tell one body from a body plus detached fragments, so once the largest cluster
// holds most atoms, atoms of the other clusters feel a constant pull (capture) towards the nearest atom of the body.
// The data force changes slowly and is applied as an impulse every dataEvery steps (multiple time stepping).
//
// The model is the largest cluster (contact within contactRange x d0) of the final state.
#ifndef IKETAMA_GASMD_H
#define IKETAMA_GASMD_H

#include <vector>
#include <string>
#include <array>
#include <random>
#include <cstdint>

class PofRData;

struct GasMDParams {
    float fraction = 0.6f;        // atoms = fraction x Porod count (Porod volume / ikeTama bead volume)
    unsigned long coolSteps = 20000;   // MD steps while the temperature falls
    unsigned long holdSteps = 3000;    // MD steps at the final temperature
    float T0 = 2.0f;              // starting temperature (Lennard-Jones units: well depth = 1)
    float T1 = 0.05f;             // final temperature
    float dataWeight = 1.0f;      // lambda: data energy = lambda x N x ln(S + scoreFloor)
    double scoreFloor = 1.0e-6;   // below this the fit stops pulling harder (the data's resolution): cohesion shapes the details
    float friction = 0.5f;        // Langevin friction, per unit time (time unit: s x sqrt(m / well depth))
    float dt = 0.005f;            // time step, in time units
    unsigned int dataEvery = 4;   // recompute the data force every this many steps
    float contactRange = 1.3f;    // contact (clusters, contacts per atom) within contactRange x d0
    float gravity = 2.0f;         // softened 1/r attraction between all atoms (pulls droplets together), in well depths
                                  // per atom at the data Rg; fades to 0 over the cooling, off while holding
    float capture = 2.0f;         // once most atoms are one body, atoms of the other clusters are pulled towards the nearest
                                  // atom of the body with this force (well depths / s); 0: off
    unsigned int captureEvery = 20;    // steps between cluster updates for the capture force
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
    double contactsPerAtom = 0, rg = 0;
    std::vector<std::array<float,3>> positions;
};

struct GasMDResult {
    std::vector<std::array<float,3>> positions;   // the model: largest cluster of the final state, centred
    double score = 0;             // ikeTama's P(r) score (hard bins) of the model
    double smoothScore = 0;       // the smoothed score of the final state
    unsigned int startN = 0, finalN = 0, clusters = 0;
    double contactsPerAtom = 0, rg = 0, seconds = 0, d0 = 0, s = 0, wallRadius = 0;
    GasMDParams params;
    std::string dataFile;
    double dataRg = 0, dmax = 0, porodVolume = 0, binWidth = 0;
    unsigned int bins = 0;
    std::vector<unsigned int> contactHistogram;
    std::vector<GasMDSnapshot> snapshots;
};

class GasMD {
public:
    GasMD(PofRData *data, GasMDParams params);
    GasMDResult run();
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

    unsigned int n = 0, maxbin = 0, zeroBin = 0;
    float d0 = 0, s = 0, rcut = 0, wallR = 0, binWidth = 0, invBin = 0;
    std::vector<double> x, v, fPair, fData, fCap;    // 3N each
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
    double gravityNow = 0;                           // the 1/r attraction constant now (0 in tests)

    double wallEnergy(std::vector<double> * forces) const;
    unsigned int clusterLabels(std::vector<int> & label, std::vector<unsigned int> & contacts);
    unsigned int updateCapture(double strength);    // returns the size of the largest cluster
    double radiusOfGyration(const std::vector<unsigned int> * subset = nullptr) const;
    void removeDrift();
};

#endif
