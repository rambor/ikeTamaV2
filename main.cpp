#include "src/ParticleGas.h"
#include "src/GasMD.h"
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
#include <iostream>
#include <sys/stat.h>
#include <regex>
#include <cstdio>
#include <algorithm>
#include "src/utils/Example.h"
#include "src/PointSetModel.h"
#include "src/KDE.h"
#include "src/Objective.h"
#include "src/DensityMapper.h"
#include "src/CommandLine.h"

using namespace std::regex_constants;
namespace po = cli;      // command-line options (src/CommandLine.h, same interface as boost::program_options)

namespace {
    const size_t ERROR_IN_COMMAND_LINE = 1;
    const size_t SUCCESS = 0;
    const size_t ERROR_UNHANDLED_EXCEPTION = 2;
}

bool fileExists(const std::string& file) {
    struct stat buf;
    return (stat(file.c_str(), &buf) == 0);
}

// true if 'name' ends with 'suffix' (case-insensitive, so BSA_PR.DAT also matches)
inline bool endsWith(const std::string &name, const std::string &suffix){
    if (name.size() < suffix.size()) return false;
    return std::equal(suffix.rbegin(), suffix.rend(), name.rbegin(),
                      [](char a, char b){ return std::tolower((unsigned char)a) == std::tolower((unsigned char)b); });
}

int main(int argc, char** argv) {
    std::string datFile;
    std::string multiphaseFile;
    std::string chemicalType, example;
    std::vector<std::string> pdbFiles;
    std::vector<std::string> datFiles;

    float bead_radius;

    unsigned int totalSteps = 10000;

    //float volume;
    float highT, alpha=0.43, beta=0.1;
    float percentAddRemove = 0.91, lambda = 0.1, stov=0.001;//0.000051;

    float acceptanceRate = 0.44, eta = 0.473, mu = 0.01f; // 10^-4 to 10^-5 seems to be acceptable
    unsigned int highTempRounds;
    float xaxis, yaxis, zaxis, cheight=0, cradius=0, toppercent=0.00875;
    unsigned int multiple = 37, trials=21371;

    unsigned int totalModels=1, totalPhasesForSeeded=1, neighborContactMin=4;
    float massKDa = 0, shellContrast = 0.03f, particleDensity = 0;
    float cemapLambda = -1.0f;   // --cemapLambda: a single densrefine prior weight (< 0: the ladder)   // densrefine mass-constrained map (--cemap --mass)
    bool useParticleGas = false; unsigned int pgRuns = 1;   // off-lattice particle gas
    bool useGasMD = false, useGasLattice = false; unsigned int gmdRuns = 1, gmdSnapshots = 0; float gmdLatticeFraction = 0.0f;   // velocity gas
    GasMDParams gmd; bool gmdNoRescale = false; unsigned int gmdTrials = 1; unsigned long gmdTrialCool = 8000;
    ParticleGasParams pg;
    bool useStaged = false; unsigned int stagedRuns = 1, scanSeeds = 2; float stagedFraction = 0.0f, scanSweeps = 5.0f;   // staged gas modelling
    float stRefineSweeps = 20.0f, stShare = 0.3f, stBand = 0.1f, stAddRemove = 0.1f, stHullRatio = 1.3f, stHullWeight = 0.0f, stAccept = 0.3f, stTempDrop = 1.0e-2f; int stPotential = 0;
    bool usePGas = false; float pgasFraction = 0.8f, pgasContact = 1.0f, pgasBody = 20.0f, pgasBalance = 4.5f, pgasLowT = 2.0f, pgasAddRemove = 0.01f, pgasHullRatio = 1.3f, pgasHullKT = 5.0f, pgasHullRelease = 0.0f, pgasHullReleaseBy = 0.7f;   // pseudo-gas model
    bool useCVX = false; float gasSweeps = 10.0f, gasCondenseSweeps = 10.0f, gasAddRemove = 0.0f; unsigned long rngSeed = 0;   // gas-phase initial model

    std::string sym, prefix, maskFile, seedFile, phaseFile, hFile, anchorFile, consFile, fileList, histoFile;
    bool reduce=false, cemap=false, kdemap=false, makeSeed=false, mask=false, useCylinder=false, histo=false;
    bool useHelical=false, axesSet=false, isSeeded = false, fast=false, refine=false, useUnSmoothed=false;

    std::string descText =
            "\n              USAGE : sugatama myRefinedScatterData_pr.dat\n";
    descText += "\n       FOR SYMMETRY : -o D2 --beta 0.01";
    descText += "\n     FOR REFINEMENT : use either damstart.pdb or damfilt.pdb some other averaged aligned set";
    descText += "\n     FOR REFINEMENT : --refine --seed infile.pdb --alpha 0.003 -r 0.01 -c 3 -p refined";
    descText += "\n ADAPTIVE SIMULATED ANNEALING (ASA)";
    descText += "\n ====>  length of ASA is set using ccmultiple";
    descText += "\n ====>  acceptanceRate controls the starting temperature of the ASA run\n";
    descText += "\n ====>  default is 0.44\n";
    descText += "\n CONSTRAINTS";
    descText += "\n ====>  alpha : (only for contacts) weight for Contacts Potential";
    descText += "\n ====>   beta : Weight volume constraint for defined component or violations";
    descText += "\n ====>        : with symmetry, beta should be around 0.1 ";
    descText += "\n ====>    eta : ";
    descText += "\n ====>     mu : controls strength of contact count requirements between subunits (sym != C1)";
    descText += "\n ====>   \n\n";
    descText += "\n SEQUENTIAL RUNS IN BASH SHELL";
    descText += "\n ====>  for i in {0..17} ; do iketama file_pr.dat -p run_${i} ; done\n\n";
    descText += "\n ====>  ";
    descText += "\n MODELS WITH SYMMETRY";
    descText += "\n ====>  ";
    descText += "\n ====>  Makes symmetric model a connected assembly: the subunit must touch its neighbour";
    descText += "\n ====>  ";
    descText += "\n ====>  ";
    descText += "\n ====>  ";
    descText += "\n HIGH RESOLUTION MODELING AND REFINEMENT";
    descText += "\n ====>  start with a low resolution model where q_max of data is restricted to 0.2";
    descText += "\n ====>  perform 7 to 13 runs, average and use this average as a seed for high resolution";
    descText += "\n ====>  ";
    descText += "\n ====>  hires_data_pr.dat --seed aligned_set.pdb --mask";
    descText += "\n ====>  ";
    descText += "\n MAP GENERATION AND REFINEMENT";
    descText += "\n ====>  ";
    descText += "\n ====>  kde.inp is a list of pdb files that are aligned to a reference";
    descText += "\n ====>  ** REFERENCE pdb model must be the first file in the list";
    descText += "\n ====>  ";
    descText += "\n ====>  file_pr.dat --cemap --mask remapped_unfiltered.pdb -c 50";
    descText += "\n ====>  file_pr.dat --cemap --list kde.inp  --toppercent 0.001";
    descText += "\n ====>  ";
    descText += "\n ====>  with SYMMETRY";
    descText += "\n ====>  file_pr.dat -o D7 --cemap --list kde.inp --toppercent 0.001";
    descText += "\n ====>  ";
    descText += "\n ====>  If a refined model is made from the aligned set,";
    descText += "\n ====>  the seed can be used to seed the map";
    descText += "\n ====>  The seed will bias the map";
    descText += "\n ====>  ** SEED model must be aligned to the reference model in kde.inp";
    descText += "\n ====>  ";
    descText += "\n ====>  file_pr.dat --cemap --list kde.inp --seed refined_model.pdb";
    descText += "\n ====>  ";
    descText += "\n REFINEMENT STRATEGIES WITH SYMMETRY";
    descText += "\n ====>  After a single modeling run, the final subunit model can be used as input using :";
    descText += "\n ====>  ikeTaMa pr_file.dat -o D7 --refine --seed subunit_annealed.pdb --alpha 0.003 -c 3 -p run\n";
    descText += "\n ====>  Alternatively, a low temp run can be performed with -r as :";
    descText += "\n ====>  ikeTaMa pr_file.dat -o D7 --refine --seed damstart_subunit.pdb --alpha 0.003 -r 0.01 -c 3 -p refined\n";
    descText += "\n MASKS";
    descText += "\n ====>  A mask can be made that restricts the search space.  roku9 will create an aligned_set.pdb which is";
    descText += "\n ====>  the entire set of aligned models, this can be read in to subselect the lattice and restrict the search";
    descText += "\n";
    po::options_description desc(descText);

    desc.add_options()
            ("help,h", "Print help messages")
            ("dat", po::value<std::vector<std::string> >(&datFiles), "ScAtter *.dat files from P(r) refinement (_sx and _pr)")
            ("sym,o", po::value<std::string>(&sym)->default_value("C1"), "Sets symmetry operator for single model run")
            ("ccmultiple,c", po::value<unsigned int>(&multiple)->default_value(37), "Multiple of the Coupon Collector Sampling, increase u to increase number of steps in ASA")
            //("totalModels,d", po::value<unsigned int>(&totalModels)->default_value(1))
            ("highTempForSearch", po::value<float>(&highT)->default_value(0.0000027)) //0.0001f
            ("totalCoolingSteps", po::value<unsigned int>(&totalSteps), "Default is 10000 steps")
            ("highTempRounds,g", po::value<unsigned int>(&highTempRounds)->default_value(41269))
            ("percentAddRemove", po::value<float>(&percentAddRemove), "Sets probability of Add/Remove versus positional refinement")
            ("alpha", po::value<float>(&alpha)->default_value(alpha), "weight Contacts Distribution")
            ("beta", po::value<float>(&beta)->default_value(beta), "weight to minimize symmetry violations ")
            ("eta,e", po::value<float>(&eta)->default_value(eta), "compactness weight - rescaling weight")
            ("lambda,l", po::value<float>(&lambda), "connectivity weight, default is 10^-2")
            ("mu,m", po::value<float>(&mu)->default_value(mu), "convex hull weight, percentage of KL divergence")
            ("neighborContactMin,m", po::value<unsigned int>(&neighborContactMin)->default_value(neighborContactMin), "Convergence of neighbor contact minimum")
            ("components,a", po::value<std::string>(&multiphaseFile), "File describing mapping of components with dat files")
            ("nametag,p", po::value<std::string>(&prefix)->default_value("run"), "Name to tag output files")
            ("seed", po::value<std::string>(&seedFile), "Use specified input PDB as seed")
            ("mask", po::value<std::string>(&maskFile), "Use to mask the search universe")
            ("totalPhasesForSeeded", po::value<unsigned int>(&totalPhasesForSeeded), "Total number of unique, interconnected phases to be modeled")
            ("phaseFile", po::value<std::string>(&phaseFile), "File that maps data to components")
            ("refine,f", po::bool_switch(&refine), "Refine input PDB model, file is specified using seed flag")
            ("anchor", po::value<std::string>(&anchorFile), "txt file containing description of anchors")
            ("acceptanceRate,r", po::value<float>(&acceptanceRate), "ASA acceptance rate, use a rate < 0.1 for refinement")
            ("consFile", po::value<std::string>(&consFile), "Constraint File for use with --sym Xn")
            ("updateCD", po::value<std::string>(&histoFile), "Histogram of the Contacts Distribution")
            ("xaxis,x", po::value<float>(&xaxis), "length of x-axis, Angstroms (integer)")
            ("yaxis,y", po::value<float>(&yaxis), "length of y-axis, Angstroms (integer)")
            ("zaxis,z", po::value<float>(&zaxis), "length of z-axis, Angstroms (integer)")
            ("cylinder", po::value<bool>(&useCylinder), "create cylindrical search space")
            ("height", po::value<float>(&cheight), "height of cylinder")
            ("radius", po::value<float>(&cradius), "radius of cylinder")
            ("hFile", po::value<std::string>(&hFile), "file with helical parameters")
            ("direct,d", po::bool_switch(&fast), "direct")
            ("reduce", po::bool_switch(&reduce), "Reduce bead radius defining the lattice")

            ("list", po::value<std::string>(&fileList), "List of files to make estimated map")
            ("KDEmap", po::bool_switch(&kdemap), "List of files to make estimated map")
            ("cemap", po::bool_switch(&cemap), "CROSS-ENTROPY MAP from list of aligned models")
            ("cemapLambda", po::value<float>(&cemapLambda)->default_value(cemapLambda), "with --cemap: use this single prior weight lambda instead of the ladder and its choice (< 0: ladder)")
            ("makeSeed", po::bool_switch(&makeSeed), "create seed model from list of aligned models")
            ("useUnSmoothed", po::bool_switch(&useUnSmoothed), "Fit the unsmoothed I(q) (default: smoothed working set)")
            ("toppercent", po::value<float>(&toppercent), "TOP PERCENT of trials to select per round for CE optimization")
            ("example", po::value<std::string>(&example), "anchor, helical")
            ("histogram", po::bool_switch(&histo), "")
            ("cvx", po::bool_switch(&useCVX), "use the older CVX-hull initial search instead of the default gas phase (global moves on D_KL + hull volume, then low-temperature condensation)")
            ("gasSweeps", po::value<float>(&gasSweeps)->default_value(gasSweeps), "gas moves = gasSweeps x N ln N (N beads)")
            ("gasCondenseSweeps", po::value<float>(&gasCondenseSweeps)->default_value(gasCondenseSweeps), "condensation moves = gasCondenseSweeps x N ln N")
            ("gasMD", po::bool_switch(&useGasMD), "velocity gas: atoms with velocities (Langevin dynamics, Lennard-Jones pairs, data force from P(r)) cool from a gas and condense into the shape; writes the off-lattice model, and with --gmdLattice also hands it to the lattice refinement")
            ("gmdRuns", po::value<unsigned int>(&gmdRuns)->default_value(gmdRuns), "velocity gas: number of runs (seeds rngSeed, rngSeed+1, ...)")
            ("gmdFraction", po::value<float>(&gmd.fraction)->default_value(gmd.fraction), "velocity gas: atoms = gmdFraction x Porod count (their size is set so that close packing fills the Porod volume)")
            ("gmdRadiusBins", po::value<float>(&gmd.radiusBins)->default_value(gmd.radiusBins), "velocity gas: atom radius as a share of the P(r) bin width (e.g. 0.495: diameter 0.99 x bin width); 0: size from the Porod volume")
            ("gmdLatticeSize", po::bool_switch(&gmd.latticeSize), "velocity gas: atom diameter = 2 x the lattice bead radius (bin width x sqrt(3)/6), as in the lattice models, instead of filling the Porod volume by close packing")
            ("gmdAtomScale", po::value<float>(&gmd.atomScale)->default_value(gmd.atomScale), "velocity gas: atom size (pair minimum) as a factor of the spacing at which the atoms close-packed fill the Porod volume (< 1: smaller atoms, open network)")
            ("gmdCool", po::value<unsigned long>(&gmd.coolSteps)->default_value(gmd.coolSteps), "velocity gas: MD steps while the temperature falls (0: automatic, 500 x (Dmax / bin width)^2)")
            ("gmdPartners", po::value<unsigned int>(&gmd.partners)->default_value(gmd.partners), "velocity gas: partner attraction in the cooling: each atom is pulled towards this many partner atoms, redrawn every gmdPartnerEvery steps (its nearest, or a random set of the gas); discounted to 0 as its contacts reach gmdPartnerMin (0: off; use with --gmdHull 0 instead of the hull)")
            ("gmdPartnerForce", po::value<float>(&gmd.partnerForce)->default_value(gmd.partnerForce), "velocity gas: partner attraction strength (well depths / s) on an isolated atom")
            ("gmdPartnerNear", po::value<float>(&gmd.partnerNear)->default_value(gmd.partnerNear), "velocity gas: share of the atoms whose partners are their nearest atoms (the rest: random atoms of the gas)")
            ("gmdPartnerEvery", po::value<unsigned int>(&gmd.partnerEvery)->default_value(gmd.partnerEvery), "velocity gas: MD steps between redraws of the partners")
            ("gmdCoordRelax", po::value<float>(&gmd.coordRelax)->default_value(gmd.coordRelax), "velocity gas: fade the coordination potential out over this last share of the refinement; off in the quench (0: on to the end)")
            ("gmdCoordInner", po::value<float>(&gmd.coordInner)->default_value(gmd.coordInner), "velocity gas: contact count: neighbours within this distance (in d0) count fully")
            ("gmdCoordOuter", po::value<float>(&gmd.coordOuter)->default_value(gmd.coordOuter), "velocity gas: contact count: neighbours beyond this distance (in d0) do not count (at most the pair cut-off)")
            ("gmdPartnerRefine", po::value<float>(&gmd.partnerRefine)->default_value(gmd.partnerRefine), "velocity gas: partner attraction in the refinement anneal, as a share of gmdPartnerForce (0: cooling only)")
            ("gmdPartnerMin", po::value<float>(&gmd.partnerMin)->default_value(gmd.partnerMin), "velocity gas: contacts at which an atom feels no partner attraction")
            ("gmdTransHold", po::value<unsigned long>(&gmd.transHold)->default_value(gmd.transHold), "velocity gas: pause the cooling for this many steps at the condensation transition (halfway down the drop in log S, found by a pilot cooling with the same seed; 0: off)")
            ("gmdTransT", po::value<float>(&gmd.transT)->default_value(gmd.transT), "velocity gas: temperature of the transition hold (0: found by the pilot cooling)")
            ("gmdHold", po::value<unsigned long>(&gmd.holdSteps)->default_value(gmd.holdSteps), "velocity gas: refinement steps at the final temperature (0: automatic, coolSteps / 20; add/remove on, no hull, lower score floor)")
            ("gmdT0", po::value<float>(&gmd.T0)->default_value(gmd.T0), "velocity gas: starting temperature (Lennard-Jones well depth = 1; critical point ~1.3)")
            ("gmdT1", po::value<float>(&gmd.T1)->default_value(gmd.T1), "velocity gas: final temperature")
            ("gmdData", po::value<float>(&gmd.dataWeight)->default_value(gmd.dataWeight), "velocity gas: data weight lambda (data energy = lambda x N x ln score)")
            ("gmdGravity", po::value<float>(&gmd.gravity)->default_value(gmd.gravity), "velocity gas: softened 1/r attraction between all atoms so that droplets drift together (well depths per atom at Rg); fades to 0 over the cooling")
            ("gmdFloor", po::value<double>(&gmd.scoreFloor)->default_value(gmd.scoreFloor), "velocity gas: score floor: data energy = lambda N ln(score + floor); below the floor the data stops pulling harder")
            ("gmdMaxForce", po::value<float>(&gmd.maxDataForce)->default_value(gmd.maxDataForce), "velocity gas: cap on the data force on one atom (well depths / s)")
            ("gmdCapture", po::value<float>(&gmd.capture)->default_value(gmd.capture), "velocity gas: once most atoms form one body, atoms of other clusters are pulled towards it with this force (well depths / s; 0: off)")
            ("gmdHull", po::value<float>(&gmd.hullWeight)->default_value(gmd.hullWeight), "velocity gas: hull phase: convex hull restrained to gmdHullRatio x Porod volume with this weight x N x excess^2 (well depths; 0: no hull phase)")
            ("gmdHullRatio", po::value<float>(&gmd.hullRatio)->default_value(gmd.hullRatio), "velocity gas: hull cap / Porod volume")
            ("gmdHullReleaseBy", po::value<float>(&gmd.hullReleaseBy)->default_value(gmd.hullReleaseBy), "velocity gas: release the hull restraint at the latest at this fraction of the cooling (earlier once one body is inside 1.05 x the cap)")
            ("gmdHullRelease", po::value<float>(&gmd.hullRelease)->default_value(gmd.hullRelease), "velocity gas: hull weight after the release, as a factor (0: off)")
            ("gmdRefineT0", po::value<float>(&gmd.refineT0)->default_value(gmd.refineT0), "velocity gas: refinement anneal: reheat to this temperature and cool to gmdT1 (<= gmdT1: held at gmdT1)")
            ("gmdRefineFloor", po::value<double>(&gmd.refineFloor)->default_value(gmd.refineFloor), "velocity gas: score floor during the refinement")
            ("gmdExchange", po::value<float>(&gmd.exchange)->default_value(gmd.exchange), "velocity gas: add/remove attempts per event during the refinement, as a share of the atoms (0: off)")
            ("gmdExchangeEvery", po::value<unsigned int>(&gmd.exchangeEvery)->default_value(gmd.exchangeEvery), "velocity gas: MD steps between add/remove events")
            ("gmdBand", po::value<float>(&gmd.band)->default_value(gmd.band), "velocity gas: atoms stay within (1 +- band) x the starting number")
            ("gmdExchangeCool", po::value<float>(&gmd.exchangeCool)->default_value(gmd.exchangeCool), "velocity gas: add/remove also in the cooling, from this share of it on (0: refinement only)")
            ("gmdExchangeData", po::bool_switch(&gmd.exchangeData), "velocity gas: add/remove judged by the data term and gmdMu only, without the pair energy (the data sets the number of atoms)")
            ("gmdExchangeConnected", po::bool_switch(&gmd.exchangeConnected), "velocity gas: reject removals that would split the atom's body")
            ("gmdAddTries", po::value<unsigned int>(&gmd.addTries)->default_value(gmd.addTries), "velocity gas: add move: random directions tried for a free spot next to the chosen surface atom")
            ("gmdExchangeAny", po::bool_switch(&gmd.exchangeAny), "velocity gas: any atom may be removed (default: atoms with at most 4 contacts)")
            ("gmdKernel", po::value<int>(&gmd.kernel)->default_value(gmd.kernel), "velocity gas: model histogram kernel: 1 linear between bin centres, 2 quadratic B-spline (no kinks in the data force; the data is blurred to match)")
            ("gmdSaw", po::value<unsigned int>(&gmd.sawCycles)->default_value(gmd.sawCycles), "velocity gas: sawtooth cooling: number of cycles; each jumps to a lower peak and cools to the final temperature (0: one cooling)")
            ("gmdSawDecay", po::value<float>(&gmd.sawDecay)->default_value(gmd.sawDecay), "velocity gas: sawtooth: each peak is the previous one times this")
            ("gmdMinRadiusBins", po::value<float>(&gmd.minRadiusBins)->default_value(gmd.minRadiusBins), "velocity gas: hard radius: the pair spacing is never below 2 x this x bin width (0: none)")
            ("gmdCull", po::bool_switch(&gmd.cull), "velocity gas: the cull protocol: start from gmdCullStart x the cap, remove 5% every coolSteps/60 steps while log S stays within 0.5 of the full set and the body in one piece, never past the target radius (gmdTargetRadiusBins)")
            ("gmdTargetRadiusBins", po::value<float>(&gmd.targetRadiusBins)->default_value(gmd.targetRadiusBins), "velocity gas: rescaled cull: the cull stops where the pair size reaches 2 x this x bin width (0.495: diameter 0.99 bin width); 0: no cap")
            ("gmdCullStart", po::value<float>(&gmd.cullStart)->default_value(gmd.cullStart), "velocity gas: with the cull and no gmdAtoms, start from this x the cap")
            ("gmdLadder", po::value<unsigned int>(&gmd.ladderStart)->default_value(gmd.ladderStart), "velocity gas: resolution ladder: fit the P(r) first at this many Shannon channels (e.g. 7), then ladder up to the data's resolution; implies the cull (0: off)")
            ("gmdLadderStep", po::value<unsigned int>(&gmd.ladderStep)->default_value(gmd.ladderStep), "velocity gas: ladder: channels added per level")
            ("gmdLadderSteps", po::value<unsigned long>(&gmd.ladderSteps)->default_value(gmd.ladderSteps), "velocity gas: ladder: cooling steps of each later level (0: 500 x gmdLadder^2)")
            ("gmdLadderT0", po::value<float>(&gmd.ladderT0)->default_value(gmd.ladderT0), "velocity gas: ladder: each later level is warmed to this temperature and cooled")
            ("gmdLadderGrow", po::value<float>(&gmd.ladderGrow)->default_value(gmd.ladderGrow), "velocity gas: ladder: each later level starts with this x its cap (new beads next to the last model's)")
            ("gmdRegrow", po::bool_switch(&gmd.regrow), "velocity gas: once at the cap, each cull puts the same number of new atoms back (one pair spacing from random atoms, where there is room) and is kept if log S is no worse than gmdRegrowTol")
            ("gmdRegrowTol", po::value<float>(&gmd.regrowTol)->default_value(gmd.regrowTol), "velocity gas: regrow: largest allowed rise of the averaged log S")
            ("gmdMelt", po::value<float>(&gmd.melt)->default_value(gmd.melt), "velocity gas: hold this share of the cooling at the starting temperature (a liquid), then cool over the rest (ladder: every level, at gmdLadderT0)")
            ("gmdLadderCullLast", po::value<unsigned int>(&gmd.ladderCullLast)->default_value(gmd.ladderCullLast), "velocity gas: ladder: in the last this many levels, fix the atom size and let the cull thin the body by the data (0: off)")
            ("gmdLadderCullFrom", po::value<float>(&gmd.ladderCullFrom)->default_value(gmd.ladderCullFrom), "velocity gas: late cull: start culling at this share of each level's cooling (the fit reference is taken there)")
            ("gmdFinalCull", po::bool_switch(&gmd.finalCull), "velocity gas: ladder: after the last level, cull at a fixed atom size (gmdTargetRadiusBins, no rescaling) so the body thins to what the data needs")
            ("gmdFinalCullFrac", po::value<float>(&gmd.finalCullFrac)->default_value(gmd.finalCullFrac), "velocity gas: final cull: share of the atoms removed per cull")
            ("gmdFinalCullTol", po::value<float>(&gmd.finalCullTol)->default_value(gmd.finalCullTol), "velocity gas: final cull: largest allowed rise of the averaged log S over the full set")
            ("gmdPartnerT", po::value<float>(&gmd.partnerT)->default_value(gmd.partnerT), "velocity gas: partner force x 1/(1 + (T/this)^2): weak while the gas is liquid, full as it freezes (0: constant)")
            ("gmdBubble", po::bool_switch(&gmd.bubble), "velocity gas: degassing bubbles once nothing is left to cull: every cullEvery steps the atoms near a random atom are pushed radially outward; kept if log S is no worse than gmdBubbleTol")
            ("gmdBubbleRadius", po::value<float>(&gmd.bubbleRadius)->default_value(gmd.bubbleRadius), "velocity gas: bubble radius, x the pair size")
            ("gmdBubbleForce", po::value<float>(&gmd.bubbleForce)->default_value(gmd.bubbleForce), "velocity gas: bubble push at the centre, well depths / s (falls linearly to 0 at the radius)")
            ("gmdBubbleSteps", po::value<unsigned int>(&gmd.bubbleSteps)->default_value(gmd.bubbleSteps), "velocity gas: steps the bubble pushes")
            ("gmdBubblePer", po::value<unsigned int>(&gmd.bubblePer)->default_value(gmd.bubblePer), "velocity gas: bubbles per event = ceil(N / this), so they come more often as the atoms grow (0: one per event)")
            ("gmdBubbleTol", po::value<float>(&gmd.bubbleTol)->default_value(gmd.bubbleTol), "velocity gas: bubble: largest allowed rise of the averaged log S")
            ("gmdFinalRadiusBins", po::value<float>(&gmd.finalRadiusBins)->default_value(gmd.finalRadiusBins), "velocity gas: after the cull the pair size relaxes to 2 x this x bin width and stays fixed for the equilibration and refinement (0.495: diameter 0.99 bin width); 0: off")
            ("gmdRescaleSteps", po::value<unsigned int>(&gmd.rescaleSteps)->default_value(gmd.rescaleSteps), "velocity gas: rescale: steps over which the pair size relaxes to its new value (1: at once)")
            ("gmdAddInside", po::bool_switch(&gmd.addInside), "velocity gas: add moves may start from any atom, not only surface atoms")
            ("gmdMuStart", po::value<float>(&gmd.muStart)->default_value(gmd.muStart), "velocity gas: chemical potential at the start of the cooling, fading linearly to gmdMu (default: constant gmdMu)")
            ("gmdCullEvery", po::value<unsigned long>(&gmd.cullEvery)->default_value(gmd.cullEvery), "velocity gas: block cull: every this many steps remove a random gmdCullFrac of the atoms at once; kept if the fit after re-equilibration is no worse than gmdCullTol, else restored (0: off)")
            ("gmdCullFrac", po::value<float>(&gmd.cullFrac)->default_value(gmd.cullFrac), "velocity gas: block cull: share of the atoms removed at once")
            ("gmdCullFrom", po::value<float>(&gmd.cullFrom)->default_value(gmd.cullFrom), "velocity gas: block cull: first share of the cooling with culls")
            ("gmdCullUntil", po::value<float>(&gmd.cullUntil)->default_value(gmd.cullUntil), "velocity gas: block cull: last share of the cooling with culls")
            ("gmdCullTol", po::value<float>(&gmd.cullTol)->default_value(gmd.cullTol), "velocity gas: block cull: largest accepted rise of log S (averaged over the second half of the interval)")
            ("gmdCullAnchor", po::bool_switch(&gmd.cullAnchor), "velocity gas: block cull: compare with the fit of the first (full) set instead of the last kept one")
            ("gmdCullConnected", po::bool_switch(&gmd.cullConnected), "velocity gas: block cull: also restore when the body has come apart")
            ("gmdSoftEnd", po::value<float>(&gmd.softEndBins)->default_value(gmd.softEndBins), "velocity gas (well): the soft radius shrinks over the cooling to 2 x this x bin width (0: off)")
            ("gmdWell", po::bool_switch(&gmd.well), "velocity gas: pair potential with a hard core (gmdMinRadiusBins) and a flat attractive well out to the soft radius (from the Porod volume and N)")
            ("gmdRescale", po::bool_switch(), "velocity gas: the pair size follows the number of atoms (always filling the Porod volume) as add/remove/cull change it; data weight and band refer to gmdFraction x Porod count. This is the default; the switch is kept for old command lines")
            ("gmdNoRescale", po::bool_switch(&gmdNoRescale), "velocity gas: fixed pair size (from gmdFraction x Porod count, or gmdAtoms) instead of the default rescaling")
            ("gmdAtoms", po::value<unsigned int>(&gmd.atoms)->default_value(gmd.atoms), "velocity gas: number of atoms (0: gmdFraction x Porod count)")
            ("gmdMu", po::value<float>(&gmd.mu)->default_value(gmd.mu), "velocity gas: chemical potential for add/remove (well depths; > 0 favours adding)")
            ("gmdCoord", po::value<float>(&gmd.coordWeight)->default_value(gmd.coordWeight), "velocity gas: U-shaped coordination potential weight (well depths): atoms with fewer than gmdCoordMin smooth contacts are pushed to condense (0: off)")
            ("gmdCoordMin", po::value<float>(&gmd.coordMin)->default_value(gmd.coordMin), "velocity gas: coordination potential: penalise fewer contacts than this")
            ("gmdCoordMax", po::value<float>(&gmd.coordMax)->default_value(gmd.coordMax), "velocity gas: coordination potential: penalise more contacts than this (0: no upper wall)")
            ("gmdCoordDelay", po::bool_switch(&gmd.coordDelay), "velocity gas: hold the coordination potential off until the hull restraint is released (no hull: until the refinement), then ramp it in over gmdCoordRamp steps (default: on from the start)")
            ("gmdCoordRamp", po::value<unsigned long>(&gmd.coordRamp)->default_value(gmd.coordRamp), "velocity gas: MD steps over which the coordination potential is ramped in after the hull release")
            ("gmdTrials", po::value<unsigned int>(&gmdTrials)->default_value(gmdTrials), "velocity gas: condense this many times (short coolings of gmdTrialCool steps, seeds rngSeed, rngSeed+1, ...), keep the best by the fit, then refine it (1: one ordinary run)")
            ("gmdTrialCool", po::value<unsigned long>(&gmdTrialCool)->default_value(gmdTrialCool), "velocity gas: cooling steps of each trial condensation")
            ("gmdRelocate", po::value<float>(&gmd.relocateShare)->default_value(gmd.relocateShare), "velocity gas: refinement: relocation attempts (random atom to a free site next to the surface) per event as a share of the atoms, Metropolis at the MD temperature (0: off)")
            ("gmdRelocateLoose", po::bool_switch(&gmd.relocateLoose), "velocity gas: relocate atoms from the quarter with the fewest contacts instead of any atom")
            ("gmdJump", po::value<unsigned int>(&gmd.jumpRelax)->default_value(gmd.jumpRelax), "velocity gas: jump-and-relax in the refinement: relaxation MD steps after each jump before it is kept or undone by the Metropolis rule (0: off)")
            ("gmdJumpAtoms", po::value<unsigned int>(&gmd.jumpAtoms)->default_value(gmd.jumpAtoms), "velocity gas: atoms moved per jump")
            ("gmdSearch", po::value<float>(&gmd.searchShare)->default_value(gmd.searchShare), "velocity gas: adaptive simulated annealing in the refinement: relocation attempts per event as a share of the atoms (0: off)")
            ("gmdSearchEvery", po::value<unsigned int>(&gmd.searchEvery)->default_value(gmd.searchEvery), "velocity gas: MD steps between relocation events")
            ("gmdSearchAccept", po::value<float>(&gmd.searchAccept)->default_value(gmd.searchAccept), "velocity gas: target acceptance of the relocations while searching")
            ("gmdSearchHold", po::value<float>(&gmd.searchHold)->default_value(gmd.searchHold), "velocity gas: share of the refinement at the target acceptance before the search temperature is cooled")
            ("gmdValence", po::value<unsigned int>(&gmd.valence)->default_value(gmd.valence), "velocity gas: each atom is attracted only to its this many nearest atoms (its satisfaction group); other pairs only repel (0: plain Lennard-Jones)")
            ("gmdFade", po::value<float>(&gmd.fadeShare)->default_value(gmd.fadeShare), "velocity gas: fade-out removal in the refinement: groups of this share of the loosest atoms fade out over gmdFadeSteps, kept out by the Metropolis rule (0: off)")
            ("gmdFadeSteps", po::value<unsigned int>(&gmd.fadeSteps)->default_value(gmd.fadeSteps), "velocity gas: steps over which a fade-out group fades")
            ("gmdFadeBias", po::value<float>(&gmd.fadeBias)->default_value(gmd.fadeBias), "velocity gas: energy credit per removed atom in the fade-out decision (well depths; > 0 removes more)")
            ("gmdQuench", po::value<unsigned long>(&gmd.quenchSteps)->default_value(gmd.quenchSteps), "velocity gas: final energy minimisation steps (damped dynamics at T = 0)")
            ("gmdFriction", po::value<float>(&gmd.friction)->default_value(gmd.friction), "velocity gas: Langevin friction (low: atoms keep their momentum longer)")
            ("gmdDt", po::value<float>(&gmd.dt)->default_value(gmd.dt), "velocity gas: time step")
            ("gmdDataEvery", po::value<unsigned int>(&gmd.dataEvery)->default_value(gmd.dataEvery), "velocity gas: recompute the data force every this many steps")
            ("gmdSnapshots", po::value<unsigned int>(&gmdSnapshots)->default_value(gmdSnapshots), "velocity gas: write this many snapshots of each run to <prefix>_gmd_<run>_frames.pdb (one MODEL per frame)")
            ("gmdLattice", po::value<float>(&gmdLatticeFraction)->default_value(gmdLatticeFraction), "velocity gas: hand the model to the lattice with this many beads (x Porod count; e.g. 0.6) and refine it there as --staged does (0: off)")
            ("particleGas", po::bool_switch(&useParticleGas), "off-lattice particle gas (MD-like condensation) against P(r): writes one model per run, with its parameters and scores in the header")
            ("pgRuns", po::value<unsigned int>(&pgRuns)->default_value(pgRuns), "particle gas: number of runs (seeds rngSeed, rngSeed+1, ...)")
            ("pgSweeps", po::value<float>(&pg.sweeps)->default_value(pg.sweeps), "particle gas: cooling moves = pgSweeps x N ln N")
            ("pgLowT", po::value<float>(&pg.lowTSweeps)->default_value(pg.lowTSweeps), "particle gas: low-temperature moves = pgLowT x N ln N")
            ("pgFraction", po::value<float>(&pg.fraction)->default_value(pg.fraction), "particle gas: particles = pgFraction x Porod volume / bead volume")
            ("pgHullRatio", po::value<float>(&pg.hullRatio)->default_value(pg.hullRatio), "particle gas: convex hull restrained to at most this multiple of the Porod volume")
            ("pgHullKT", po::value<float>(&pg.hullKT)->default_value(pg.hullKT), "particle gas: hull restraint strength (kT at the tracking temperature)")
            ("pgClusterKT", po::value<float>(&pg.bodyKT)->default_value(pg.bodyKT), "particle gas: penalty per extra cluster (kT at the tracking temperature)")
            ("pgContactKT", po::value<float>(&pg.contactKT)->default_value(pg.contactKT), "particle gas: attraction per contact pair (kT at the tracking temperature)")
            ("pgAddRemove", po::value<float>(&pg.addRemove)->default_value(pg.addRemove), "particle gas: share of moves that add or remove a particle")
            ("pgBalance", po::value<float>(&pg.balance)->default_value(pg.balance), "particle gas: chemical potential in contacts per particle (with pgAddRemove)")
            ("pgTempRatio", po::value<float>(&pg.tempRatio)->default_value(pg.tempRatio), "particle gas: T_end / T_start")
            ("staged", po::bool_switch(&useStaged), "staged gas modelling: stage 1 scans the bead count against the fit and picks the sparsest on the plateau (at least 0.6 x Porod); stage 2 builds a gas model at that count and refines it at low temperature (contact potential, hull restraint, one body, bead count held in a band). Writes one refined model per run")
            ("stagedRuns", po::value<unsigned int>(&stagedRuns)->default_value(stagedRuns), "staged: independent runs (merge them for the consensus)")
            ("stagedFraction", po::value<float>(&stagedFraction)->default_value(stagedFraction), "staged: bead count as a fraction of the Porod count; 0 = estimate it with the scan")
            ("scanSeeds", po::value<unsigned int>(&scanSeeds)->default_value(scanSeeds), "staged: gas models per fraction in the scan")
            ("scanSweeps", po::value<float>(&scanSweeps)->default_value(scanSweeps), "staged: moves per scan model = scanSweeps x N ln N")
            ("refineSweeps", po::value<float>(&stRefineSweeps)->default_value(stRefineSweeps), "staged: refinement moves = refineSweeps x N ln N")
            ("refineShare", po::value<float>(&stShare)->default_value(stShare), "staged: contact potential's share of a typical move's energy change")
            ("refinePotential", po::value<int>(&stPotential)->default_value(stPotential), "staged: contact potential, 0 refine contactCost (minimum at 4), 1 flat from 4 to 9")
            ("refineBand", po::value<float>(&stBand)->default_value(stBand), "staged: bead count kept within (1 +- band) x the chosen count")
            ("refineHullRatio", po::value<float>(&stHullRatio)->default_value(stHullRatio), "staged: refinement hull restraint above this x Porod volume")
            ("refineHullWeight", po::value<float>(&stHullWeight)->default_value(stHullWeight), "staged: refinement hull restraint weight (0 = no hull term in the refinement)")
            ("refineAccept", po::value<float>(&stAccept)->default_value(stAccept), "staged: refinement starts where the median uphill move is accepted at this rate (higher = hotter)")
            ("refineTempDrop", po::value<float>(&stTempDrop)->default_value(stTempDrop), "staged: refinement temperature falls by this factor")
            ("refineAddRemove", po::value<float>(&stAddRemove)->default_value(stAddRemove), "staged: share of refinement moves that add or remove a bead")
            ("gasLattice", po::bool_switch(&useGasLattice), "gas lattice model: one anneal from a gas of beads on the lattice whose attraction grows as the temperature falls, then a low-temperature anneal as one body; this is the final model (no initial search, no refinement). Its options are the --pgas* ones")
            ("pgas", po::bool_switch(&usePGas), "same as --gasLattice (former name)")
            ("pgasFraction", po::value<float>(&pgasFraction)->default_value(pgasFraction), "pseudo-gas: starting beads as a fraction of the Porod volume")
            ("pgasContact", po::value<float>(&pgasContact)->default_value(pgasContact), "pseudo-gas: attraction at the end of cooling, kT per contact (ramped from 0)")
            ("pgasBody", po::value<float>(&pgasBody)->default_value(pgasBody), "pseudo-gas: penalty per extra body at the end of cooling, kT (ramped from 0)")
            ("pgasBalance", po::value<float>(&pgasBalance)->default_value(pgasBalance), "pseudo-gas: an added bead lowers the energy only with more than this many contacts (holds N steady)")
            ("pgasLowT", po::value<float>(&pgasLowT)->default_value(pgasLowT), "pseudo-gas: low-temperature anneal moves = pgasLowT x N ln N")
            ("pgasHullRatio", po::value<float>(&pgasHullRatio)->default_value(pgasHullRatio), "pseudo-gas: convex hull restrained to at most this multiple of the Porod volume (BSA crystal: 1.25)")
            ("pgasHullKT", po::value<float>(&pgasHullKT)->default_value(pgasHullKT), "pseudo-gas: hull restraint at the end of cooling, kT x N x (excess fraction)^2 (ramped from 0)")
            ("pgasHullRelease", po::value<float>(&pgasHullRelease)->default_value(pgasHullRelease), "gas: once condensed (one body, hull near the cap), scale the hull terms by this (0 = remove, 0.01 = 100x weaker, 1 = keep)")
            ("pgasHullReleaseBy", po::value<float>(&pgasHullReleaseBy)->default_value(pgasHullReleaseBy), "gas: release the hull terms at the latest at this fraction of the cooling")
            ("pgasAddRemove", po::value<float>(&pgasAddRemove)->default_value(pgasAddRemove), "pseudo-gas: share of moves that add or remove a bead")
            ("gasAddRemove", po::value<float>(&gasAddRemove)->default_value(gasAddRemove), "share of gas moves that add or remove a bead (default 0: number of beads fixed by the Porod volume; D_KL alone lets it drift down)")
            ("rngSeed", po::value<unsigned long>(&rngSeed), "random seed (reproducible runs); default: from the clock")
            ("mass", po::value<float>(&massKDa), "molecular mass (kDa): with --cemap also write a mass-constrained map with a hydration shell (refined_density_mass_*)")
            ("shellContrast", po::value<float>(&shellContrast)->default_value(shellContrast), "hydration shell electron density above bulk (e/A^3) for the mass map")
            ("particleDensity", po::value<float>(&particleDensity), "particle electron density (e/A^3) for the mass map, default 0.535 e/Da over the dry volume (protein ~0.44)")
            ;

    po::positional_options_description positionalOptions;
    positionalOptions.add("dat", 1);
    po::variables_map vm;

    try {
        po::store(po::command_line_parser(argc, argv).options(desc).positional(positionalOptions).run(), vm);

        // checking options list
        po::notify(vm);

        if (vm.count("help")) {
            std::cout << desc << "\n";
            return SUCCESS;
        }


        if (vm["dat"].empty()){
            std::cout << "**********************************" << std::endl;
            std::cout << " => NO DAT FILE LOADED or DETECTED" << std::endl;
            return ERROR_IN_COMMAND_LINE;
        }

        if (useGasLattice) usePGas = true;
        if (gmdNoRescale || gmd.latticeSize || gmd.radiusBins > 0) gmd.rescale = false;   // velocity gas: rescaling is the default; a fixed size given turns it off

        if (useGasMD && gmdLatticeFraction <= 0.0f){
            std::string prfile = datFiles[0];
            for (auto & f : datFiles) if (f.find("_pr") != std::string::npos){ prfile = f; break; }
            const unsigned long base = vm.count("rngSeed") ? rngSeed : (unsigned long)std::chrono::system_clock::now().time_since_epoch().count();
            unsigned long next = base;
            for (unsigned int k = 0; k < gmdRuns; k++){
                PofRData data(prfile, false);
                gmd.snapshots = gmdSnapshots;
                GasMDResult res;
                if (gmdTrials > 1){
                    // several short condensations; the best (smoothed P(r) score) is refined
                    GasMDParams tp = gmd; tp.coolSteps = gmdTrialCool; tp.holdSteps = 1; tp.quenchSteps = 0; tp.snapshots = 0;
                    std::vector<GasMDResult> trials; size_t best = 0;
                    for (unsigned int t = 0; t < gmdTrials; t++){
                        tp.seed = next++;
                        GasMD trial(&data, tp);
                        trials.push_back(trial.run());
                        const std::string tn = prefix + "_gmd_" + std::to_string(k + 1) + "_trial_" + std::to_string(t + 1) + ".pdb";
                        GasMD::writePDB(trials.back(), tn, "ikeTama --gasMD trial condensation " + std::to_string(t + 1) + " of " + std::to_string(gmdTrials));
                        printf("  TRIAL %2u  seed %lu  atoms %u (clusters %u)  smoothed score %.4E  score %.4E  hull %.2f Vp\n", t + 1, tp.seed,
                               trials.back().finalN, trials.back().clusters, trials.back().smoothScore, trials.back().score, trials.back().hullOverPorod);
                        if (trials.back().smoothScore < trials[best].smoothScore) best = trials.size() - 1;
                    }
                    printf("  BEST TRIAL %zu (seed %lu): refining it\n", best + 1, trials[best].params.seed);
                    GasMDParams rp = gmd; rp.coolSteps = 0; rp.start = trials[best].allPositions; rp.seed = trials[best].params.seed;
                    GasMD gas(&data, rp);
                    res = gas.run();
                } else {
                    gmd.seed = next++;
                    res = gmd.ladderStart > 0 ? GasMD::ladder(&data, gmd) : GasMD::condense(&data, gmd);
                }
                const std::string name = prefix + "_gmd_" + std::to_string(k + 1) + ".pdb";
                GasMD::writePDB(res, name, "ikeTama --gasMD run " + std::to_string(k + 1) + " of " + std::to_string(gmdRuns));
                SASTOOLS_UTILS_H::logger("WROTE", name);
                if (gmdSnapshots) GasMD::writeFrames(res, prefix + "_gmd_" + std::to_string(k + 1) + "_frames.pdb");
            }
            return SUCCESS;
        }

        if (useParticleGas){
            std::string prfile = datFiles[0];
            for (auto & f : datFiles) if (f.find("_pr") != std::string::npos){ prfile = f; break; }
            const unsigned long base = vm.count("rngSeed") ? rngSeed : (unsigned long)std::chrono::system_clock::now().time_since_epoch().count();
            for (unsigned int k = 0; k < pgRuns; k++){
                PofRData data(prfile, false);
                pg.seed = base + k;
                ParticleGas gas(&data, pg);
                ParticleGasResult res = gas.run();
                const std::string name = prefix + "_pg_" + std::to_string(k + 1) + ".pdb";
                ParticleGas::writePDB(res, name, "ikeTama --particleGas run " + std::to_string(k + 1) + " of " + std::to_string(pgRuns));
                SASTOOLS_UTILS_H::logger("WROTE", name);
            }
            return SUCCESS;
        }

        // print example input files
        if (vm.count("example")){
            std::cout << " " << vm.count("example") << std::endl;
            SASTOOLS_UTILS_H::logger("WRITING EXAMPLE INPUT", vm["example"].as<std::string >());
            Example examplar(vm["example"].as<std::string >());
            exit(0);
        }

        // can't use if seeded, setups a rectangular box
        if (vm.count("xaxis") && vm.count("yaxis") && vm.count("zaxis")){
            axesSet = true;
        }

        if (eta < 0 || lambda < 0 || mu < 0 || acceptanceRate < 0 || stov < 0 || percentAddRemove < 0){
            throw std::invalid_argument("  ERROR => INVALID SIGNED VALUE :");
        }

        if (vm.count("seed")){
            isSeeded = true;
            SASTOOLS_UTILS_H::logger("=> ", "SEEDED BUILD");
            SASTOOLS_UTILS_H::logger("INPUT PDB MODEL (SEED)", seedFile);
        }

        /*
         * mask is used for refining, reads in model and defines a limited search space
         */
        if (vm.count("mask")){
            if (!fileExists(maskFile)){ // check file exists
                // must include
                // volume of subunit
                // pitch (estimated from no symmetry model)
                // subunits per turn
                // width fiber (cylinder)
                // additonal symmetry : default C1
                logger("*** ERROR CANNOT READ FILE", maskFile);
                return 0;
            }
            mask = true;
        }

        /*
         * search space for elongated objects, should run after doing a spherical run to determine search
         * space parameters
         */
        if (vm.count("cylinder")){
            if (useCylinder){
                axesSet = false;
                if (cheight < 10 || cradius < 10){
                    throw std::invalid_argument("  ERROR => height and radius of cylinder too small");
                }
            }
        }



        /*
         * make seed from list of input files (akin to damstart.pdb)
         */
        if (vm["makeSeed"].as<bool>()){
            std::cout << "  => creating SEED FROM LIST OF FILES " << std::endl;
            std::vector<std::string> datfiles = vm["dat"].as<std::vector<std::string> >();
            PofRData data(datfiles[0], false);
            bead_radius = (float)(0.4999999999 * (data.getBinWidth()));
            KDE kde(fileList, bead_radius, 0.1);
            PointSetModel model(kde.getAverageDmin(), 2*kde.getCenteredMaxX(), 2*kde.getCenteredMaxY(), 2*kde.getCenteredMaxZ());
            kde.generateSeedFromInputFile(&model, &data, prefix);
            return SUCCESS;
        }

        /*
         * Cross-Entropy Refinement and Kernel Density Approximations to aligned set of models
         */
        if (vm["cemap"].as<bool>()){

            std::cout << "  => creating Density Map " << std::endl;
            std::vector<std::string> datfiles = vm["dat"].as<std::vector<std::string> >();

            std::string prfile = (endsWith(datfiles[0], "_pr.dat")) ? datfiles[0] : (endsWith(datfiles[1], "_pr.dat")) ? datfiles[1] : throw std::invalid_argument("  ERROR => No PR file specified :");;
            std::string sxfile = (endsWith(datfiles[0], "_sx.dat")) ? datfiles[0] : (endsWith(datfiles[1], "_sx.dat")) ? datfiles[1] : throw std::invalid_argument("  ERROR => No SX file specified :");;

            PofRData prdata(prfile, false);
            densrefine::Options options;

            IofQData iofqdata = IofQData(sxfile, false);
            iofqdata.extractData();
            if (iofqdata.getDmax() <= 0) iofqdata.setDmax(prdata.getDmax());   // no DMAX line in the _sx file
            iofqdata.setSeed(options.seed);              // the same working set (and densrefine result) every run
            iofqdata.makeWorkingSet();
            auto workingset = iofqdata.getWorkingSet();
            auto workingsetSmoothed = iofqdata.getWorkingSetSmoothed();
            float qmax = iofqdata.getQmax();
            auto & iofqToFit = useUnSmoothed ? workingset : workingsetSmoothed;

            /*
             * Two maps from the same aligned set:
             *  VOLUME map (always): total density from the Porod volume (protein: about 1.6 A^3 per Da hydrated,
             *     kDa = V / 1600), hydration contrast scanned (comes out ~0 because the prior is the hydrated envelope).
             *     Describes the hydrated, ensemble-averaged particle; its Rg matches the SAXS Rg.
             *  MASS map (--mass kDa): total density from the mass (dry volume), hydration shell at a fixed contrast
             *     (--shellContrast above bulk, particle density from --particleDensity or 0.535 e/Da). Describes one dry
             *     particle; its Rg should be the particle's own. It fits worse than the volume map when the solution is
             *     an ensemble (or the mass is wrong).
             */
            const double porodVolume = prdata.getVolume();
            options.massKDa = porodVolume/1600.0;
            if (options.massKDa <= 0) throw std::invalid_argument("  ERROR => cemap needs VOLUME in the P(r) file for the mass");
            logger("MASS FROM POROD VOLUME (kDa)", formatNumber((float)options.massKDa, 1));
            options.spacing = 0;   // take 2 x EDGE RADIUS of the aligned set
            if (cemapLambda >= 0){ options.lambdas = {(double)cemapLambda}; logger("DENSREFINE LAMBDA (fixed)", formatNumber(cemapLambda, 1)); }

            DensityMapper dm(maskFile);
            const densrefine::LambdaResult volumeResult = dm.refineModelDensity(iofqToFit, &prdata, options, "refined_density");

            if (vm.count("mass")){
                if (massKDa <= 0) throw std::invalid_argument("  ERROR => --mass must be > 0 (kDa)");
                densrefine::Options massOptions = options;
                massOptions.massKDa = massKDa;
                massOptions.shellContrast = shellContrast;
                massOptions.particleDensity = particleDensity;
                logger("MASS MAP: MASS (kDa)", formatNumber(massKDa, 1));
                const densrefine::LambdaResult massResult = dm.refineModelDensity(iofqToFit, &prdata, massOptions, "refined_density_mass");

                const double vDry = options.specvol*1.66054*massKDa*1000.0;
                printf("\n  densrefine VOLUME vs MASS map\n");
                printf("    %-8s %10s %10s %8s %6s %7s %7s\n", "map", "volume A^3", "chi2 work", "free", "DW", "lambda", "Rg");
                printf("    %-8s %10.0f %10.3f %8.3f %6.2f %7.1f %7.2f   refined_density_*\n", "volume", options.specvol*1.66054*options.massKDa*1000.0,
                       volumeResult.chiW, volumeResult.chiF, volumeResult.dw, volumeResult.lambda, volumeResult.rg);
                printf("    %-8s %10.0f %10.3f %8.3f %6.2f %7.1f %7.2f   refined_density_mass_*\n", "mass", vDry,
                       massResult.chiW, massResult.chiF, massResult.dw, massResult.lambda, massResult.rg);
                printf("    Porod volume / dry volume of the mass : %.2f  (1600/(1.66054 x specvol x 1000) = %.2f expected for a compact protein)\n",
                       porodVolume/vDry, 1600.0/(options.specvol*1.66054*1000.0));
                printf("    chi2 free mass / volume               : %.2f  (well above 1: one compact state at this mass does not explain I(q))\n\n",
                       massResult.chiF/std::max(1e-12, volumeResult.chiF));
            }
            return SUCCESS;
//            PofRData data(datfiles[0], false);
//            bead_radius = (float)(0.4999999999 * (data.getBinWidth()));
//
//            KDE kde(fileList, bead_radius, toppercent);
//
//            logger("Distribution-based lattice ", std::to_string(bead_radius));

//            if (sym.compare("C1") != 0) {
//                if (std::regex_match(sym, std::regex("(C|D)[0-9]+", ECMAScript | icase))) {
//                    // make an offset bound box based
//                    PointSetModel model(kde.getAverageDmin(), kde.getMinx(), kde.getMiny(), kde.getMinz(), kde.getMaxx(), kde.getMaxy(), kde.getMaxz(), sym);
//                    kde.map_refineSym(&model, &data, prefix);
//                    return SUCCESS;
//                } else if (std::regex_match(sym, std::regex("X[0-9]+", ECMAScript | icase))){
//
//                }
//
//            } else {
//                // create my universe using a spacing based on
//                //float kde_bead_radius = (bead_radius - kde.getDminStDev());
//                float kde_bead_radius = 0.75f*bead_radius;
//
//                PointSetModel model(kde_bead_radius, 2*kde.getCenteredMaxX(), 2*kde.getCenteredMaxY(), 2*kde.getCenteredMaxZ());
//                if (isSeeded){ // if refined model is available, use to bias initial map
//                    kde.add_prior(seedFile);
//                }
//                kde.map_refine(&model, &data, prefix);
//
//                return SUCCESS;
//            }
        }


        Objective minFunction;

        // load data file into Objective Function
        datFiles = vm["dat"].as<std::vector<std::string> >();
        if (datFiles.size() == 1) { // single phase modeling or refinement
            /*
             * should read in a cif file that is complete with Intensity data and P(r)-distribution
             * if user wants to model reciprocal space data, then program requires dmax estimate, qmax
             *
             * Reciprocal Space Modeling
             * 1. bin_width = qmax/PI
             * 2. dmax search space or box dimensions
             *
             * Real Space Modeling
             *
             *
             */
            minFunction.addDataObject(datFiles[0]);
            /*
             * two paths to take, modeling reciprocal- or real-space data
             */
            PofRData * mainDataset = dynamic_cast<PofRData*>(minFunction.getMainDataset());

            bead_radius = reduce ? (float)(mainDataset->getBinWidth()/4.0f) : (float)(mainDataset->getBinWidth() * std::sqrt(3) / 6.0);

            bead_radius = (bead_radius < 1) ? (float)mainDataset->getBinWidth()/2 : bead_radius;

            float interconnectivityCutOff = bead_radius * 2.001f;
            /*
             * SQUARE LATTICE
             */
//            bead_radius = mainDataset->getBinWidth()/(2*std::sqrt(2));
//            interconnectivityCutOff = bead_radius * 2.001f * std::sqrt(2);
            std::cout << "  =>        BEAD RADIUS :  " << bead_radius << std::endl;
            std::cout << "  =>          BIN WIDTH :  " << mainDataset->getBinWidth() << std::endl;

            /*
             * check that the specified axes make sense
             */
            if (axesSet) {
                if (xaxis / bead_radius < 10) {
                    throw "x-axis too small, increase (UNITS ANGSTROMS)";
                }
                if (yaxis / bead_radius < 10) {
                    throw "y-axis too small, increase (UNITS ANGSTROMS)";
                }
                if (zaxis / bead_radius < 10) {
                    throw "z-axis too small, increase (UNITS ANGSTROMS)";
                }
            }

            /*
             * for tetrahedron, radius of circumscribing sphere is 1.22*d_max
             * longest dimension on tetrahedron is along an edge which does not coincide with diameter of sphere
             * As a guess, 1.3 should work in most cases;
             */
            float searchSpace = (isSeeded && !refine) ? (mainDataset->getDmax() * 1.47f) : mainDataset->getDmax()*1.4f;

            /*
             * create Search Space Universe : PointSetModel
             */
            PointSetModel model;
            //model = PointSetModel(maskFile, searchSpace, bead_radius); // use this for high resolution modeling

            /*
             * CREATE SEARCH SPACE
             * USERS CAN SELECT CYLINDER, SPHERE OR BOX AS THEIR UNIVERSE
             * OR
             * SEARCH SPACE CAN COME FROM STARTING MODEL
             * THERE ARE DIFFERENT SEARCH SPACES DEPENDING ON SYMMETRY
             */
            if (sym.compare("C1") != 0) {

                if (std::regex_match(sym, std::regex("(C|D)[0-9]+", ECMAScript | icase)) ||
                    std::regex_match(sym, std::regex("X[0-9]+", ECMAScript | icase))) {

                    if (axesSet) {
                        model = PointSetModel(bead_radius, xaxis, yaxis, zaxis, sym);
                    } else if (useCylinder) {
                        model = PointSetModel(bead_radius, cheight, cradius, sym);
                    } else if (vm.count("seed") && (mask || refine)) {
                        /*
                         * use the PDBs in seedFile to mask the universe
                         */
                        model = PointSetModel(maskFile, searchSpace, bead_radius, sym, mask); // use this for high resolution modeling
                    } else {
                        searchSpace = mainDataset->getDmax()*1.3f;
                        model = PointSetModel(searchSpace, bead_radius, sym);
                    }

                } else if (useHelical) { // unrecognized symmetry
                    model = PointSetModel(hFile, bead_radius);
                }

            } else if (sym == "C1" || sym == "c1") { // no symmetry

                if (axesSet) {
                    model = PointSetModel(bead_radius, xaxis, yaxis, zaxis);
                } else if (useCylinder) {
                    model = PointSetModel(bead_radius, cheight, cradius);
                } else if (mask) {
                    model = PointSetModel(maskFile, searchSpace, bead_radius); // use this for high resolution modeling
                } else {
                    /*
                     * No assumptions, most basic model to create - spherical universe
                     */
                    model = PointSetModel(searchSpace, bead_radius);
                }
            }


            /*
             * SetUp Annealer
             */
            Anneal mainAnneal(highT,
                              percentAddRemove,
                              highTempRounds,
                              prefix,
                              alpha,
                              beta,
                              eta,
                              lambda,
                              mu,
                              multiple,
                              acceptanceRate,
                              interconnectivityCutOff
            );
            if (rngSeed > 0) mainAnneal.setRandomSeed(rngSeed);
            mainAnneal.setGasPhase(gasSweeps, gasCondenseSweeps);
            mainAnneal.refineSweeps = stRefineSweeps; mainAnneal.refineShare = stShare; mainAnneal.refinePotential = stPotential;
            mainAnneal.refineBand = stBand; mainAnneal.refineAddRemove = stAddRemove;
            mainAnneal.refineHullRatio = stHullRatio; mainAnneal.refineHullWeight = stHullWeight;
            mainAnneal.refineAccept = stAccept; mainAnneal.refineTempDrop = stTempDrop;
            // staged gas modelling: N scan (unless the fraction is given), then gas model + refinement per run
            auto runStaged = [&](PointSetModel & mdl) -> int {
                mainAnneal.setPseudoGasBalance(pgasBalance); mainAnneal.setPseudoGasPolish(pgasLowT);
                mainAnneal.setPseudoGasHull(pgasHullRatio, pgasHullKT); mainAnneal.setGasAddRemove(0.0f);
                mainAnneal.setPseudoGasHullRelease(pgasHullRelease, pgasHullReleaseBy);
                float frac = stagedFraction; std::string report;
                if (frac <= 0.0f){
                    std::vector<std::pair<float,double>> curve;
                    mainAnneal.setPseudoGas(gasSweeps, 1.0f, pgasContact, pgasBody, 1.0e-3f);
                    frac = mainAnneal.scanGasFraction(&mdl, mainDataset, scanSeeds, scanSweeps, curve, report);
                    std::ofstream scan(prefix + "_nscan.txt"); scan << report << "\n";
                } else report = "BEAD COUNT: " + std::to_string(frac) + " x Porod count (set by --stagedFraction, no scan)";
                const unsigned long base = vm.count("rngSeed") ? rngSeed : (unsigned long)std::chrono::system_clock::now().time_since_epoch().count();
                for (unsigned int k = 0; k < stagedRuns; k++){
                    mainAnneal.setRandomSeed(base + 104729*(k+1));
                    mainAnneal.setPseudoGas(gasSweeps, frac, pgasContact, pgasBody, 1.0e-3f);
                    if (!mainAnneal.createModelPseudoGas(&mdl, mainDataset, prefix + "_staged_gas_" + std::to_string(k+1))) continue;
                    mainAnneal.refineGasModel(&mdl, mainDataset, prefix + "_staged_" + std::to_string(k+1), report);
                }
                return SUCCESS;
            };
            // velocity gas handed to the lattice: the off-lattice model seeds the staged refinement
            auto runGasMDLattice = [&](PointSetModel & mdl) -> int {
                const unsigned long base = vm.count("rngSeed") ? rngSeed : (unsigned long)std::chrono::system_clock::now().time_since_epoch().count();
                const auto target = (unsigned int)std::lround(gmdLatticeFraction*mainDataset->getVolume()/(4.0/3.0*M_PI*std::pow(mdl.getBeadRadius()*std::sqrt(7.0)/2.0, 3)));
                for (unsigned int k = 0; k < gmdRuns; k++){
                    gmd.seed = base + k; gmd.snapshots = gmdSnapshots;
                    GasMDResult res = GasMD::condense(mainDataset, gmd);
                    const std::string tag = prefix + "_gmd_" + std::to_string(k + 1);
                    GasMD::writePDB(res, tag + ".pdb", "ikeTama --gasMD run " + std::to_string(k + 1) + " of " + std::to_string(gmdRuns));
                    if (gmdSnapshots) GasMD::writeFrames(res, tag + "_frames.pdb");
                    mainAnneal.setRandomSeed(gmd.seed);
                    mainAnneal.seedLatticeFromPositions(&mdl, res.positions, target);
                    char rep[200];
                    snprintf(rep, sizeof rep, "STARTING MODEL: velocity gas %s.pdb (%u atoms, score %.4E), lattice seed %.3f x Porod count",
                             tag.c_str(), res.finalN, res.score, gmdLatticeFraction);
                    mainAnneal.refineGasModel(&mdl, mainDataset, tag + "_lattice", rep);
                }
                return SUCCESS;
            };
            if (usePGas){
                mainAnneal.setPseudoGas(gasSweeps, pgasFraction, pgasContact, pgasBody, 1.0e-3f);
                mainAnneal.setPseudoGasBalance(pgasBalance);
                mainAnneal.setPseudoGasPolish(pgasLowT);
                mainAnneal.setPseudoGasHull(pgasHullRatio, pgasHullKT);
                mainAnneal.setPseudoGasHullRelease(pgasHullRelease, pgasHullReleaseBy);
            }
            mainAnneal.setGasAddRemove(gasAddRemove);


            /*
             *
             * de novo lattice modeling has two main approaches
             * Fastest optimized method creates the search space and precalculates the entire distance space
             * The fastest method will exceed the memory capacity of the CPU
             * If too large, we switch to slow mode (Direct Method)
             */
            std::string nameTo = "initial_" + prefix;

            /*
             * Following is for Direct Method
             * Does not precalculate the distances in the Universe
             * Should not be limited by size
             *
             */
            if (fast || (model.isUseDirectMethod() && !(std::regex_match(sym, std::regex("(C|D)[0-9]+", ECMAScript | icase)) &&
                                                        sym.compare("C1") !=
                                                        0))) { // set to true if too many beads in search space

                /*
                 *
                 * 1. refinement
                 *     - input PDB model is searched at low temp to produce a better model
                 * 2. seeded
                 *     - input PDB model is used as a scaffold for building new model
                 * 3. de novo
                 *     - no starting model, just build from scratch
                 */
                if (isSeeded && refine) { // direct method refine model
                    /*
                    * align all models using a program like damaver -a *.pdb
                    * realign damfilt or damstart to reference model if necessary
                    * Easy check is to open damfilt against the reference, should superimpose
                    * use this damfilt/damstart model as input for refined.
                    */
//                    if (!mainAnneal.initializeModelToRefine(&model, mainDataset, prefix, seedFile)) {
//                        return ERROR_UNHANDLED_EXCEPTION;
//                    }
//                    mainAnneal.refineHomogenousBodyASAHybridDirect(&model, mainDataset, prefix);

                } else if (isSeeded && !refine) { // SEEDED


                } else { // DE NOVO
                    if (useGasMD) return runGasMDLattice(model);
                    if (useStaged) return runStaged(model);
                    if (usePGas){
                        mainAnneal.setGasAddRemove(pgasAddRemove);
                        if (!mainAnneal.createModelPseudoGas(&model, mainDataset, prefix)) return ERROR_UNHANDLED_EXCEPTION;
                    } else {
                        if (!(!useCVX ? mainAnneal.createInitialModelGasPhase(&model, mainDataset, nameTo)
                                     : mainAnneal.createInitialModelCVXHullDirect(&model, mainDataset, nameTo))) {
                            return ERROR_UNHANDLED_EXCEPTION;
                        }
                        mainAnneal.refineHomogenousBodyASAHybridDirect(&model, mainDataset, prefix);
                    }
                }

            } else if (std::regex_match(sym, std::regex("X[0-9]+", ECMAScript | icase))) { // IDENTICAL SUBUNITS

                if ((refine && isSeeded)) {
                    /*
                     * align all models using a program like damaver -a *.pdb
                     * realign damfilt or damstart to reference model if necessary
                     * Easy check is to open damfilt against the reference, should superimpose
                     * use this damfilt/damstart model as input for refined.
                     *
                     * output file should have rotation matrix, cofm point for each subunit
                     *
                     */

                } else {

//                    if (!mainAnneal.createInitialModelSymmetryX(&model, mainDataset)) {
//                        return ERROR_UNHANDLED_EXCEPTION;
//                    }
//
//                    mainAnneal.estimateInterSubUnitDistancesX(&model, mainDataset);
//                    mainAnneal.refineHomogenousBodyASAHybridSymmetryX(&model, mainDataset, prefix);

                }

            }  else if (useHelical) {

//                if (!mainAnneal.createInitialModelHelicalSymmetry(&model, mainDataset)) {
//                    return ERROR_UNHANDLED_EXCEPTION;
//                }
//
//                mainAnneal.refineSymModelHelical(&model, mainDataset, prefix);


            } else { // This section uses PreCalculated Distances from Universe

                if (std::regex_match(sym, std::regex("(C|D)[0-9]+", ECMAScript | icase )) && sym.compare("C1") != 0 ) { // SYMMETRY CONSTRAINT

                    logger("SYMMETRY SET", sym);

                    /*
                     *
                     * 1. refinement
                     *     - no starting model, just build from scratch
                     * 2. de novo
                     *     - input PDB model is used as a scaffold for building new model
                     *
                     */
                    if (refine && isSeeded) { // with symmetry

                        /*
                         * align all models using a program like roku9 or damaver -a *.pdb
                         * realign damfilt or damstart to reference model if necessary
                         * Easy check is to open damfilt against the reference, should superimpose
                         * use this damfilt/damstart model as input for refined.
                         *
                         * MASKED search performs a normal search but within a highly defined search space
                         *
                         * Refinement takes a model and performs a low energy optimization since we are
                         * assuming we are close to the correct answer
                         *
                         */

                        if (!mainAnneal.initializeModelToRefineSym(&model, mainDataset, prefix, seedFile)) {
                            return ERROR_UNHANDLED_EXCEPTION;
                        }

                        // make masked universe from input seed and run refineSymModel
                        mainAnneal.refineSymModelRefine(&model, mainDataset, prefix);

                    } else { // masked Universe or not will be the set up for the following

                        if (neighborContactMin > 4) mainAnneal.setInterfaceRequirement(neighborContactMin, mu);

                        if (!mainAnneal.createInitialModelSymmetry(&model, mainDataset)) {
                            return ERROR_UNHANDLED_EXCEPTION;
                        }

                        mainAnneal.refineSymModel(&model, mainDataset, prefix);
                    }

                } else { // no symmetry
                    /*
                     *
                     * 1. refinement
                     *     - input PDB model is searched at low temp to produce a better model
                     * 2. seeded
                     *     - input PDB model is used as a scaffold for building new model
                     * 3. de novo
                     *     - no starting model, just build from scratch
                     */
                    if (isSeeded && refine) {

                        /*
                        * align all models using a program like damaver -a *.pdb
                        * realign damfilt or damstart to reference model if necessary
                        * Easy check is to open damfilt against the reference, should superimpose
                        * use this damfilt/damstart model as input for refined.
                        */
//                        if (!mainAnneal.initializeModelToRefine(&model, mainDataset, prefix, seedFile)){
//                            return ERROR_UNHANDLED_EXCEPTION;
//                        }
//
//                        mainAnneal.refineHomogenousBodyInputEx(&model, mainDataset, prefix);

                    } else if (isSeeded && !refine && !mask) { // SEEDED
                        /*
                         * use seeded if you have a starting atomistic model and would like to add to it
                         * for instance, structure of A and complex of AB, assuming in the bound state A is the same
                         * or if a domain is missing in A' and SAXS is of A (A' + missing domain)
                         */

                        if (fileExists(anchorFile)){ // check that anchor points exists in seedFile
                            std::cout << "*** READING ANCHOR FILE ***" << std::endl;
                            mainAnneal.setAnchorPoints(anchorFile, seedFile, &model);
                        }

                        std::cout << "*** CREATING INITIAL MODEL FROM SEED ***" << std::endl;
                        mainAnneal.createSeedFromPDB(&model, mainDataset, "reduced_seed", seedFile);
exit(0);
                        mainAnneal.refineHomogenousBodyASACVXSeeded(&model, mainDataset, prefix);

                    } else { // DE NOVO

                        if (totalModels == 1){

                            if (useGasMD) return runGasMDLattice(model);
                    if (useStaged) return runStaged(model);
                            if (usePGas){
                                mainAnneal.setGasAddRemove(pgasAddRemove);
                                if (!mainAnneal.createModelPseudoGas(&model, mainDataset, prefix)) return ERROR_UNHANDLED_EXCEPTION;
                            } else {
                                if (!(!useCVX ? mainAnneal.createInitialModelGasPhase(&model, mainDataset, nameTo)
                                             : mainAnneal.createInitialModelCVXHull(&model, mainDataset, nameTo))){
                                    return ERROR_UNHANDLED_EXCEPTION;
                                }
                                mainAnneal.refineHomogenousBodyASAHybridEx(&model, mainDataset, prefix);
                            }
                        }
                    }
                }


            }


        } else if (vm.count("components") == 1) {

            // read in file

            // validate multiphase file format
            return 1;

        }


    } catch (po::required_option& e){
        std::cerr << "ERROR: " << e.what() << std::endl << std::endl;
        return ERROR_IN_COMMAND_LINE;
    } catch (po::error& e){
        std::cerr << "ERROR: " << e.what() << std::endl << std::endl;
        return ERROR_IN_COMMAND_LINE;
    } catch (const std::invalid_argument& e){
        std::cerr << "ERROR: " << e.what() << std::endl << std::endl;
        std::cerr<<"Type "<<typeid(e).name()<<std::endl;
    }


    return 0;
}