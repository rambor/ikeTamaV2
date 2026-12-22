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
    const size_t EXIT_COMMAND_LINE_ERROR = 1;
    const size_t SUCCESS = 0;
    const size_t EXIT_UNHANDLED_ERROR  = 2;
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
    std::string chemicalType, example;
    std::vector<std::string> pdbFiles;
    std::vector<std::string> datFiles;

    float bead_radius;

    //float volume;
    float highT, alpha=0.43, beta=0.1;
    float percentAddRemove = 0.91, lambda = 0.1, stov=0.001;//0.000051;

    float acceptanceRate = 0.44, eta = 0.473, mu = 0.01f; // 10^-4 to 10^-5 seems to be acceptable
    unsigned int highTempRounds;
    float xaxis, yaxis, zaxis, cheight=0, cradius=0, toppercent=0.00875;
    unsigned int multiple = 37, trials=21371;

    unsigned int totalModels=1, neighborContactMin=4;
    float massKDa = 0, shellContrast = 0.03f, particleDensity = 0;   // densrefine mass-constrained map (--cemap --mass)
    float cemapLambda = -1.0f;   // --cemapLambda: a single densrefine prior weight (< 0: the ladder)
    bool useGasMD = false; unsigned int gmdRuns = 1, gmdSnapshots = 0;   // hybrid: lattice levels, then GasMD
    GasMDParams gmd;
    bool useCVX = false; unsigned long rngSeed = 0;   // gas-phase initial model

    std::string sym, prefix, maskFile, seedFile, hFile, anchorFile, fileList;
    bool reduce=false, cemap=false, makeSeed=false, mask=false, useCylinder=false;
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
            ("highTempRounds,g", po::value<unsigned int>(&highTempRounds)->default_value(41269))
            ("percentAddRemove", po::value<float>(&percentAddRemove), "Sets probability of Add/Remove versus positional refinement")
            ("alpha", po::value<float>(&alpha)->default_value(alpha), "weight Contacts Distribution")
            ("beta", po::value<float>(&beta)->default_value(beta), "weight to minimize symmetry violations ")
            ("eta,e", po::value<float>(&eta)->default_value(eta), "compactness weight - rescaling weight")
            ("lambda,l", po::value<float>(&lambda), "connectivity weight, default is 10^-2")
            ("mu,m", po::value<float>(&mu)->default_value(mu), "convex hull weight, percentage of KL divergence")
            ("neighborContactMin,m", po::value<unsigned int>(&neighborContactMin)->default_value(neighborContactMin), "Convergence of neighbor contact minimum")
            ("nametag,p", po::value<std::string>(&prefix)->default_value("run"), "Name to tag output files")
            ("seed", po::value<std::string>(&seedFile), "Use specified input PDB as seed")
            ("mask", po::value<std::string>(&maskFile), "Use to mask the search universe")
            ("refine,f", po::bool_switch(&refine), "Refine input PDB model, file is specified using seed flag")
            ("anchor", po::value<std::string>(&anchorFile), "txt file containing description of anchors")
            ("acceptanceRate,r", po::value<float>(&acceptanceRate), "ASA acceptance rate, use a rate < 0.1 for refinement")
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
            ("cemap", po::bool_switch(&cemap), "CROSS-ENTROPY MAP from list of aligned models")
            ("makeSeed", po::bool_switch(&makeSeed), "create seed model from list of aligned models")
            ("useUnSmoothed", po::bool_switch(&useUnSmoothed), "Fit the unsmoothed I(q) (default: smoothed working set)")
            ("toppercent", po::value<float>(&toppercent), "TOP PERCENT of trials to select per round for CE optimization")
            ("example", po::value<std::string>(&example), "anchor, helical")
            ("cvx", po::bool_switch(&useCVX), "use the older CVX-hull initial search instead of the default gas phase (global moves on D_KL + hull volume, then low-temperature condensation)")
            ("gasMD", po::bool_switch(&useGasMD), "hybrid: lattice models at coarse resolution (6 Shannon channels, +3 per level while below the data's), then GasMD at the data's resolution from the last lattice model: a cooling liquid of beads (Langevin dynamics) under the P(r) data, a hard core and the library histogram of local density; writes <prefix>_gmd_<run>.pdb")
            ("gmdRuns", po::value<unsigned int>(&gmdRuns)->default_value(gmdRuns), "hybrid: number of runs (seeds rngSeed, rngSeed+1, ...)")
            ("gmdSizes", po::value<float>(&gmd.sizeRatio)->default_value(gmd.sizeRatio), "GasMD bead sizes: 1 one size (default); < 1 two sizes, half the beads with diameter d0 / gmdSizes (same total bead volume, P(r) weighted by volume; 0.8 the mixed mode)")
            ("gmdHist", po::value<std::string>(&gmd.histogram)->default_value(gmd.histogram), "GasMD local-density target: library (default); experiments: gaussian (the library's median and SD), none (data, empty bins and hard core only)")
            ("gmdAnchor", po::value<float>(&gmd.anchor)->default_value(gmd.anchor), "GasMD optional dmax spring: the two beads farthest apart at the start are held at dmax by a spring of this stiffness (x 1/s^2; 0: off, 20 tested). They are never removed with a free bead count")
            ("gmdFreeN", po::bool_switch(&gmd.freeN), "GasMD optional free bead count: while the gas cools, beads are added or removed by Metropolis on the fit, between gmdNMin and gmdNMax x the starting count (default: fixed N)")
            ("gmdNMin", po::value<float>(&gmd.nMin)->default_value(gmd.nMin), "GasMD free bead count (with gmdFreeN): the floor x the starting count (default 0.6; adjustable, 0.4 the lowest tested)")
            ("gmdNMax", po::value<float>(&gmd.nMax)->default_value(gmd.nMax), "GasMD free bead count (with gmdFreeN): the ceiling x the starting count (default 1.2)")
            ("gmdContact", po::bool_switch(&gmd.contacts), "GasMD: add a ranked target for the contact count (beads within 1.15-1.45 x the summed radii, cosine switch) relative to the model's mean, learned from bead models fitted to library P(r)s (on in the validated setting, with --gmdSizes 0.8)")
            ("gmdSnapshots", po::value<unsigned int>(&gmdSnapshots)->default_value(gmdSnapshots), "hybrid: write the lattice levels and this many GasMD snapshots of each run to <prefix>_gmd_<run>_frames.pdb (one MODEL per frame)")
            ("rngSeed", po::value<unsigned long>(&rngSeed), "random seed (reproducible runs); default: from the clock")
            ("cemapLambda", po::value<float>(&cemapLambda)->default_value(cemapLambda), "with --cemap: use this single prior weight lambda instead of the ladder and its choice (< 0: ladder)")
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
            return EXIT_COMMAND_LINE_ERROR ;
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
            // hybrid (--gasMD): lattice models at coarse resolution, 6 Shannon channels (bin width dmax /
            // channels, bead radius bin width x sqrt(3)/6) and 3 more per level while below the data's channels; the
            // first level is the SinglePhase model (initial search + refinement), each later level is seeded from the
            // last one (same bead volume) and refined as one body. Then GasMD at the data's resolution starts from the
            // last lattice model at a melt temperature and cools under the data, a hard core and the library histogram.
            auto runHybrid = [&]() -> int {
                const unsigned long base = vm.count("rngSeed") ? rngSeed : (unsigned long)std::chrono::system_clock::now().time_since_epoch().count();
                const double dmax = mainDataset->getDmax(), full = dmax/mainDataset->getBinWidth();
                std::vector<unsigned int> levels;
                for (unsigned int c = 6; c + 1.0 <= full; c += 3) levels.push_back(c);
                const float cutoff0 = mainAnneal.getInterconnectivityCutOff();
                if (levels.empty()) throw std::invalid_argument("--gasMD needs data with more than 7 Shannon channels");
                printf("  HYBRID  lattice levels:");
                for (unsigned int c : levels) printf(" %u", c);
                printf(" channels, then GasMD at the data's %.2f channels (bin width %.3f A)\n", full, mainDataset->getBinWidth());
                for (unsigned int k = 0; k < gmdRuns; k++){
                    const unsigned long seed = base + k;
                    const std::string run = prefix + "_gmd_" + std::to_string(k + 1);
                    std::vector<std::array<float,3>> pos; unsigned int beads = 0; double bwPrev = 0;
                    std::string summary = "lattice";
                    if (gmdSnapshots){ mainAnneal.framesFile = run + "_frames.pdb"; mainAnneal.framesPerStage = gmdSnapshots; std::ofstream(mainAnneal.framesFile, std::ios::trunc); }
                    for (size_t L = 0; L < levels.size(); L++){
                        PofRData lev(*mainDataset);
                        const double bw = dmax/levels[L];
                        lev.rebin((float)bw);
                        const auto r = (float)(bw*std::sqrt(3.0)/6.0);
                        PointSetModel lm(searchSpace, r);
                        mainAnneal.setInterconnectivityCutOff(r*2.001f);
                        mainAnneal.setRandomSeed(seed + 104729*(L + 1));
                        const std::string tag = run + "_L" + std::to_string(L + 1) + "_" + std::to_string(levels[L]) + "ch";
                        printf("  HYBRID  run %u level %zu: %u channels, bin width %.3f A, bead radius %.3f A\n", k + 1, L + 1, levels[L], bw, r);
                        const std::string stage = "L" + std::to_string(L + 1) + " " + std::to_string(levels[L]) + "ch";
                        if (L == 0){
                            mainAnneal.framesStage = stage + " initial";
                            if (!(!useCVX ? mainAnneal.createInitialModelGasPhase(&lm, &lev, "initial_" + tag)
                                          : mainAnneal.createInitialModelCVXHullDirect(&lm, &lev, "initial_" + tag))) return EXIT_UNHANDLED_ERROR;
                            mainAnneal.framesStage = stage + " refine";
                            mainAnneal.refineHomogenousBodyASAHybridDirect(&lm, &lev, tag);
                        } else {
                            mainAnneal.framesStage = stage + " refine";
                            const auto target = (unsigned int)std::lround(beads*std::pow(bwPrev/bw, 3.0));   // same bead volume
                            mainAnneal.seedLatticeFromPositions(&lm, pos, target);
                            mainAnneal.refineGasModel(&lm, &lev, tag, "HYBRID LEVEL " + std::to_string(L + 1) + ": " + std::to_string(levels[L]) + " channels");
                        }
                        const unsigned int total = lm.getTotalNumberOfBeadsInUniverse(), wl = lm.getStartingWorkingLimit();
                        std::vector<unsigned int> idx(total); lm.copyStartingModelIntoVector(idx);
                        pos.clear();
                        for (unsigned int i = 0; i < wl; i++){ const vector3 & v = lm.getBead(idx[i])->getVec(); pos.push_back({v.x, v.y, v.z}); }
                        beads = wl; bwPrev = bw;
                        summary += " " + std::to_string(levels[L]) + "ch:" + std::to_string(wl);
                    }
                    mainAnneal.setInterconnectivityCutOff(cutoff0);
                    GasMDParams q = gmd; q.seed = seed; q.snapshots = gmdSnapshots; q.start = pos;   // N = gmdFraction x Porod count
                    GasMD gas(mainDataset, q);
                    GasMDResult res = gas.run();
                    GasMD::writePDB(res, run + ".pdb", "ikeTama --gasMD run " + std::to_string(k + 1) + " of " + std::to_string(gmdRuns)
                                                      + "; " + summary + " beads");
                    SASTOOLS_UTILS_H::logger("WROTE", run + ".pdb");
                    if (gmdSnapshots) GasMD::writeFrames(res, run + "_frames.pdb", true);   // after the lattice frames
                    mainAnneal.framesFile.clear();
                }
                return SUCCESS;
            };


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
//                        return EXIT_UNHANDLED_ERROR;
//                    }
//                    mainAnneal.refineHomogenousBodyASAHybridDirect(&model, mainDataset, prefix);

                } else if (isSeeded && !refine) { // SEEDED


                } else { // DE NOVO
                    if (useGasMD) return runHybrid();
                    if (!(!useCVX ? mainAnneal.createInitialModelGasPhase(&model, mainDataset, nameTo)
                                 : mainAnneal.createInitialModelCVXHullDirect(&model, mainDataset, nameTo))) {
                        return EXIT_UNHANDLED_ERROR;
                    }
                    mainAnneal.refineHomogenousBodyASAHybridDirect(&model, mainDataset, prefix);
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
//                        return EXIT_UNHANDLED_ERROR;
//                    }
//
//                    mainAnneal.estimateInterSubUnitDistancesX(&model, mainDataset);
//                    mainAnneal.refineHomogenousBodyASAHybridSymmetryX(&model, mainDataset, prefix);

                }

            }  else if (useHelical) {

//                if (!mainAnneal.createInitialModelHelicalSymmetry(&model, mainDataset)) {
//                    return EXIT_UNHANDLED_ERROR;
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
                            return EXIT_UNHANDLED_ERROR;
                        }

                        // make masked universe from input seed and run refineSymModel
                        mainAnneal.refineSymModelRefine(&model, mainDataset, prefix);

                    } else { // masked Universe or not will be the set up for the following

                        if (neighborContactMin > 4) mainAnneal.setInterfaceRequirement(neighborContactMin, mu);

                        if (!mainAnneal.createInitialModelSymmetry(&model, mainDataset)) {
                            return EXIT_UNHANDLED_ERROR;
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
//                            return EXIT_UNHANDLED_ERROR;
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

                            if (useGasMD) return runHybrid();
                            if (!(!useCVX ? mainAnneal.createInitialModelGasPhase(&model, mainDataset, nameTo)
                                         : mainAnneal.createInitialModelCVXHull(&model, mainDataset, nameTo))){
                                return EXIT_UNHANDLED_ERROR;
                            }
                            mainAnneal.refineHomogenousBodyASAHybridEx(&model, mainDataset, prefix);
                        }
                    }
                }


            }


        }


    } catch (po::required_option& e){
        std::cerr << "ERROR: " << e.what() << std::endl << std::endl;
        return EXIT_COMMAND_LINE_ERROR;
    } catch (po::error& e){
        std::cerr << "ERROR: " << e.what() << std::endl << std::endl;
        return EXIT_COMMAND_LINE_ERROR;
    } catch (const std::invalid_argument& e){
        std::cerr << "ERROR: " << e.what() << std::endl << std::endl;
        std::cerr<<"Type "<<typeid(e).name()<<std::endl;
    }


    return 0;
}