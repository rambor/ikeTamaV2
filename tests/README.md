# ikeTama tests

One googletest binary, `ikeTama_test` (written to `build/`), with two groups:

| group | run | time | what |
|---|---|---|---|
| unit | `ctest -L unit` or `ikeTama_test --gtest_filter=-*Regression*` | ~20 s (2 s for the data-input tests) | data input, densrefine data path, MRC output, existing model/annealer tests |
| regression | `ctest -L regression` or `ikeTama_test --gtest_filter=*Regression*` | ~45 s | SCATTER fixtures self-consistent and read back exactly; densrefine on BSA_b end to end (volume + mass maps) |

Run from `build/` (the Example tests write there). Temporary files go to `testing::TempDir()`.

## Data-input tests
* `DataInputPofR.cpp` — SCATTER `_pr.dat` through SASTools `PofRData`: header values, Shannon bins, bin width
  (header `BIN WIDTH (delta r)`, else pi/qmax), the bead radius Iketama derives (binWidth sqrt(3)/6), label matching
  (SCATTER summary lines, lower case, CRLF), nm -> A, unbinned P(r) (exact bin integrals of a sphere), errors,
  distance -> bin conversion.
* `DataInputIofQ.cpp` — `_sx.dat` through `IofQData` as `--cemap` uses it: every data line, q range, dmax, working
  set (sorted subset, smoothed set = 4th column, every Shannon channel sampled), sx/pr consistency.
  `IofQKnownIssues.DISABLED_*` document behaviour to fix (run with `--gtest_also_run_disabled_tests`):
  working set seeded from the clock, no working set without DMAX, move assignment drops rg_sigma.
* `DataToDensrefine.cpp` — `makeData` rebinning/free set/bad points, `rebinForShannon`, `binIketama` vs
  `PofRData::convertToBin`, P(r) target bins of the Refiner, option checks, eta from electron densities.
* `MRCWriter.cpp` — MRC2014 header words, data order, origin = NSTART x voxel.
* `CommandLine.cpp` — `src/CommandLine.h` (replaces boost::program_options): long/short/`=` forms, grouped switches,
  unique prefixes, defaults and `vm.count`, vector accumulation and positional, and the error cases.

## GasMD tests (`GasMD.cpp`, src/GasMD.cpp: the off-lattice stage of `--gasMD`)
* Unit (`GasMDUnit`, `GasMDFreeN`, `GasMDLastBin`, `GasMDSpring`, ~5 s):
  * forces are minus the energy gradients (finite differences): pair terms (hard core, library histogram, contact
    target) and the data term (KL and squared score, empty-bin pull), one and two bead sizes, the gaussian histogram;
  * the fast vectorised data passes match the scalar pass; the smoothed score tracks ikeTama's hard score;
  * free bead count: the count stays within `gmdNMin..gmdNMax` x the start, the two-size mix stays near one half, and the
    per-bead arrays follow every addition and removal (forces checked again after 300 hot trials); fixed N never moves;
  * last-bin check: the longest pair is pushed apart (2 x the data-force cap, on its two ends, outwards) only when short
    of `(zeroBin - 1) x bin width`; the last bead beyond that reach is never removed;
  * dmax spring: the anchors are the farthest pair, the force is minus the gradient, anchor 0 adds nothing;
  * bad options throw (score, histogram, free-N limits, no starting model); `shareTarget` (unused, kept for reference).
* Regression (`RegressionGasMD`, ~40 s): BSA settles into one body with the data's Rg and no empty bin; a seed
  reproduces its model; DNA free N at floor 0.4 keeps every bin up to dmax for seeds 1-6 at 4 threads (without the
  last-bin check seed 3 ends with the last bin empty); the dmax spring holds its pair within 5% of dmax.
* `DataToDensrefine.cpp` `DensrefineLambda`: the lambda rule (`Refiner::selectionLimit`, `chooseLambda`): the old rule
  when min chi2 free >= 1; below 1 the noise is taken as at 1, so dsDNA (all chi2 << 1) chooses lambda 30, not 0.

Note: release builds use `-ffast-math`; moving code between functions changes the last bits and, through the MD, the
models. To check that a refactor keeps the logic, build old and new with `-fno-fast-math -ffp-contract=off` and compare.

## Fixtures added
* `BSA_b_v2_pr.dat`, `BSA_b_v2_sx.dat` — current SCATTER output (dmax 88, qmax 0.354396, 10 bins of pi/qmax).
* `BSA_b_v1_pr.dat` — earlier SCATTER output (dmax 90.5, 10 bins, dmax qmax/pi = 10.68).
* `BSA_b_v2_aligned_set.pdb` — stand-in aligned set whose KDE reproduces the densrefine start map of BSA_b.

Add a new SCATTER `_pr.dat` to `INSTANTIATE_TEST_SUITE_P(SCATTER, ...)` in `RegressionDataInput.cpp` to cover it.
