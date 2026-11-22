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

## Fixtures added
* `BSA_b_v2_pr.dat`, `BSA_b_v2_sx.dat` — current SCATTER output (dmax 88, qmax 0.354396, 10 bins of pi/qmax).
* `BSA_b_v1_pr.dat` — earlier SCATTER output (dmax 90.5, 10 bins, dmax qmax/pi = 10.68).
* `BSA_b_v2_aligned_set.pdb` — stand-in aligned set whose KDE reproduces the densrefine start map of BSA_b.

Add a new SCATTER `_pr.dat` to `INSTANTIATE_TEST_SUITE_P(SCATTER, ...)` in `RegressionDataInput.cpp` to cover it.
