# Building ikeTama on Windows

ikeTama builds on Windows with **MinGW-w64 (GCC)**. These notes use the MinGW that comes bundled with CLion. The code needs no changes for Windows: these instructions only set up the compiler and the two libraries ikeTama links against.

ikeTama depends on:

| Dependency | Where ikeTama looks | Notes |
|---|---|---|
| C++17 compiler with OpenMP | — | GCC (MinGW). MSVC is not supported: the build uses GCC flags and needs OpenMP ≥ 3.1 |
| CMake ≥ 3.14 | — | the one bundled with CLion is fine |
| SASTools | `$HOME/usr/local/lib/libSASTools.a`, `$HOME/usr/local/include/sastools/` | build from source, see below |
| qhull | `$HOME/libs/qhull-master/lib/libqhullstatic.a` (and `libqhullcpp.a`), headers under `$HOME/libs/qhull-master/src` | build from source, see below |
| googletest | bundled in `lib/google-tests` | 1.15.2; only needed for `ikeTama_test` |

ikeTama does not use Boost.

> **Rule 1: build SASTools, qhull and ikeTama with the same compiler.** Libraries from another MinGW, from MSVC, or copied from Linux or macOS will not link.
>
> **Rule 2: build every library on this machine.**

---

## 1. Set `HOME`

ikeTama's `CMakeLists.txt` finds SASTools and qhull through `$HOME`. Windows does not set `HOME` by default, so set it once for your user in Command Prompt:

```
setx HOME "%USERPROFILE%"
```

Restart CLion afterwards; programs only read environment variables when they start. To check, open a new window and run `echo %HOME%`. It should print `C:\Users\<you>`.

## 2. CLion toolchain and profiles

- **Settings → Build, Execution, Deployment → Toolchains.** Use the **MinGW** toolchain (CLion's bundled one is at `C:\Program Files\JetBrains\CLion <version>\bin\mingw`). Use this same toolchain for all three projects.
- **Settings → Build, Execution, Deployment → CMake.** Each project needs a **Release** profile using that toolchain. Put the CMake options given below in each profile's **CMake options** field, and something like `-j 8` in **Build options**.

To open a project, use **File → Open…**, select its **`CMakeLists.txt` file**, then choose **Open as Project**.

## 3. SASTools

1. Open SASTools' `CMakeLists.txt` as a project.
2. Release profile, CMake options:
   ```
   -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_INSTALL_PREFIX=C:/Users/<you>/usr/local
   ```
   Use `CMAKE_INSTALL_PREFIX`, not `DESTDIR`.
3. Select the **`install_SASTools`** target and **Build** it (the hammer, not Run). This target produces no program, so there is nothing to run.
4. Check that these exist:
   ```
   C:\Users\<you>\usr\local\lib\libSASTools.a
   C:\Users\<you>\usr\local\include\sastools\utils.h
   ```

## 4. qhull

1. Put the qhull source in `C:\Users\<you>\libs\qhull-master`, so that `qhull-master\CMakeLists.txt` and `qhull-master\src\` exist. For example, run `git clone https://github.com/qhull/qhull.git qhull-master` inside `C:\Users\<you>\libs`.
2. Open `qhull-master\CMakeLists.txt` as a project.
3. Release profile, CMake options:
   ```
   -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_INSTALL_PREFIX=C:/Users/<you>/libs/qhull-master -DBUILD_SHARED_LIBS=OFF
   ```
4. Build the **`install`** target.
5. Check that `C:\Users\<you>\libs\qhull-master\lib` holds `libqhullstatic.a` and `libqhullcpp.a`, dated today, with **no `.so` files**. To confirm the library is the right kind, in PowerShell:
   ```powershell
   & "C:\Program Files\JetBrains\CLion <version>\bin\mingw\bin\nm.exe" C:\Users\<you>\libs\qhull-master\lib\libqhullstatic.a | findstr qh_new_qhull
   ```
   The output should include a line ending in `T qh_new_qhull`.

## 5. ikeTama

1. Check out `master` (or `gas-models`). `main.cpp` should contain `namespace po = cli;` and no `#include <boost/…>`.
2. Open `CMakeLists.txt` as a project. The Release profile needs no special CMake options. `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` does no harm if left in.
3. Build **`ikeTama`**. The program is written to `build\ikeTama.exe` in the project folder, not to `cmake-build-release`.
4. Build and run **`ikeTama_test`**:
   ```
   build\ikeTama_test.exe --gtest_filter=-*Regression*     (unit tests, seconds)
   build\ikeTama_test.exe --gtest_filter=*Regression*      (regression runs, about a minute)
   ```
5. Quick run to compare with another machine:
   ```
   build\ikeTama.exe BSA_b_v2_pr.dat --gasMD --gmdHull 0 --gmdPartners 6 --gmdDataEvery 1 --gmdExchange 0 --gmdLadder 4 --rngSeed 31 -p chk
   ```
   The last `LADDER level 3 done` line should report 262 atoms in one cluster with Rg ≈ 28.1. The exact score can differ slightly between compilers and platforms (`-ffast-math`, OpenMP).

### Running outside CLion

A normal build needs the MinGW runtime DLLs at run time: `libgomp-1.dll`, `libstdc++-6.dll`, `libgcc_s_seh-1.dll` and `libwinpthread-1.dll`. They are in the toolchain's `bin` folder. Either add that folder to `PATH`, or copy the four DLLs next to `ikeTama.exe`.

A fully static `.exe` (`-DCMAKE_EXE_LINKER_FLAGS=-static`) currently fails to link with CLion's bundled MinGW (see Troubleshooting).

---

## Troubleshooting

| Error | Cause | Fix |
|---|---|---|
| `Compatibility with CMake < 3.5 has been removed from CMake` | CMake 4 rejects projects (here an old bundled googletest) that declare a minimum below 3.5 | Use googletest ≥ 1.15 (bundled now), or add `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` |
| `'_isatty' was not declared`, `'read' was not declared` (in `gtest-port.h`) | `qhull-master/src/libqhull` on the include path: qhull's `io.h` hides the system `<io.h>`; or an old googletest built as strict C++11 | Only `${QHULL_LOCALE}/src` on the include path (fixed in `CMakeLists.txt`); googletest ≥ 1.15 |
| `expected primary-expression before ')'` at a call that passes `near` | `near` and `far` are empty macros in the Windows headers | Don't use `near` or `far` as variable names (fixed in the sources) |
| `undefined reference to 'qh_new_qhull'`, `'qh_qh'`, … | The qhull libraries aren't MinGW builds (for example, copied from Linux), or were built with another compiler | Rebuild qhull with the same toolchain (section 4) |
| `undefined reference to '__intrinsic_setjmpex'`, `'__ms_vsnprintf'` | `-static` pulls in mismatched runtime libraries | Remove `-static` from the linker flags |
| `unsupported option '-fopenmp'` | Built with Apple clang or MSVC instead of GCC | Select the MinGW toolchain (on macOS: Homebrew `g++`) |
| `Target 'ikeTama' not found`, or Build greyed out | CLion has not loaded the CMake project (missing or broken `.idea`, or a failed CMake run) | Open the **CMake** tool window and read the first error. If needed, quit CLion, delete `.idea` and `cmake-build-*`, and reopen via `CMakeLists.txt` |
| `fatal error: boost/program_options.hpp` | An old checkout still uses Boost | `git pull`: current `master` and `gas-models` do not use Boost |
| `SASTools_LIB-NOTFOUND` / `QHULL_LIB-NOTFOUND` | `HOME` is not set, or a library is not installed where expected | Section 1; check the paths in sections 3 and 4 |

## Alternative: WSL2

If the Windows machine is only for running ikeTama, not for making a Windows `.exe`, WSL2 (Ubuntu) avoids most of the above. `HOME` is set, GCC and OpenMP work out of the box, and qhull comes from `sudo apt install libqhull-dev`. Build exactly as on Linux. Keep the code and runs in the Linux file system (`~/…`), not under `/mnt/c/…`, which is much slower.
