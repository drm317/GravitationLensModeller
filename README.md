# GravLens | Modern C development

A ready-to-open Visual Studio Code Dev Container containing the existing
Strong Lens v3 gravitational lens simulator and the CLASS B1555+375 discovery
model. Both programs share one C physics library. This is an integration of
the existing project, not a new fit or a change to the lens equations.

## 1. Open on macOS (Apple Silicon or Intel)

1. Install and start Docker Desktop: https://www.docker.com/products/docker-desktop/
2. Install VS Code: https://code.visualstudio.com/
3. Install the Microsoft **Dev Containers** extension (ms-vscode-remote.remote-containers).
4. Unzip the archive into your development directory. Open the **gravlens**
   folder in VS Code (File > Open Folder, or `code .` if the shell command is installed).
5. Press Cmd+Shift+P, select **Dev Containers: Reopen in Container**.
6. Wait for the first image build, extension installation, debug build and
   regression tests. This needs internet access on the Mac for packages.

The Linux container uses Ubuntu 24.04 LTS on the host architecture, including
ARM64 on an M-series Mac. Files remain in the project folder on the Mac; no
separate VM needs managing. Docker Desktop itself supplies a Linux VM.

The image includes GCC, Clang, clangd, GDB, LLDB, CMake, Ninja, Cppcheck,
clang-tidy, clang-format, cmocka, GSL, FFTW, OpenBLAS, CFITSIO, NumPy,
Matplotlib, Pillow, Git and Doxygen. The existing C engine needs only libm;
the additional libraries are installed for future work, not linked into it.
Python is installed from Ubuntu packages (no pip or virtualenv required
inside the container). Keep the workstation's Docker running.

## 2. Build and test

Open a VS Code integrated terminal after you have reopened in the container.
From the project root:

    cmake --preset debug
    cmake --build --preset debug
    ctest --preset debug

| Preset | Compiler | Standard | Purpose |
|---|---|---|---|
| debug | GCC | C17 | Day-to-day development and GDB |
| release | GCC | C17 | Optimised simulations |
| clang | Clang | C17 | Cross-compiler validation |
| sanitize | Clang | C17 | AddressSanitizer and UBSan |
| c23 | Clang | C23 | Experimental adoption of modern C features |

Use the same preset for configure/build/test; e.g. `cmake --preset release`,
`cmake --build --preset release`, `ctest --preset release`. Clang's C23
coverage depends on its version. Each preset has an independent build
directory. The default clangd compilation database is build/debug; to
inspect code using another preset change its --compile-commands-dir setting
in .devcontainer/devcontainer.json or the remote VS Code settings.

The 4 CTest groups run the two numerical suites (3,510 + 6,317 assertions),
the command-line regression script and the B1555 comparison regression
script. They use temporary output files and leave the reference data intact.

## 3. Reproduce B1555+375

One command generates both model CSVs and a PNG:

    cmake --build --preset debug --target plot_b1555

Open output/b1555/b1555_comparison.png in VS Code's Explorer, or open it
from Finder. Equivalently:

    mkdir -p output/b1555
    ./build/debug/b1555 output/b1555/b1555
    python3 tools/plot_b1555.py output/b1555/b1555

For modelling without plotting use:

    cmake --build --preset debug --target run_b1555

The source includes the observations from Marlow et al. (1999), AJ 118,
654–658, DOI 10.1086/300987; the published Table 4 parameters and the
observed and predicted image values are embedded in src/b1555.c.
The program calculates the historical SIE forward reconstruction and the
independent local image-plane refit, reporting the two separately.

Expected reference values (using the original historical cosmology):

| Quantity | Forward model | Independent local refit |
|---|---:|---:|
| Reduced chi-squared | 2.621420 | 2.215569 |
| Axis ratio | 0.454300 | 0.498564 |
| Velocity dispersion (km/s) | 133.394 | 132.199 |
| C-to-D delay (h^-1 days) | 2.73241 | 2.34766 |

See docs/B1555_DISCOVERY.md for full derivation, the original observations,
the published predictions, differences and error assumptions. This is a
close, **not exact** reconstruction of the historical numerical model; the
time delays are predictions, not measurements.

Generated files: image catalogue, parameter and chi-square table, forward
and refit critical curves and caustics, refit Fermat surface and comparison
PNG. These files can be loaded directly into Python or spreadsheet tools.

## 4. Run the general lens simulator

    cmake --build --preset debug --target plot_quad

This runs the default elliptical lens with an illustrative time-delay
distance of 1000 Mpc and generates its image-plane and arrival-time plots
under output/quad/. To use different parameters:

    ./build/debug/lens --help
    mkdir -p output/double
    ./build/debug/lens .2 0 .05 1 1 0 0 4 --point-only --time-delay-distance 1000 --fermat-grid 200 --prefix output/double/double
    python3 tools/plot_arrival.py output/double/double

The 8 positional arguments are source x, source y, source sigma, mass
normalisation b, axis ratio q, shear gamma1, shear gamma2 and field width
(angular values in arcsec). For a centred circular Einstein ring:

    mkdir -p output/ring
    ./build/debug/lens 0 0 .05 1 1 0 0 4 --prefix output/ring/ring
    python3 tools/plot_lens.py output/ring/ring

See docs/STRONG_LENS_V3.md for the mathematical model, options and output
formats. Its original usage examples refer to the separate Makefile build
(and reference outputs); use the build/debug/ paths above with CMake.

## 5. Debug in VS Code

From the Run and Debug view choose **Debug B1555+375 discovery model** or
**Debug generic quad lens**. Place a breakpoint in src/b1555.c, src/main.c
or the shared src/lens.c / src/point_solver.c and press F5. A pre-launch
task creates the output directories and performs a debug build.

Use Terminal > Run Task for **Generate B1555 model and plot**, **Generate
quad model and plots**, **Run regression tests**, or **Run sanitizer tests**.
Cmd+Shift+B runs the default debug build.

Static analysis (run after configuring debug):

    clang-tidy -p build/debug src/lens.c src/point_solver.c src/b1555.c src/main.c
    cppcheck --enable=warning,style,performance,portability -Iinclude src

Formatting on save is enabled with the supplied .clang-format; the
original source formatting is retained in the delivered archive.

## 6. Architecture

    gravlens/
      .devcontainer/       Docker and VS Code Dev Container
      .vscode/             Build, run, test and GDB configurations
      include/             Lens API and point-image solver API
      src/
        lens.c             Analytic SIE/SIS and external shear library
        point_solver.c     Image finding, parity and Fermat delays
        main.c             General-purpose simulator CLI (lens)
        b1555.c            Historical discovery model and local fit (b1555)
      tests/               Numerical and CLI regression suites
      tools/               Python plotting scripts (headless PNG output)
      docs/                Original scientific documentation
      reference/           Archived results from the two earlier projects
      CMakeLists.txt       Shared library, executables, tests, plotting targets
      CMakePresets.json    GCC, Clang, C23, sanitizer configurations
      Makefile             Fallback native GCC/Clang build
      build/               Generated build trees (not supplied)
      output/              Generated results (not supplied)

The custom run/plot targets always regenerate their respective outputs in
output/ and overwrite previous runs there regardless of preset. To preserve
a new run, copy its files or use a separate output prefix. Archived files
in reference/ are kept unchanged and serve as comparison examples, not
required inputs. They include earlier PNGs, CSVs and images, so you can
inspect them before running the container.

### Fallback without CMake

Use `make test` from the project root if you have GCC or Clang, make, a
POSIX shell and standard command-line utilities. It builds the executables
in the project root, not build/debug. To regenerate B1555:
`make reproduce`, then `python3 tools/plot_b1555.py results/b1555`
(with NumPy, Matplotlib and Pillow installed). `make clean` deletes the
root binaries and generated generic example outputs, not reference data.

## 7. Verification and limitations

Validated on Linux with GCC 14.2 using both C17 debug (-O0 -g) and optimised
(-O2) builds: all 9,827 original numerical assertions and both CLI
regression scripts passed. All three plotting scripts ran successfully with
fresh simulation output. The B1555 console output matched the archived
reference output exactly. The source, headers, original regression tests
and plotting scripts match the prior saved B1555 project byte-for-byte;
the v3 shared physics sources and headers also match.

Both executables also compiled in GCC's C2x mode, and the B1555 run matched the
archived console output. The point-solver numerical suite passed under GCC
UBSan. The original source has one sign-conversion warning in the PGM writer
under the additional -Wconversion flag. It was left unchanged to preserve the
existing simulator.

Docker, CMake, Ninja and Clang were not installed on the verification host;
the actual Docker build, CMake presets, Clang/ASan and interactive VS Code GDB
session could not be executed here. These are configured, not runtime-verified
on macOS. The supplied Makefile provides a verified alternative compilation
route. Docker package versions are not immutably pinned. The container enables
SYS_PTRACE for development debugging and passwordless sudo for the local
development user; use it only with trusted project code. No ports are exposed.

The scientific limitations and assumptions remain those in the original
scientific documentation. Neither the data nor the model equations were
changed as part of this integration.
