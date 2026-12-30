# Gravitational Lensing

This C (C17) project models strong gravitational lensing by a singular isothermal
ellipsoid (SIE) with optional external shear. A circular mass distribution
gives the singular isothermal sphere (SIS) limit. The project provides two
executables that share the same lens equations.

- **`lens`** calculates point-image positions, signed magnifications, relative
  arrival times and critical curves. It also renders an extended Gaussian source.
- **`b1555`** reconstructs the published discovery model of CLASS B1555+375
  and independently fits the observed image positions and flux ratios.

## Scientific documentation

The [scientific manual](docs/README.md) includes a [15-chapter theory sequence](docs/theory/README.md),
[numerical methods](docs/numerical-methods/README.md), [reproducible experiments](docs/experiments/README.md)
and [scientific references](docs/references/README.md).

The [theory-to-code walkthrough](docs/THEORY_TO_CODE.md) follows a two-image
lens from the deflection equation to the C functions, output columns and
numerical tests that predict its magnifications and arrival times.

## Build and verification

The numerical code requires a C17 compiler, the C standard library and the
system mathematics library. The supplied presets require CMake 3.22 or later
and Ninja. The regression scripts require a POSIX shell and standard Unix
utilities. Run the following commands from the repository root.

```sh
cmake --preset debug
cmake --build --preset debug
ctest --preset debug
```

Each preset creates a separate directory under `build/`. Use the same preset
for configuration, compilation and testing.

| Preset | Compiler command | Purpose |
|---|---|---|
| `debug` | `gcc` | C17 development and debugging |
| `release` | `gcc` | Optimised C17 calculations |
| `clang` | `clang` | C17 compiler compatibility checks |
| `sanitize` | `clang` | AddressSanitizer and UndefinedBehaviorSanitizer |
| `c23` | `clang` | Experimental C23 build |

CTest runs numerical tests for the lens mapping, ray tracing, point-image
solver and Fermat potential, followed by regression tests for both executables.
The alternative command `make test` builds and tests the executables in the
repository root. With Make, use `./lens` and `./b1555` in the examples below.

### Development container

The [development container](.devcontainer/devcontainer.json) provides a Linux
toolchain and the plotting dependencies. Start Docker, open the repository in
Visual Studio Code with the Dev Containers extension installed, and select
**Dev Containers: Reopen in Container**. The initial setup builds the debug
preset and runs CTest. The supplied [debug configurations](.vscode/launch.json)
cover both executables. The container enables process tracing for debugging
and provides passwordless sudo. Use it with trusted project code.

## General lens simulation

The default model produces four discrete images. The following calculation
adopts an illustrative time-delay distance of 1,000 Mpc and samples the
Fermat potential on a 200 × 200 grid.

```sh
cmake --build --preset debug --target run_quad
```

For a circular lens with two discrete images, specify the parameters directly.
The output directory must exist before execution.

```sh
mkdir -p output/double
./build/debug/lens .2 0 .05 1 1 0 0 4 --point-only \
    --time-delay-distance 1000 --fermat-grid 200 --prefix output/double/double
```

| Positional arguments, in order | Default | Definition |
|---|---|---|
| `source_x source_y` | `0.04 0.03` | Source centre in arcseconds |
| `sigma` | `0.045` | Gaussian standard deviation in arcseconds |
| `b` | `1` | Angular mass normalisation in arcseconds |
| `q` | `0.7` | Minor-to-major axis ratio |
| `gamma1 gamma2` | `0 0` | Dimensionless external shear components |
| `field_width` | `4` | Width of the square image field in arcseconds |

The lens lies at the origin with its major axis along the x-axis. The solver
searches independently of the raster field and flags images outside it.
For a centred source behind a circular lens with zero shear and positive
mass, the solution is a continuous Einstein ring. Near caustics, check
solver warnings and increase `--solver-steps` to assess convergence.

### Data products

Each filename consists of the output prefix and a suffix from the table.

| Suffix | Contents |
|---|---|
| `_images.csv` | Discrete images in arrival order, residuals, parity, magnification and delays |
| `_critical.csv` | Image-plane critical curve and corresponding source-plane caustic |
| `_pseudocaustic.csv` | Limiting source positions as rays approach the singular centre |
| `.pgm`, `_parity.ppm` | Extended-source brightness and parity maps, omitted with `--point-only` |
| `_grid.csv` | Pixel-centre lens diagnostics requested with `--grid` |
| `_fermat.csv` | Fermat potential sampled with `--fermat-grid N` |
| `_config.json` | Input parameters, solver status and warnings |

Relative Fermat potentials are expressed in square arcseconds with respect
to the earliest discrete image. The `delay_days` column remains empty unless
`--time-delay-distance` supplies the distance in Mpc, including the lens
redshift factor. See [Strong-lens model and numerical methods](docs/STRONG_LENS_V3.md)
for the equations, sampling conventions and limitations. The command
`./build/debug/lens --help` lists the available options.

## CLASS B1555+375 reconstruction

```sh
cmake --build --preset debug --target run_b1555
```

The calculation uses the observations and model parameters reported by
[Marlow et al. (1999), *The Astronomical Journal*, 118, 654–658](https://doi.org/10.1086/300987).
The forward calculation uses the rounded parameters in Table 4. The local
Levenberg–Marquardt fit starts from those parameters and minimises residuals
for eight position coordinates and three flux ratios from Table 2. Table 5
provides an independent comparison of the predictions.

The fit assumes 5 milliarcsecond positional uncertainties and independent
20% flux-density uncertainties. It neglects covariance between ratios that
share image A as their denominator. The seven fitted parameters leave four
degrees of freedom.

| Quantity | Table 4 forward calculation | Local refit |
|---|---:|---:|
| Reduced χ² | 2.621420 | 2.215569 |
| Axis ratio | 0.454300 | 0.498564 |
| Velocity dispersion (km/s) | 133.394 | 132.199 |
| Predicted delay of D relative to C (h⁻¹ days) | 2.73241 | 2.34766 |

These values use the historical Einstein–de Sitter cosmology with assumed
lens and source redshifts of 0.5 and 1.5. The reconstruction is approximate.
The [case study](docs/B1555_DISCOVERY.md) describes the redshift assumptions,
observational constraints and differences from the published predictions.

The program writes the image catalogue, model parameters, both sets of
critical curves and caustics, and the refitted Fermat surface to
`output/b1555/`. With Make, `make reproduce` writes the results to `results/`.

## Figures and reference data

Plotting requires Python 3, NumPy, Matplotlib and Pillow. When CMake detects
Python at configuration time, the following targets regenerate the numerical
outputs and render PNG figures.

```sh
cmake --build --preset debug --target plot_quad
cmake --build --preset debug --target plot_b1555
```

The targets overwrite previous runs in `output/quad/` and `output/b1555/`.
Use a distinct output prefix to retain individual simulations. The
[archived results](reference/) are available for comparison and remain
independent of generated outputs.

## Scientific modules

| Operation | Implementation |
|---|---|
| Evaluate deflection, lens mapping and Jacobian, trace critical curves and caustics | [lens.c](src/lens.c) |
| Locate discrete images and classify stationary points | [point_solver.c](src/point_solver.c) |
| Evaluate the Fermat potential and convert differences to time delays | [fermat.c](src/fermat.c) |
| Integrate Gaussian surface brightness by inverse ray tracing | [ray_tracing.c](src/ray_tracing.c) |
| Transform sky coordinates, match images and calculate observational residuals | [b1555_model.c](src/b1555_model.c) |
| Estimate model parameters by damped least squares | [b1555_fit.c](src/b1555_fit.c) |

The [public headers](include/) expose the reusable lensing calculations.
[main.c](src/main.c) and [b1555.c](src/b1555.c) coordinate the two workflows.
[simulation.c](src/simulation.c) and [b1555_report.c](src/b1555_report.c)
produce the corresponding data products using shared [file handling](src/output.c).

## Licence

The project is distributed under the [Apache License, Version 2.0](LICENSE).
