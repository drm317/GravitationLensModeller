# Gravitational Lensing

This Java 21 project models strong gravitational lensing by a singular isothermal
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
lens from the deflection equation to the Java methods, output columns and
numerical tests that predict its magnifications and arrival times.

## Build and verification

Use Maven 3.8.7 or newer with JDK 21 or newer. Run `mvn -version` to
check the JDK Maven uses. The [Maven build](pom.xml) targets Java 21.
JUnit is a test dependency. The application uses only the Java standard library.

```sh
mvn clean verify
java -jar target/lensing.jar --help
```

Run `mvn test` for the tests alone or `mvn package` to test and build the
executable JAR. The POSIX shortcuts `./lens`, `./b1555` and `./plot` use
`target/classes` after `mvn compile` or any later build phase. You can also
run the packaged programs directly with `java -jar target/lensing.jar`,
`java -cp target/lensing.jar lensing.b1555.B1555` and
`java -cp target/lensing.jar lensing.plot.Plot`.

The test suite checks the analytical limits, finite
differences, image recovery and both command-line programs. It also compares
generated tables, metadata and binary rasters with the archived examples
and verifies that all three plotting commands produce readable PNGs.

### Maven project layout

| Directory | Contents |
|---|---|
| `src/main/java/lensing/physics` | Lens equations, ray tracing, point solver and arrival times |
| `src/main/java/lensing/cli` | Simulator, configuration and example runs |
| `src/main/java/lensing/b1555` | Discovery model, cosmology and parameter fitting |
| `src/main/java/lensing/io` | Shared CSV output |
| `src/main/java/lensing/plot` | Plot data readers and PNG rendering |
| `src/test/java/lensing` | JUnit tests for physics and command-line workflows |
| `src/test/resources/reference` | Archived comparison data and figures used by tests and documentation |
| `target` | Compiled classes, test reports and executable JAR |

### Development container

Open the repository in VS Code and select **Dev Containers: Reopen in Container**.
The [container](.devcontainer/devcontainer.json) includes OpenJDK 21 and
runs the tests during setup. The [debug configurations](.vscode/launch.json)
launch the default quad and B1555 models.

## General lens simulation

The default model produces four discrete images. The following calculation
adopts an illustrative time-delay distance of 1,000 Mpc and samples the
Fermat potential on a 200 × 200 grid.

```sh
mkdir -p output/quad
./lens --prefix output/quad/quad --time-delay-distance 1000 --fermat-grid 200
```

For a circular lens with two discrete images, specify the parameters directly.
The output directory must exist before execution.

```sh
mkdir -p output/double
./lens .2 0 .05 1 1 0 0 4 --point-only \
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
`./lens --help` lists the available options.

## CLASS B1555+375 reconstruction

```sh
mkdir -p output/b1555
./b1555 output/b1555/b1555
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
`output/b1555/`. Use a different prefix to choose another destination.

## Figures and reference data

Regenerate all four archived simulations under `examples/generated/` with the packaged example runner.

```sh
java -cp target/lensing.jar lensing.cli.Examples
```

After running the quad and B1555 commands above, plot their files using the original prefixes. Each command
accepts an optional `--output FILE.png`. The arrival plot requires a
raster and a Fermat grid from the same run.

```sh
./plot lens output/quad/quad
./plot arrival output/quad/quad
./plot b1555 output/b1555/b1555
```

These commands overwrite previous figures in `output/quad/` and `output/b1555/`.
Use a distinct output prefix to retain individual simulations. The
[archived results](src/test/resources/reference/) are available for comparison and remain
independent of generated outputs.

## Scientific modules

| Operation | Implementation |
|---|---|
| Evaluate deflection, lens mapping and Jacobian, trace critical curves and caustics | [Lens.java](src/main/java/lensing/physics/Lens.java) |
| Locate discrete images and classify stationary points | [PointSolver.java](src/main/java/lensing/physics/PointSolver.java) |
| Evaluate the Fermat potential and convert differences to time delays | [Fermat.java](src/main/java/lensing/physics/Fermat.java) |
| Integrate Gaussian surface brightness by inverse ray tracing | [RayTracing.java](src/main/java/lensing/physics/RayTracing.java) |
| Transform sky coordinates, match images and calculate observational residuals | [B1555Model.java](src/main/java/lensing/b1555/B1555Model.java) |
| Estimate model parameters by damped least squares | [B1555Fit.java](src/main/java/lensing/b1555/B1555Fit.java) |

The [physics package](src/main/java/lensing/physics/) exposes immutable records
for angles, models and results. The general simulator starts in
[Main](src/main/java/lensing/cli/Main.java) and writes files through
[Simulation](src/main/java/lensing/cli/Simulation.java). The case study starts in
[B1555](src/main/java/lensing/b1555/B1555.java). Both use the same
[point solver](src/main/java/lensing/physics/PointSolver.java).

## Licence

The project is distributed under the [Apache License, Version 2.0](LICENSE).
