# Gravitational lensing documentation

The manual develops a single-plane singular isothermal ellipsoid with optional external shear. It follows the calculation from the observed ray direction to image positions, brightness and relative arrival times.

| Section | Purpose |
|---|---|
| [Theory](theory/README.md) | Fifteen chapters from thin-lens geometry to time-delay cosmography |
| [Numerical methods](numerical-methods/README.md) | Angular root search, numerical tolerances, quadrature and model fitting |
| [Experiments](experiments/README.md) | Reproducible calculations with expected results |
| [References](references/README.md) | Scientific sources organised by chapter |

For a first calculation, follow the [worked double](THEORY_TO_CODE.md).
For output formats and command options see the [simulator guide](STRONG_LENS_V3.md).
The [B1555+375 study](B1555_DISCOVERY.md) compares the published lens model with a local fit.
[Reference outputs](../src/test/resources/reference/README.md) provide archived data for comparison.

[Project and build instructions](../README.md)
