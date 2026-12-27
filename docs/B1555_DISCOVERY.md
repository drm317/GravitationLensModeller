# CLASS B1555+375 — 1999 discovery model reproduction

This is a standalone C11 case study built on the Strong Lens v3.0 C physics
library. It reproduces **Marlow et al. (1999), Astronomical Journal 118,
654–658, DOI [10.1086/300987](https://doi.org/10.1086/300987)**,
specifically Tables 2, 4 and 5 and the critical-curve/caustic analysis of Fig. 6.
The original paper is available at
https://www.aoc.nrao.edu/~smyers/papers/1999AJ.Marlow.118.654-658.pdf.

Two experiments are deliberately separated:

1. **Forward reconstruction**: use the published Table 4 best-fit lens and
   source parameters as inputs. Independently solve the lens equation, compare
   with Table 5. No parameters are adjusted to the Table 5 predictions.
2. **Independent local refit**: use the published Table 4 as a starting point,
   but optimise the seven SIE parameters solely against the 11 MERLIN
   observables using an image-plane least-squares objective. This is not a
   claim of an exact reconstruction of the original minimiser.

## Run (macOS or Linux)

The only C dependency is libm. To build and reproduce:

    make b1555
    make reproduce
    make test

Or to specify an output prefix (parent directory must exist):

    ./b1555 results/b1555

The original general-purpose simulator can still be built with make lens.
See STRONG_LENS_V3.md for its usage; the original generic precomputed examples
are not bundled here, but can be generated with make examples. The new case
program is in src/b1555.c, using include/lens.h, include/point_solver.h,
src/lens.c and src/point_solver.c unmodified.

Optional plotting requires Python, NumPy and Matplotlib:

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install numpy matplotlib
    python tools/plot_b1555.py results/b1555

This uses C-produced CSVs and does not reproduce the original figure's pixels.
The new plot visualises the reconstructed critical and source-plane curves,
observed positions, predicted point positions, flux ratios and arrival times.

## Input data and historical assumptions

All positions are sky-plane angular offsets in arcsec, East positive, North
positive, relative to image A's observed origin. Astronomical plots reverse the
East-axis display. MERLIN 5 GHz observations (Table 2):

| Image | East (arcsec) | North (arcsec) | Flux (mJy) |
|---|---:|---:|---:|
| A | 0 | 0 | 17.0 |
| B | -0.0726 | 0.0480 | 9.7 |
| C | -0.4117 | -0.0280 | 8.3 |
| D | -0.1619 | -0.3680 | 1.3 |

Table 4 inputs:

- Model: singular isothermal ellipsoid (SIE), no external shear.
- Lens: East -0.1651, North -0.2403 arcsec.
- Source: East -0.1801, North -0.1532 arcsec.
- Velocity dispersion 133.394 km/s; minor/major projected mass ratio .4543.
- Major axis position angle 1.9689 degrees East of North.
- Assumed z_l=.5, z_s=1.5 and Einstein-de Sitter cosmology (Omega_m=1,
  Omega_Lambda=0, H0=100 h km/s/Mpc).
- Alternative redshift scenario in the paper: z_l=1, z_s=3.

These are the paper's assumptions (redshifts were not established in the
discovery analysis). Do not treat them as present-day measurements of the
object or as a current best cosmology.

### Transform and mass normalisation

The original solver is centered on the lens with its major axis along local x.
For sky point (E,N), subtract lens center and use basis major (sin PA,cos PA)
and minor (-cos PA,sin PA). The inverse rotation plus translation produces
East/North coordinates. All four images are matched one-to-one to observations
by the minimum sum of squared sky-coordinate distances; any non-quad or
incorrect parity configuration is rejected by the fit.

In EdS, the comoving radial distance is

    chi(z) = 2 c/H0 [1 - 1/sqrt(1+z)]

so D_ls/D_s = 1 - chi(z_l)/chi(z_s), and the time-delay distance is

    Ddt = chi_l chi_s / (chi_s - chi_l)

For Strong Lens's circularised SIE normalization,

    b = 4 pi (sigma/c)^2 (D_ls/D_s)  [radians]

and b is converted to arcsec. The forward model gives b=0.2569632355 arcsec
and Ddt=2197.3035117 h^-1 Mpc. Note b is a mass normalisation, not necessarily
the observed half-separation for a flattened lens.

The C solver integrates no empirical correction: it uses exact standard c,
the rounded Table 4 values and the v3 analytical SIE deflection, Jacobian
and Fermat potential. A physical delay is calculated using the time-delay
distance and the relative Fermat potential, with arcsec^2 -> rad^2 conversion.
Compute with h=1, then divide the tabulated h^-1 day numbers by the chosen h.
E.g. h=.7 gives a direct C-to-D delay around 3.90 days, holding the historical
cosmology fixed. The predicted delays are not observed time delays.

## Results

Direct Table 4 reconstruction vs Table 5 (coordinates in arcsec,
time delays relative to C in h^-1 days):

| Image | Paper E,N | C E,N | Paper signed mu | C signed mu | Paper delay | C delay |
|---|---|---|---:|---:|---:|---:|
| A | .0039,.0056 | .005216,.005067 | 8.20 | 7.99682 | .48 | .480543 |
| B | -.0753,.0436 | -.076164,.044204 | -7.64 | -7.43256 | .49 | .491618 |
| C | -.4127,-.0322 | -.413109,-.032153 | 2.78 | 2.77743 | 0 | 0 |
| D | -.1604,-.3664 | -.160465,-.366752 | -.50 | -.50399 | 2.73 | 2.732406 |

Largest angular separation from Table 5 is 1.420 mas (A); largest relative
magnification difference is about 2.72% (B); largest time-delay difference
is .00241 h^-1 days (D). All image parities agree. This is a very close,
but not exact, quantitative reconstruction. The original numerical code,
higher precision inputs and implementation details are unavailable here;
therefore the remaining differences cannot be assigned a unique cause.

Using the alternative paper redshifts, holding the angular model fixed,
Ddt=4239.705600 h^-1 Mpc and sigma=146.665 km/s. The A and D delays become
0.92721 and 5.27219 h^-1 days, respectively, consistent with the paper's
0.93 and 5.27 and sigma=146.7 km/s.

### Flux ratios and refitting

The discovery paper describes a 5 mas uncertainty in each coordinate and
20% uncertainties on flux densities. Eq. (1) uses a diagonal chi-square on
the eight positions and three ratios relative to A. In this implementation
the ratio uncertainty is sqrt(2)*.20*r, propagating the two independent
20% flux uncertainties and neglecting covariance between ratios sharing A.
This is an explicit reconstruction assumption, not a measured full covariance
matrix. With the actual rounded Table 5 predictions this definition gives
chi2/dof=2.63859, consistent with the published 2.6. The direct C model gives
2.62142. If instead 20% is assigned directly to each ratio, the rounded
Table 5 reduced chi-square is 4.31048, not 2.6.

| Ratio | MERLIN observed | Paper | C forward | Local refit |
|---|---:|---:|---:|---:|
| B/A | .57059 | .93171 | .92944 | .94434 |
| C/A | .48824 | .33902 | .34732 | .33393 |
| D/A | .07647 | .06098 | .06302 | .07456 |

The local fit starts at the published parameters and uses finite-difference
Levenberg-Marquardt steps in scaled coordinates, recomputing all images at
each step. It has 11 constraints, 7 parameters and 4 nominal degrees of
freedom. This independent fit gives chi2/dof=2.21557 (position contribution
2.24255 and ratio contribution 6.61973 before division by 4), in seven
iterations. Its parameters are:

| Parameter | Table 4/direct | Refit |
|---|---:|---:|
| b (arcsec) | .256963 | .252378 |
| q | .454300 | .498564 |
| PA (deg) | 1.968900 | 2.702508 |
| lens East | -.165100 | -.169035 |
| lens North | -.240300 | -.224810 |
| source East | -.180100 | -.182138 |
| source North | -.153200 | -.151305 |
| sigma (km/s) | 133.3940 | 132.1985 |

This is a local result for our explicitly stated error model, not a global
fit or proof of the original paper's unique minimum; neither the original
minimiser nor original unrounded inputs are available. The lower chi-square
does not imply a superior physical model or explain the flux discrepancy.
The smooth SIE still overestimates B/A and underestimates C/A. Later
Hsueh et al. (2016), MNRAS Letters 463, L51–L55,
https://doi.org/10.1093/mnrasl/slw146, found an edge-on disc could explain
the flux anomaly without invoking an additional dark matter subhalo.
That later model is not included in this historical reproduction.

## Files generated

- b1555_images.csv — observed data, published model, direct C predictions,
  refit predictions, differences from Table 5, ratios and delays for both
  redshift scenarios.
- b1555_parameters.csv — input vs refit, objective breakdown and alternate sigma.
- b1555_table4_curves.csv, b1555_refit_curves.csv — 1441 paired samples of
  critical curve, caustic and pseudocaustic, all in common East/North frame.
- b1555_refit_fermat.csv — 240x240 arrival-time surface in the sky frame.
- b1555_comparison.png — independently drawn four-panel scientific comparison.
- run.txt — console output.

## Verification and limitations

The original v3 9827 numerical assertions and command-line checks pass, plus a
case-specific regression test against the paper's positions (within 1.5 mas),
magnifications (within 3%), parities, delays (within .003 h^-1 days), objective
and output dimensions. Built/tested using GCC on Linux; native macOS/CMake not
tested in this environment. No FITS radio map, beam-convolved flux measurement,
PSF, disc, dark matter subhalo, external shear, uncertainty sampling or full
covariance modelling is implemented in the case study. This reproduces the
historical model's numerical predictions, not the original raw observations
or original fitting software.
