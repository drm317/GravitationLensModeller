# Strong-lens v3.0 — point images and time delays

A dependency-free C17 thin-lens simulator for galaxy-scale strong gravitational
lensing. Version 2 extends the original simulator with an analytical Jacobian,
signed point-source magnification, parity, critical curves, caustics and
the singular-origin pseudocaustic. Version 3 adds an image-plane-independent
point-source image solver, Fermat potential, stationary-point classification,
relative physical time delays (when a time-delay distance is provided), and
arrival-time surface diagnostics. The original eight positional arguments,
defaults, output image format and SIE normalisation are retained.

## Quick start (macOS or Linux)

On macOS, install Apple's Command Line Tools if you do not already have them:

    xcode-select --install

Extract the archive, then from its project directory:

    make
    make test
    ./lens

No external libraries are required: only the C standard library and libm.
Alternatively, on systems with CMake installed:

    cmake -S . -B build
    cmake --build build
    ctest --test-dir build --output-on-failure
    ./build/lens

Both build systems run the numerical and command-line regression tests.
The following command builds the general simulator directly.

    cc -O3 -std=c17 -Wall -Wextra -Iinclude src/main.c src/simulation.c src/output.c \
        src/lens.c src/ray_tracing.c src/fermat.c src/point_solver.c -lm -o lens

## Usage

    ./lens [source_x source_y sigma b q gamma1 gamma2 field_width] \
           [--pixels N] [--samples N] [--curve-points N] [--prefix PATH] [--grid] \
           [--point-only] [--solver-steps N] [--time-delay-distance MPC] [--fermat-grid N]

| Positional argument | Default | Meaning |
|---|---:|---|
| source_x | 0.04 | Gaussian source centre x (arcsec) |
| source_y | 0.03 | Gaussian source centre y (arcsec) |
| sigma | 0.045 | Gaussian source standard deviation (arcsec, not FWHM) |
| b | 1 | SIE mass-scale parameter (arcsec; Einstein radius for q=1) |
| q | 0.7 | Projected mass minor/major axis ratio |
| gamma1 | 0 | External shear component 1 |
| gamma2 | 0 | External shear component 2 |
| field_width | 4 | Width of square observed field (arcsec) |

Optional settings: pixels (16–4096; default 800), samples per dimension (1–16;
default 2, hence four samples per pixel), critical curve segments (16–100000;
default 1440), output prefix (default lens), and --grid for the full numerical
diagnostic grid. The prefix can include an existing directory. Parameters must be
finite, b nonnegative, q in [0.01,1], sigma and field_width positive and external
shear amplitude sqrt(gamma1^2 + gamma2^2) less than 1. Use physically reasonable
angular scales; this is not an arbitrary-precision solver.

New options:

| Option | Default | Meaning |
|---|---|---|
| --point-only | off | Skip brightness, parity and pixel grid rendering; still solve point images, curves and metadata. Cannot combine with --grid. |
| --solver-steps N | 4096 | Angular scan intervals for root search; 64–1,000,000 |
| --time-delay-distance MPC | unspecified | Positive time-delay distance Ddt in Mpc, already including (1+z_l) |
| --fermat-grid N | off | Write a separate N x N Fermat surface grid, sampled at pixel centres; 16–2048 |

The point-source solver uses (source_x, source_y) as the source position; sigma
only affects the extended Gaussian ray tracer. It solves outside the raster
field too, so field_width does not limit the recovered discrete images.

Examples:

    # Default four-image configuration
    ./lens --prefix quad --time-delay-distance 1000 --fermat-grid 200

    # Fast catalogue only, no raster (including physical delays)
    ./lens .2 0 .05 1 1 0 0 4 --point-only --time-delay-distance 1000 --prefix sis_double

    # Refine angular solver near caustic
    ./lens --point-only --solver-steps 32768 --prefix refined

    # Centred SIS Einstein ring
    ./lens 0 0 .05 1 1 0 0 4 --prefix ring

    # Off-centre SIS double
    ./lens .25 .1 .04 1 1 0 0 4 --prefix double

    # SIE with external shear
    ./lens .09 .04 .045 1 .7 .08 .04 4 --prefix shear

    # Full grid of local magnification and other lens properties
    ./lens --grid --pixels 200 --prefix diagnostic

    # Higher-resolution simulation
    ./lens --pixels 1600 --samples 3 --prefix highres

## Outputs

For prefix lens:

| File | Contents |
|---|---|
| lens.pgm | Lensed surface brightness, binary 16-bit big-endian PGM; peak unlensed source brightness = 1 |
| lens_parity.ppm | Pixel-centre parity, RGB: cyan positive, orange negative, dark critical/undefined |
| lens_critical.csv | Sampled critical curve in image plane, corresponding caustic in source plane, determinant residual |
| lens_pseudocaustic.csv | Source-plane limit of the singular lens centre |
| lens_config.json | Exact inputs, solver status/warnings, image count and ring radius; time-delay distance null when unspecified |
| lens_images.csv | Point-image catalogue, ordered by arrival time: theta, mapping residual, detA, signed and absolute mu, parity, stationary-point type, Fermat terms and relative delays, field membership |
| lens_fermat.csv | Optional arrival-time potential surface: theta_x, theta_y, fermat_arcsec2 |
| lens_grid.csv | Optional per-pixel centre theta, beta, A11, A12, A21, A22, detA, signed mu, total kappa/shear and parity |

CSV angular coordinates and image dimensions use arcseconds. The x coordinate
increases rightward and y upward; image file row 0 is the top of the field.
The CSV curve has a repeated endpoint to close it. A zero-mass model emits
header-only curve files. A mass singularity encountered exactly at the origin
has undefined map/Jacobian (CSV nan and undefined). An intensity sample exactly
at the singularity contributes zero; the isolated point has zero measure in the
continuous image.

The reported integrated Gaussian flux ratio estimates the **unsigned,
extended-source** magnification over the finite image field. Grid mu is a
**local signed** magnification and can diverge; it is not an integrated flux.
The point-image catalogue is independently evaluated at the point source
centre, not integrated over the Gaussian. Its total unsigned magnification is
the sum of absolute image magnifications (when the solver reports ok). A
large point/extended-source magnification difference is possible when a finite
source straddles a caustic. Delay days is blank when no Ddt was specified.
With Ddt, delays are relative to the first listed stationary image, not
absolute light travel times. A catalogue for a ring has a header only; the
metadata reports the radius and the status einstein_ring.

The edge brightness warning is a heuristic only: an image entirely outside the
field can still be missed, so check the field and repeat at larger resolutions.

For optional plotting, Python with NumPy, Matplotlib and Pillow is needed.
The plotter reads the C-generated PGM, PPM and CSVs; it does not reimplement
the lens equation.

    python3 -m venv .venv
    source .venv/bin/activate
    python -m pip install numpy matplotlib pillow
    python tools/plot_lens.py quad
    python tools/plot_arrival.py quad

A four-panel analysis PNG is generated, showing lensed emission and critical
curve, parity, complete source-plane topology, and caustic detail with the
source centre and 1- and 2-sigma contours. The new arrival plot shows
point-image positions over the lensed brightness and Fermat surface, a
relative delay chart and the image catalogue. It requires a run with
--fermat-grid and without --point-only.

Precomputed examples (including actual output CSVs, images and configs) are
in examples/generated. Run make examples to regenerate the C outputs; rerun
the plotter to refresh each analysis PNG.

## Physics and derivation

All angles use a consistent arcsec coordinate system. This is a single,
projected, thin-lens model with reduced deflections; distances/redshifts are
already absorbed into b. No explicit cosmology is required for these
dimensionless lens mappings.

Let theta=(x,y), R=sqrt(x^2+y^2), r=sqrt(q^2*x^2+y^2), and e=sqrt(1-q^2).
The SIE convention is unchanged from v1:

    alpha_x = b*sqrt(q)/e * atan(e*x/r)
    alpha_y = b*sqrt(q)/e * atanh(e*y/r)

For q=1, the SIS limit is alpha=b*theta/R. The external shear matrix is

    Gamma = [ gamma1   gamma2 ]
            [ gamma2  -gamma1 ]

and the lens equation is beta=theta-alpha-Gamma*theta.

The lensing potential Hessian from the SIE mass alone is obtained by
analytically differentiating the reduced deflection:

    H = b*sqrt(q)/(r*R^2) * [ y*y  -x*y ]
                            [ -x*y  x*x ]

For theta=R*(cos(phi),sin(phi)), let t=(-sin(phi),cos(phi)), so H=K*t*t^T
where K=b*sqrt(q)/r. Therefore the mapping Jacobian is

    A = I - Gamma - H
    kappa = (H11+H22)/2
    shear1 = gamma1 + (H11-H22)/2
    shear2 = gamma2 + H12
    det(A) = (1-kappa)^2 - shear1^2 - shear2^2
    mu_signed = 1/det(A)

The implementation uses the equivalent matrix determinant lemma for det(A),
which avoids subtraction of terms of order K^2 near the singularity. A
positive determinant preserves orientation, while a negative determinant
reverses it. For the assumed shear amplitude below 1 and positive SIE mass,
outside the tangential critical curve is positive and inside negative.

### Critical curve

Writing M=I-Gamma, det(A)=det(M)-K*t^T*adj(M)*t. With the subcritical
external shear assumption, the sole closed mass critical curve is given
analytically by its image-plane radial distance:

    Rcrit(phi) = b*sqrt(q)/sqrt(q^2*cos(phi)^2+sin(phi)^2)
                 * (1-gamma1*cos(2*phi)-gamma2*sin(2*phi))
                 / (1-gamma1^2-gamma2^2)

The CSV samples this expression, then maps each point using beta(theta).
No image raster contour extraction is required. In the SIS limit and zero
shear, Rcrit=b; the corresponding caustic collapses to the origin.

### Caustic and pseudocaustic

The true tangential caustic is the source-plane image of the critical curve,
where the ideal point-source magnification diverges. In the illustrated
moderately elliptical SIE without shear it has four cusps. Inside this
caustic (and the singular pseudocaustic) a point source generically has four
images; inside the pseudocaustic but outside the true caustic it has two.
Beyond both curves it has one. Extreme ellipticity/shear can change this
simple nesting, so do not apply these counts to all possible configurations.

The singular central mass has no finite radial critical curve. Its limiting
mapping beta=-alpha(unit direction) yields a pseudocaustic in the source
plane. Crossing it can remove or add an image at the singular origin without
requiring infinite magnification. It is provided separately, not presented
as a radial caustic.

### Point-image solver

Because the isothermal deflection is homogeneous of degree zero, write
theta=R*n(phi), with n=(cos(phi),sin(phi)) and R>0. Let M=I-Gamma. Then

    M*n*R = beta + alpha(n)
    F(phi) = cross(M*n, beta + alpha(n)) = 0
    R = dot(M*n, beta + alpha(n)) / dot(M*n,M*n)

For each angular root, a positive R is required; a negative R belongs to the
opposite ray and the singular R=0 is excluded. The solver finds roots using
the first two analytical angular derivatives. With t=(-sin(phi),cos(phi)),
m=M*n, mt=M*t, v=beta+alpha(n), K=b*sqrt(q)/sqrt(q^2*cos(phi)^2+sin(phi)^2),

    F'  = cross(mt,v) + K*cross(m,t)
    F'' = -F + 2*K*cross(mt,t) + K'*cross(m,t) - K*cross(m,n)

F'' is searched on a uniform angular mesh. Its sign-change roots partition
intervals for F', whose roots partition intervals for F. Bracketed roots are
refined by bisection. This resolves nearby root pairs at folds and triplets
near cusps without relying on the rendered image resolution. Each candidate
is mapped back to the source with the original C lens equation and checked
for a source-plane residual within 2e-10 times the angular scale max(b,|beta|).
The pure shear/no-mass and unsheared SIS cases are solved analytically.

The search is numerical, not a proof that every root has been isolated;
finite sampling of F'' can miss very close or highly degenerate structures.
When near a caustic, the program issues a warning based on determinant
magnitude or distance to a sampled caustic polyline. Increase --solver-steps
and compare catalogue counts, positions and residuals. A somewhat larger
step count is particularly useful for flattened or very strongly sheared
lenses. Values within floating-point tolerance of a stationary boundary
are merged, and determinant magnitude <= 1e-10 is treated as numerically
critical (parity 0, mu +inf as a sentinel, status unresolved). Such rows
do not establish a well-defined signed infinite magnification. Nearly
singular candidates are excluded with a warning. Status unresolved means
the discrete image count/photometry may not be reliable; status ok with a
warning also deserves refinement. The exactly aligned unsheared SIS
returns status einstein_ring instead of inventing discrete images. The
continuous ring has identical stationary Fermat potential along the circle,
but no catalogue of separate arrival times. The solver is bounded to at most
32 distinct images, and reports failure on capacity exhaustion.

### Fermat potential and time delays

For this scale-free SIE mass, Euler's homogeneous-function relation gives

    psi_mass(theta) = dot(theta,alpha(theta))
    psi_shear(theta) = 0.5*dot(theta,Gamma*theta)

Their gradient is the total reduced deflection. The potential is continuous
at the singular centre (zero there), although its derivative is undefined.

    Fermat(theta;beta) = 0.5*|theta-beta|^2 - psi_mass - psi_shear

Its first derivative in theta is beta(theta)-beta_source and its Hessian is
the mapping Jacobian A. Discrete images are stationary points. Negative
determinant denotes saddle; positive determinant and positive trace denote
minimum; positive determinant and negative trace denote maximum (the
classification is general; the supported singular isothermal model with
subcritical shear normally gives minima and saddles). Images are sorted
by ascending Fermat potential, ties by coordinates, and the first listed
image defines zero relative potential.

For angular coordinates in arcseconds, Fermat values are in arcsec^2. A
physical relative delay is

    delta_t = Ddt/c * (pi/(180*3600))^2 * delta_Fermat
    Ddt = (1+z_l) D_l D_s / D_ls

D_l, D_s and D_ls are angular-diameter distances. Enter Ddt in Mpc; the
program converts Mpc to metres and seconds to days. Do not multiply by
(1+z_l) again. At Ddt=1000 Mpc, one arcsec^2 corresponds to about 28.0005
days. No cosmological distances or redshifts are inferred in this version.
The time-delay distance used in the included examples is illustrative,
not a measurement of any actual astronomical lens.

For the default SIE quad at Ddt=1000 Mpc, the calculated point-source
catalogue is:

| Image | theta_x (arcsec) | theta_y (arcsec) | mu signed | Type | Relative delay (days) |
|---:|---:|---:|---:|---|---:|
| 1 | 0.177508 | 1.067870 | +4.509266 | minimum | 0 |
| 2 | 0.223094 | -0.998997 | +5.795464 | minimum | 1.737286 |
| 3 | 0.960908 | -0.131278 | -4.528580 | saddle | 3.237943 |
| 4 | -0.885992 | -0.088205 | -2.979832 | saddle | 5.307404 |

The corresponding total unsigned point-source magnification is 17.81314256.
For the extended default source it is 19.82848373 over the specified raster.

## Validation

Run make test. Automated tests cover:

- The identity mapping and pure external shear with zero mass.
- Analytical SIS image positions and signed magnifications for beta_x=.2
  and b=1: theta_x=1.2 and -.8, mu=+6 and -4.
- Finite-difference evaluation of the Jacobian in five lens configurations
  (including very flattened, nearly circular and sheared lenses).
- Symmetry of A; agreement between direct determinant, kappa/shear and
  rank-one determinant formulae.
- det(A)=0 and change of sign across critical curves.
- SIS caustic collapsed to the origin; pseudocaustic radius b.
- Independent principal-axis critical radii of unsheared SIE.
- CLI output dimensions, invalid inputs, singular grid centre and flux
  consistency against no-lens and aligned SIS results.
- Closed-form SIS Fermat values and delay (b=1, beta=.2: delta_Fermat=.4
  arcsec^2, 11.200201 days at Ddt=1000 Mpc).
- Pure shear, zero mass, doubles, quads, aligned ring, pseudocaustic and
  exact fold/cusp cases; resolved close cusp triplets on either side.
- Finite-difference Fermat gradients in six lens models and recovery of
  known images by solving their mapped sources; solver refinement checks.
- CLI image catalogue, Fermat grid dimensions, missing time-delay distance,
  point-only outputs, status metadata and invalid flags.

Finite-difference tolerances and analytical residual tolerances are in
tests/test_lens.c and tests/test_point_solver.c. The C tests report 3516
lens and ray-tracing assertions and 6317 additional point-solver / Fermat assertions. Example results on Linux with GCC using the Makefile:

| Configuration | Captured flux magnification | Max sampled abs(det A) |
|---|---:|---:|
| Default SIE quad | 19.82848373 | 4.72e-16 |
| Centred SIS, sigma=.05 | 50.13256549 | 3.33e-16 |
| SIE plus shear | 20.50012934 | 5.98e-16 |

## Project layout

    include/lens.h           Public physics interface
    src/lens.c               SIE/SIS, mapping, Jacobian, curves
    include/point_solver.h   Image catalogue interface
    src/point_solver.c       Image search and classification
    src/fermat.c             Fermat potential and physical delays
    src/ray_tracing.c        Extended-source sampling
    src/main.c               Command-line interface
    src/simulation.c         General simulation outputs
    src/output.c             Shared file handling
    tests/test_lens.c        Numerical and analytical assertions
    tests/test_point_solver.c Point-solver and Fermat assertions
    tests/test_cli.sh        CLI regression checks
    tools/plot_lens.py       Optional caustic/parity plotting
    tools/plot_arrival.py    Optional image/delay/potential plotting
    examples/generated/     Outputs from make examples
    Makefile                Build, tests and examples
    CMakeLists.txt           Alternative build configuration

## Scope and next steps

This is an exploratory scientific model, not a calibrated observational lens
inference tool. Assumptions: singular mass, fixed centre and orientation,
Gaussian source, one lens plane, uniform external shear. No PSF, noise, FITS, redshift-derived cosmology, multi-plane lensing,
fitting of observed data, or compact substructure yet. Image parity is evaluated
at pixel centres; finite sources may intersect multiple parity regions. This
release has been checked against analytical and finite-difference tests, but not
independently against an external modelling package. The Makefile was tested on
Linux; native macOS and CMake builds were not executed here.

Natural next steps: cosmological angular-diameter distances and time-delay distance from redshifts,
lens/source position angle and offsets, Sérsic source, NFW or composite mass
profile, then FITS/PSF + parameter inference.
