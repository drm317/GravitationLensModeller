# Gravitational lensing from equations to Java

[Scientific manual](README.md) · [Theory chapters](theory/README.md) · [Experiments](experiments/README.md)

How can two images of one source arrive at different times? In this model each
image is a stationary point of the same **Fermat potential**. Its gradient
locates the images, its curvature determines their magnifications and its
value gives their arrival order. The code computes these quantities in
separate functions that can be checked against one another.

| Scientific question | Entry point | Result |
|---|---|---|
| Where does this ray originate? | [`Lens.map`](../src/main/java/lensing/physics/Lens.java) | Source-plane position |
| How does a small patch change shape and area? | [`Lens.evaluate`](../src/main/java/lensing/physics/Lens.java) | `Lens.Evaluation`, `det` and `mu` |
| Where are all the images of a given point? | [`PointSolver.solve`](../src/main/java/lensing/physics/PointSolver.java) | `PointSolver.Solution` with status and warnings |
| Which image arrives first? | [`Fermat.at` and `Fermat.delayDays`](../src/main/java/lensing/physics/Fermat.java) | Potential components and relative delays |
| What does an extended source look like? | [`RayTracing.pixel`](../src/main/java/lensing/physics/RayTracing.java) | Mean surface brightness in one pixel |

## A double image you can calculate by hand

Take a singular isothermal sphere (SIS) with Einstein radius $b=1$ arcsec,
zero external shear and a source at $(B,0)=(0.2,0)$ arcsec. The deflection
has magnitude $b$ and points radially outwards in the lens equation's sign
convention. On the horizontal axis the equation becomes

$$
B=x-b\,\mathrm{sgn}(x).
$$

The positive branch gives $x=B+b=1.2$ and the negative branch gives
$x=B-b=-0.8$. Both rays map back to the same source. For this lens the
Fermat potential is $\Phi=(x-B)^2/2-b|x|$ and the signed magnification is
$\mu=(1-b/|x|)^{-1}$. Substituting the two positions gives the following
[image catalogue](../src/test/resources/reference/strong-lens-v3/double_images.csv).

| Quantity | Outer image | Inner image |
|---|---:|---:|
| `theta_x` (arcsec) | 1.2 | −0.8 |
| `geometric_arcsec2` | 0.5 | 0.5 |
| `mass_potential_arcsec2` | 1.2 | 0.8 |
| `fermat_arcsec2` | −0.7 | −0.3 |
| `relative_fermat_arcsec2` | 0 | 0.4 |
| `mu_signed` | +6 | −4 |
| `type` | minimum | saddle |
| `delay_days` at 1,000 Mpc | 0 | 11.200201 |

The geometric terms are equal. The difference in mass potential accounts
for the entire delay, $\Phi_\mathrm{inner}-\Phi_\mathrm{outer}=2bB$.
The inner image reverses orientation. Its flux is four times the unlensed
point-source flux, so the two images together give a factor of ten.

![Fermat surface for the spherical double with a minimum and a saddle](../src/test/resources/reference/strong-lens-v3/double_arrival.png)

Reproduce the calculation from the repository root with Maven.

```sh
mvn compile
mkdir -p output/double
./lens .2 0 .05 1 1 0 0 4 --point-only \
    --time-delay-distance 1000 --fermat-grid 200 --prefix output/double/double
cat output/double/double_images.csv
```

The third argument is the Gaussian width. It has no effect on point images.
[`Csv.surface`](../src/main/java/lensing/io/Csv.java) samples $\Phi$ at pixel centres
in `double_fermat.csv`. The solver evaluates $\Phi$ at the actual image
positions independently of this grid. Increasing `--fermat-grid` therefore
improves the plotted contours without changing the catalogue.

## From projected mass to a ray

The single thin lens uses angular coordinates in arcseconds. Write
$\boldsymbol\theta=(x,y)$ for an image-plane position,
$\boldsymbol\beta(\boldsymbol\theta)$ for the mapped ray and
$\boldsymbol\beta_s$ for the fixed source. The distinction matters when
differentiating the arrival surface.

[`Lens`](../src/main/java/lensing/physics/Lens.java) describes a singular isothermal ellipsoid (SIE)
centred at the origin with its projected major axis along $x$. The angular
scale $b$ includes the lensing distance ratio. The projected minor-to-major
axis ratio is $0.01\le q\le1$. The dimensionless external shear satisfies
$\gamma_1^2+\gamma_2^2<1$.

For $R=|\boldsymbol\theta|>0$, write $\boldsymbol n=(c,s)=(x,y)/R$,
$u=\sqrt{q^2c^2+s^2}$ and $e=\sqrt{1-q^2}$. In
[`Lens.deflect`](../src/main/java/lensing/physics/Lens.java), `r` is the dimensionless $u$. The reduced
mass deflection is

$$
\boldsymbol\alpha_m=
\frac{b\sqrt q}{e}
\begin{pmatrix}
\arctan(ec/u)\\
\operatorname{atanh}(es/u)
\end{pmatrix}.
$$

Only direction enters. As $q\to1$, both inverse functions approach their
arguments and $u\to1$. The explicit circular branch returns $b\boldsymbol n$
to avoid division by zero. With $b=0$ the mass deflection vanishes everywhere.

`Lens.map` adds the external tidal field through a linear transformation,

$$
\Gamma=\begin{pmatrix}\gamma_1&\gamma_2\\\gamma_2&-\gamma_1\end{pmatrix},
\qquad M=I-\Gamma,\qquad
\boldsymbol\beta(\boldsymbol\theta)=M\boldsymbol\theta-\boldsymbol\alpha_m.
$$

Using `Lens.deflect` alone omits external shear. Adding shear again after
`Lens.map` would count it twice.

## Why the Fermat calculation works

The [`Fermat` fields](../src/main/java/lensing/physics/Fermat.java) store angular quantities
in arcsec². [`Fermat.at`](../src/main/java/lensing/physics/Fermat.java) implements

$$
\Phi(\boldsymbol\theta;\boldsymbol\beta_s)=
\underbrace{\tfrac12|\boldsymbol\theta-\boldsymbol\beta_s|^2}_{\mathrm{geometric}}
-\underbrace{\boldsymbol\theta\cdot\boldsymbol\alpha_m}_{\mathrm{mass}}
-\underbrace{\tfrac12\boldsymbol\theta^T\Gamma\boldsymbol\theta}_{\mathrm{shear}}.
$$

Why is a dot product enough for the mass potential? Choose its value at
the centre to be zero. Integrating its gradient along a radial segment gives

$$
\psi_m(R\boldsymbol n)=\int_0^R
\boldsymbol n\cdot\boldsymbol\alpha_m(r\boldsymbol n)\,dr
=R\boldsymbol n\cdot\boldsymbol\alpha_m(\boldsymbol n).
$$

The last equality uses the radius-independent isothermal deflection.
A different mass profile would require checking this step. For $b>0$ the
deflection at the centre depends on the direction of approach, yet the
potential tends to zero there. Consequently `Fermat.at` can evaluate the
centre while `Lens.map` rejects it.

Holding the source fixed gives the two identities connecting the functions,

$$
\nabla_\theta\Phi=\boldsymbol\beta(\boldsymbol\theta)-\boldsymbol\beta_s,
\qquad
\operatorname{Hess}_{\theta}\Phi=\frac{\partial\boldsymbol\beta}{\partial\boldsymbol\theta}=A.
$$

The catalogue's
`residual_arcsec` is the norm of the first identity's right-hand side.
A saddle satisfies the lens equation just as a minimum does. Searching
only for minima would lose the inner image in the example.

### From angular potential to days

`PointSolver.ARRIVAL` sorts the discrete images by `fermat.total`. The solver
subtracts the first value from each to produce `relative_fermat`.
Only differences enter the observable delay. With angular-diameter
distances $D_l,D_s,D_{ls}$ and speed of light $c_\mathrm{light}$,

$$
D_{\Delta t}=(1+z_l)\frac{D_lD_s}{D_{ls}},\qquad
\Delta t=\frac{D_{\Delta t}}{c_\mathrm{light}}
\left(\frac{\pi}{180\times3600}\right)^2\Delta\Phi.
$$

`Fermat.delayDays` converts Mpc to metres and seconds to days. The squared
factor converts arcsec² to radians². The supplied distance already includes
the lens redshift factor. Without a distance, `Simulation.catalogue` leaves
`delay_days` empty and still reports the potential differences.

## Curvature, magnification and critical curves

For $\boldsymbol n=(\cos\varphi,\sin\varphi)$ let
$\boldsymbol t=(-\sin\varphi,\cos\varphi)$. Differentiating the deflection
gives $d\boldsymbol\alpha_m/d\varphi=(b\sqrt q/u)\boldsymbol t$.
A transverse displacement $R\,d\varphi$ changes the deflection while a
radial displacement leaves it fixed. Thus [`Lens.evaluate`](../src/main/java/lensing/physics/Lens.java)
uses a rank-one mass Hessian,

$$
K=\frac{b\sqrt q}{Ru},\qquad H=K\boldsymbol t\boldsymbol t^T,\qquad
A=M-H,\qquad \kappa=\tfrac12\operatorname{tr}H=K/2.
$$

Convergence $\kappa$ measures projected surface density in units of the
critical surface density. External shear has zero trace. The output
`shear1` and `shear2` include the mass contributions $(H_{11}-H_{22})/2$
and $H_{12}$ respectively.

A small image area maps to a source area scaled by $|\det A|$. Hence
$\mu=1/\det A$ carries both the area amplification and the parity sign.
`PointSolver.Image.type` uses negative determinant for a saddle. For positive determinant
the trace distinguishes a minimum (positive) from a maximum (negative).
At $|\det A|\le10^{-10}$ it marks the image critical and the solution
unresolved.

Expanding the determinant cancels the quadratic terms in $K$ analytically,

$$
\det A=1-\gamma_1^2-\gamma_2^2
-K[1-\gamma_1\cos(2\varphi)-\gamma_2\sin(2\varphi)].
$$

For $b>0$, `Lens.critical` solves this linear equation in $1/R$ at each
angle. Mapping the resulting critical curve gives the source-plane
**caustic**, where the point-source magnification diverges.
`Lens.pseudocaustic` instead takes $R\to0$ along each ray, leaving
$-\boldsymbol\alpha_m(\boldsymbol n)$. For the spherical example the true
caustic is at $B=0$ (an Einstein ring), while at $B=b$ the inner image
disappears into the singular centre with its magnification tending to zero.

## Two ways to use the same map

**Point source.** [`AngularSearch.angular`](../src/main/java/lensing/physics/AngularSearch.java) exploits the
direction-only deflection. Put $\boldsymbol m=M\boldsymbol n$ and
$\boldsymbol v=\boldsymbol\beta_s+\boldsymbol\alpha_m(\boldsymbol n)$.
The equation $R\boldsymbol m=\boldsymbol v$ requires parallel vectors,

$$
F(\varphi)=m_xv_y-m_yv_x=0,\qquad
R=\frac{\boldsymbol m\cdot\boldsymbol v}{\boldsymbol m\cdot\boldsymbol m}.
$$

The solver brackets roots of $F''$, then $F'$, then $F$ to separate
nearby images. It keeps positive radii away from the singularity and checks
the mapped residual. The initial mesh is finite. Refine the angular search
near caustics and check [`PointSolver.Solution.status`](../src/main/java/lensing/physics/PointSolver.java)
before interpreting image counts. `Status.EINSTEIN_RING` represents a continuum and
`Status.UNRESOLVED` cannot establish completeness.

**Extended source.** Gravitational lensing preserves surface brightness.
[`RayTracing.pixel`](../src/main/java/lensing/physics/RayTracing.java) averages the following
brightness over a regular grid of subpixel centres,

$$
I(\boldsymbol\theta)=
\exp\left[-\frac{|\boldsymbol\beta(\boldsymbol\theta)-\boldsymbol\beta_s|^2}
{2\sigma^2}\right].
$$

Magnification enters through the area occupied by the image. Multiplying
each sample by $|\mu|$ would count that effect twice.
[`Simulation.rasters`](../src/main/java/lensing/cli/Simulation.java) sums brightness times pixel area
and compares it with the unlensed flux $2\pi\sigma^2$. Check field width
for clipped arcs and sampling for thin images. A finite source can span a
caustic, so its flux ratio can differ from the point-source result.

## Applying and testing the model

In the [B1555+375 case study](B1555_DISCOVERY.md),
[`B1555Model.toLensFrame`](../src/main/java/lensing/b1555/B1555Model.java) subtracts the lens centre and
projects east/north offsets onto the major and minor axes. The position
angle is measured east of north. `B1555Model.evaluate` solves a shear-free SIE,
transforms four images back to the sky and matches them by position.
Observed labels A–D therefore need not follow arrival order. Flux ratios
use $|\mu_i/\mu_A|$, while a separate parity check retains the signs.

Run `mvn test` from the repository root to check the mathematical links.

- [`PhysicsTest.java`](../src/test/java/lensing/physics/PhysicsTest.java) differences the
  Fermat potential along both axes and compares the gradient with the
  mapped residual. It also checks the analytic double and its delay.
- [`PhysicsTest.java`](../src/test/java/lensing/physics/PhysicsTest.java) differences the ray map to check
  all four Jacobian entries and verifies that critical samples have zero
  determinant with opposite signs on either side.

For the general theory see Jo Bovy's
[The lensing and Fermat potentials](https://galaxiesbook.org/chapters/III-04.-Gravitational-Lensing_2-The-lensing-and-Fermat-potentials.html).
The [numerical methods guide](STRONG_LENS_V3.md) gives the explicit
critical radius, solver details and further reference configurations.
