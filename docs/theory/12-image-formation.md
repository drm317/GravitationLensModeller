# 12. Image formation

## Discrete images

For an SIS with no external shear and $B=|\boldsymbol\beta_s|>0$, let
$\boldsymbol n_s=\boldsymbol\beta_s/B$. The lens equation forces the
images onto the source axis,

$$
\boldsymbol\theta_+=(B+b)\boldsymbol n_s,\qquad
\boldsymbol\theta_-=(B-b)\boldsymbol n_s\quad(0<B<b).
$$

The second branch ends at the singularity. Exact alignment for $b>0$
produces a continuous ring. [`PointSolver.solve`](../../src/main/java/lensing/physics/PointSolver.java)
returns `Status.EINSTEIN_RING` with `ringRadius` and no discrete entries. General
ellipsoids require the [angular search](../numerical-methods/README.md).

## Extended emission

In geometric optics with transparent propagation, lensing preserves
surface brightness. For a circular Gaussian source of unit peak and
angular standard deviation $\sigma$, backward ray tracing gives

$$
I(\boldsymbol\theta)=
\exp\left[-\frac{|\boldsymbol\beta(\boldsymbol\theta)-\boldsymbol\beta_s|^2}
{2\sigma^2}\right].
$$

[`RayTracing.pixel`](../../src/main/java/lensing/physics/RayTracing.java) averages $S^2$ subpixel
samples. An undefined central ray contributes zero to this discrete
average. For pixel width $\Delta\theta$ the captured flux magnification is

$$
\mu_\mathrm{ext}\simeq
\frac{(\Delta\theta)^2\sum_{ij}I_{ij}}{2\pi\sigma^2}.
$$

The denominator is the integral of the unlensed Gaussian over the plane.
The numerator covers the finite field. Magnification enters through
the area subtended by the images. Multiplying brightness by $|\mu|$
again would overestimate the flux.

The [default point catalogue](../../src/test/resources/reference/strong-lens-v3/quad_images.csv)
gives total unsigned magnification 17.81314. The Gaussian of width
0.045 arcsec gives 19.82848 because it samples a range of source positions.
Check sampling and field coverage separately before interpreting this difference.


---

[Previous](11-caustics.md) · [Contents](README.md) · [References](../references/README.md) · [Next](13-fermat-principle.md)
