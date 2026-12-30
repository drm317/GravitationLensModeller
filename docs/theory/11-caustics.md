# 11. Caustics

## Mapping the critical curve

A caustic lies in the source plane. Its parametrisation follows by
substituting the critical radius into the lens equation,

$$
\boldsymbol\beta_c(\varphi)=
R_\mathrm{crit}(\varphi)M\boldsymbol n-\boldsymbol\alpha_m(\boldsymbol n).
$$

Each row of [`quad_critical.csv`](../../src/test/resources/reference/strong-lens-v3/quad_critical.csv)
pairs a critical point (`theta_x`, `theta_y`) with its caustic point
(`beta_x`, `beta_y`). For an SIS without shear the whole circle maps to
the source origin. Ellipticity can unfold this point into a curve with
folds and cusps.

Near a generic fold, a local choice of coordinates gives the leading
transverse relation $\delta\beta_\perp\propto(\delta\theta_\perp)^2$.
On one side two nearby roots have opposite parity. At the fold they
merge and on the other side they disappear. At a cusp three nearby
images can merge. The [cusp experiment](../experiments/README.md)
samples the two sides of the positive horizontal cusp.

![Four-image model with image-plane critical curve and mapped source-plane caustic](../../src/test/resources/reference/strong-lens-v3/quad_analysis.png)

## The singular boundary

For $b>0$, taking $R\to0^+$ instead gives

$$
\boldsymbol\beta_\mathrm{pseudo}(\varphi)=-\boldsymbol\alpha_m(\boldsymbol n).
$$

The shear term vanishes in this limit. [`Lens.pseudocaustic`](../../src/main/java/lensing/physics/Lens.java)
evaluates the deflection on a unit circle and negates it. Crossing this
boundary can remove one image at the singularity without a divergent
magnification. The SIS example has a pseudocaustic of radius $b$.

The relative positions of the two curves depend on ellipticity and shear.
Inspect both curves and solver warnings before generalising the image
counts of a particular configuration.


---

[Previous](10-critical-curves.md) · [Contents](README.md) · [References](../references/README.md) · [Next](12-image-formation.md)
