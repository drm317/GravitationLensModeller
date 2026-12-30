# 13. Fermat’s principle

## Stationarity and the lens equation

For a fixed source the dimensionless angular arrival surface in radians
is proportional to travel time up to a source-dependent constant. The
code expresses the same surface in arcsec²,

$$
\Phi(\boldsymbol\theta;\boldsymbol\beta_s)
=\tfrac12|\boldsymbol\theta-\boldsymbol\beta_s|^2
-\psi_m(\boldsymbol\theta)-\psi_\mathrm{ext}(\boldsymbol\theta).
$$

The geometric term measures the extra path length in angular units.
The potential terms account for gravitational delay. Differentiating
at fixed $\boldsymbol\beta_s$ gives

$$
\nabla_\theta\Phi=\boldsymbol\theta-\boldsymbol\beta_s-\nabla_\theta\psi
=\boldsymbol\beta(\boldsymbol\theta)-\boldsymbol\beta_s,\qquad
\operatorname{Hess}_\theta\Phi=A.
$$

Thus each regular image is a stationary point. Substituting the mapped
ray for the fixed source while sampling the surface would incorrectly
change the source at every grid point.

## Classification by curvature

Near an image the leading change is
$\delta\Phi\simeq\delta\boldsymbol\theta^T A\delta\boldsymbol\theta/2$.
The symmetric Hessian has real eigenvalues. Their product and sum give
the classification used by [`PointSolver.Image.type`](../../src/main/java/lensing/physics/PointSolver.java).

| Determinant | Trace | Classification |
|---|---|---|
| Positive | Positive | Minimum |
| Negative | Any | Saddle |
| Positive | Negative | Maximum |
| Zero within tolerance | Any | Critical |

The classifier handles maxima generally. In the supported model
$\boldsymbol n^T A\boldsymbol n=\boldsymbol n^T M\boldsymbol n>0$
because the radial mass curvature vanishes. A regular maximum therefore
cannot occur under the allowed shear bound.

![Arrival surface of the spherical double](../../src/test/resources/reference/strong-lens-v3/double_arrival.png)

[`PhysicsTest.java`](../../src/test/java/lensing/physics/PhysicsTest.java) compares central
differences of [`Fermat.at`](../../src/main/java/lensing/physics/Fermat.java) with the mapped residual
in both coordinates. This tests the potential signs independently of
the image search.


---

[Previous](12-image-formation.md) · [Contents](README.md) · [References](../references/README.md) · [Next](14-time-delays.md)
