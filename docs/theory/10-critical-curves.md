# 10. Critical curves

## The singular set of the map

Critical curves are image-plane locations where one linear dimension of
the source mapping collapses. For a regular SIE ray the condition is
$\det A=0$. Set $d=1-\gamma_1^2-\gamma_2^2$ and
$P(\varphi)=1-\gamma_1\cos2\varphi-\gamma_2\sin2\varphi$.
The Jacobian expansion gives

$$
\det A=d-\frac{b\sqrt q}{Ru}P(\varphi),\qquad
R_\mathrm{crit}(\varphi)=\frac{b\sqrt q}{u}\frac{P(\varphi)}{d}.
$$

Since $d>0$ and $P\ge1-|\boldsymbol\gamma|>0$, there is exactly one
positive critical radius per direction for $b>0$. At fixed angle the
determinant is negative inside and positive outside. For $b=0$ the
determinant is constant and positive, so the curve is absent.

## Sampling and validation

[`Lens.critical`](../../src/main/java/lensing/physics/Lens.java) evaluates this radius analytically
and returns both $R_\mathrm{crit}\boldsymbol n$ and its mapped position.
[`Simulation.curves`](../../src/main/java/lensing/cli/Simulation.java) samples the angle in radians.
The option `--curve-points` controls the polygonal representation.
The image pixel count has no role in this calculation.

With zero external shear the intercepts are
$R_\mathrm{crit}(0)=b/\sqrt q$ and
$R_\mathrm{crit}(\pi/2)=b\sqrt q$. For $b=1$, $q=0.7$ these are
1.195229 and 0.836660 arcsec. Both tend to the Einstein radius as
$q\to1$. [`PhysicsTest.java`](../../src/test/java/lensing/physics/PhysicsTest.java) checks the intercepts,
the determinant on the curve and the signs at 99% and 101% of the radius.

---

[Previous](09-magnification.md) · [Contents](README.md) · [References](../references/README.md) · [Next](11-caustics.md)
