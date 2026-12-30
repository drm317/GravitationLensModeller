# 08. Jacobian

## Differential of the ray map

For a small displacement, $\delta\boldsymbol\beta\simeq A\delta\boldsymbol\theta$.
The matrix $A$ differentiates source coordinates with respect to image
coordinates. Write $M=I-\Gamma$. Because the SIE deflection depends only
on direction, its radial derivative vanishes. Its angular derivative is

$$
\frac{d\boldsymbol\alpha_m}{d\varphi}
=\frac{b\sqrt q}{u}\boldsymbol t,\qquad
\nabla_\theta\varphi=\frac{\boldsymbol t}{R}.
$$

Applying the chain rule gives
$H=K\boldsymbol t\boldsymbol t^T$ and $A=M-H$.
[`Lens.evaluate`](../../src/main/java/lensing/physics/Lens.java) constructs the entries of
[`Lens.Evaluation`](../../src/main/java/lensing/physics/Lens.java) with the following signs,

$$
A=\begin{pmatrix}
1-\gamma_1-K\sin^2\varphi & -\gamma_2+K\sin\varphi\cos\varphi\\
-\gamma_2+K\sin\varphi\cos\varphi & 1+\gamma_1-K\cos^2\varphi
\end{pmatrix}.
$$

## Stable determinant

Since $H$ has rank one for $b>0$, its determinant vanishes. Expanding
$\det(M-H)$ then gives

$$
\det A=\det M-(1+\gamma_1)H_{11}-(1-\gamma_1)H_{22}-2\gamma_2H_{12}.
$$

This is the expression stored in `Lens.Evaluation.det()`. Near the centre $K$ grows
as $1/R$. Computing two products of order $K^2$ and subtracting them
can lose precision. The expanded expression cancels those terms before
floating-point evaluation.

[`PhysicsTest.java`](../../src/test/java/lensing/physics/PhysicsTest.java) perturbs each coordinate in both
directions. Each difference quotient estimates one column of $A$.
The suite also checks symmetry and agreement with the independent
convergence and shear formula for the determinant.


---

[Previous](07-shear.md) · [Contents](README.md) · [References](../references/README.md) · [Next](09-magnification.md)
