# 03. Lens equation

## Mapping rays and finding images

Divide the transverse geometry equation by $D_s$ and add a uniform external
tidal field $\Gamma$. The result is a map from an observed direction to
a source direction,

$$
\boldsymbol\beta(\boldsymbol\theta)
=(I-\Gamma)\boldsymbol\theta-\boldsymbol\alpha_m(\boldsymbol\theta),
\qquad
\Gamma=\begin{pmatrix}\gamma_1&\gamma_2\\\gamma_2&-\gamma_1\end{pmatrix}.
$$

All angular terms may use arcseconds consistently. The general simulator
takes $b$ as an angular input. Applying $D_{ls}/D_s$ again would rescale
the lens incorrectly.

[`Lens.map`](../../src/main/java/lensing/physics/Lens.java) computes the components directly,

$$
\begin{aligned}
\beta_x&=(1-\gamma_1)x-\gamma_2y-\alpha_{m,x},\\
\beta_y&=(1+\gamma_1)y-\gamma_2x-\alpha_{m,y}.
\end{aligned}
$$

Each regular ray has one mapped position. Many rays may map to the same
source. [`PointSolver.solve`](../../src/main/java/lensing/physics/PointSolver.java) searches for all
roots of $\boldsymbol\beta(\boldsymbol\theta)-\boldsymbol\beta_s=0$.
The catalogue records the Euclidean norm of this difference in
`residual_arcsec`. A small residual verifies an individual root. It
cannot establish that the search found every root.

## An exact control

Set $b=0$. With $d=1-\gamma_1^2-\gamma_2^2>0$, the unique image is

$$
\boldsymbol\theta=\frac1d
\begin{pmatrix}1+\gamma_1&\gamma_2\\\gamma_2&1-\gamma_1\end{pmatrix}
\boldsymbol\beta_s.
$$

The solver evaluates this inverse directly. Setting both shear components
to zero recovers the unlensed source position. This control isolates
the signs of the external terms from the mass deflection.


---

[Previous](02-deflection-angle.md) · [Contents](README.md) · [References](../references/README.md) · [Next](04-mass-distributions.md)
