# 02. Deflection angle

## Physical and reduced deflection

For a projected surface mass density $\Sigma$, superposing weak-field
deflections gives the physical bending angle

$$
\hat{\boldsymbol\alpha}(\boldsymbol\xi)=
\frac{4G}{c^2}\int d^2\xi'\,\Sigma(\boldsymbol\xi')
\frac{\boldsymbol\xi-\boldsymbol\xi'}{|\boldsymbol\xi-\boldsymbol\xi'|^2}.
$$

Here $c$ is the speed of light. With the convention that the lens
equation subtracts deflection, a positive circular mass has an outward
deflection vector. The reduced angle is
$\boldsymbol\alpha_m=(D_{ls}/D_s)\hat{\boldsymbol\alpha}$.
For a circular lens only the projected mass enclosed within impact radius
$\xi$ contributes, giving $\hat\alpha=4GM_\mathrm{2D}(<\xi)/(c^2\xi)$.

## Closed form for the ellipsoid

The implemented singular isothermal ellipsoid (SIE) admits an analytic
deflection. Write $R=|\boldsymbol\theta|$,
$\boldsymbol n=(n_x,n_y)=\boldsymbol\theta/R$,
$u=\sqrt{q^2n_x^2+n_y^2}$ and $e=\sqrt{1-q^2}$. Then

$$
\boldsymbol\alpha_m(\boldsymbol n)=
\frac{b\sqrt q}{e}
\begin{pmatrix}
\arctan(e n_x/u)\\
\operatorname{atanh}(e n_y/u)
\end{pmatrix}.
$$

In [`Lens.deflect`](../../src/main/java/lensing/physics/Lens.java), `c` and `s` are direction cosines,
`r` is $u$ and `k` is the common prefactor. Normalisation removes radial
dependence. The function returns the mass contribution alone.

## Limiting cases

As $q\to1$, $u\to1$ and the leading terms of both inverse functions
equal their arguments. The circular branch directly evaluates
$b\boldsymbol n$, avoiding a zero denominator. At positive $b$, opposite
approaches to $R=0$ yield opposite deflections. The function returns
`false` there. With $b=0$ it returns the zero vector even at the centre.


---

[Previous](01-lens-geometry.md) · [Contents](README.md) · [References](../references/README.md) · [Next](03-lens-equation.md)
