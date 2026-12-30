# 06. Convergence

## Surface density in lensing units

The critical surface density depends on the observer, lens and source
geometry. At angular position $\boldsymbol\theta$ in radians,

$$
\Sigma_\mathrm{crit}=\frac{c^2}{4\pi G}\frac{D_s}{D_lD_{ls}},
\qquad
\kappa(\boldsymbol\theta)=
\frac{\Sigma(D_l\boldsymbol\theta)}{\Sigma_\mathrm{crit}}.
$$

Taking the divergence of the reduced deflection integral uses
$\nabla\cdot(\boldsymbol r/|\boldsymbol r|^2)=2\pi\delta^{(2)}(\boldsymbol r)$
in two dimensions. The resulting Poisson equation relates the mass
distribution to the trace of the potential Hessian,

$$
\nabla^2\psi=2\kappa,\qquad
\kappa=\tfrac12(\psi_{,xx}+\psi_{,yy}).
$$

Here the Laplacian is a scalar. The two angular derivatives cancel the
angular units of the potential. The external shear has zero trace.

## Numerical evaluation

For $\boldsymbol n=(\cos\varphi,\sin\varphi)$, define
$\boldsymbol t=(-\sin\varphi,\cos\varphi)$ and
$u=\sqrt{q^2\cos^2\varphi+\sin^2\varphi}$. The mass Hessian is
$H=K\boldsymbol t\boldsymbol t^T$ with $K=b\sqrt q/(Ru)$.
Its trace is $K$ since $\boldsymbol t$ has unit length.
[`Lens.evaluate`](../../src/main/java/lensing/physics/Lens.java) therefore returns

$$
\text{kappa}=\frac{K}{2}=\frac{b\sqrt q}{2\sqrt{q^2x^2+y^2}}.
$$

For a spherical lens the local value at $R=b$ is $1/2$. The mean inside
that radius is $2b^{-2}\int_0^b [b/(2R)]R\,dR=1$. Confusing these
two densities would place the Einstein ring at the wrong radius.


---

[Previous](05-lensing-potential.md) · [Contents](README.md) · [References](../references/README.md) · [Next](07-shear.md)
