# 05. Lensing potential

## A scalar representation of the deflection

For this single plane the deflection is a gradient,
$\boldsymbol\alpha=\nabla_\theta\psi$. A constant added to $\psi$ leaves
all ray directions and relative delays unchanged. Set the mass potential
to zero at the lens centre. Along a ray of fixed unit direction
$\boldsymbol n$ the SIE deflection is independent of radius, hence

$$
\psi_m(R\boldsymbol n)=
\int_0^R\boldsymbol n\cdot\boldsymbol\alpha_m(r\boldsymbol n)\,dr
=\boldsymbol\theta\cdot\boldsymbol\alpha_m(\boldsymbol\theta).
$$

This identity depends on the isothermal radial scaling. A different
radial law generally requires a new potential implementation.

## External contribution

The symmetric tidal matrix has potential

$$
\psi_\mathrm{ext}=\tfrac12\boldsymbol\theta^T\Gamma\boldsymbol\theta
=\tfrac12\gamma_1(x^2-y^2)+\gamma_2xy.
$$

Differentiation gives $\Gamma\boldsymbol\theta$. The cross term has
coefficient $\gamma_2$ because the two off-diagonal entries contribute
equally. The total potential is $\psi=\psi_m+\psi_\mathrm{ext}$.

## Reading the stored quantities

[`Fermat.at`](../../src/main/java/lensing/physics/Fermat.java) stores these two contributions in
[`Fermat.mass` and `shear`](../../src/main/java/lensing/physics/Fermat.java) in arcsec².
Their sum is the lensing potential. The field `total` is the geometric
term **minus** this sum.

For an SIS, $\psi_m=bR$ is continuous at $R=0$ even though its gradient
has no unique direction. `Fermat.at` explicitly bypasses the deflection
call there. A finite central potential sample is therefore valid in an
arrival grid but cannot by itself identify a central image.

---

[Previous](04-mass-distributions.md) · [Contents](README.md) · [References](../references/README.md) · [Next](06-convergence.md)
