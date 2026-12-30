# Theory of strong gravitational lensing

Chapters 01–05 define the forward model. Chapters 06–11 derive its local
distortions and singular curves. Chapters 12–15 connect the image
distribution to fluxes, delays and cosmological distances.

| Chapter | Topic |
|---|---|
| 01 | [Lens geometry](01-lens-geometry.md) |
| 02 | [Deflection angle](02-deflection-angle.md) |
| 03 | [Lens equation](03-lens-equation.md) |
| 04 | [Mass distributions](04-mass-distributions.md) |
| 05 | [Lensing potential](05-lensing-potential.md) |
| 06 | [Convergence](06-convergence.md) |
| 07 | [Shear](07-shear.md) |
| 08 | [Jacobian](08-jacobian.md) |
| 09 | [Magnification](09-magnification.md) |
| 10 | [Critical curves](10-critical-curves.md) |
| 11 | [Caustics](11-caustics.md) |
| 12 | [Image formation](12-image-formation.md) |
| 13 | [Fermat’s principle](13-fermat-principle.md) |
| 14 | [Time delays](14-time-delays.md) |
| 15 | [Cosmography](15-cosmography.md) |

## Conventions

- $\boldsymbol\theta=(x,y)$ is an observed direction relative to the lens.
  $\boldsymbol\beta(\boldsymbol\theta)$ is a mapped ray and
  $\boldsymbol\beta_s$ is a prescribed source position.
- Angular coordinates and the mass scale $b$ use arcseconds in Java. Physical
  distance formulae use angles in radians. The polar angle $\varphi$ is
  in radians and runs counterclockwise from the major axis.
- $R=|\boldsymbol\theta|$, $\boldsymbol n=(\cos\varphi,\sin\varphi)$,
  $\boldsymbol t=(-\sin\varphi,\cos\varphi)$ and
  $u=\sqrt{q^2\cos^2\varphi+\sin^2\varphi}$. The mass curvature is
  $K=b\sqrt q/(Ru)$ away from the singularity.
- $\Gamma$ denotes external shear, $M=I-\Gamma$, $H$ the mass potential
  Hessian and $A=M-H$ the ray-map Jacobian. The symbols $g_1,g_2$
  denote total shear components here. Some literature uses $g$ for reduced shear.
- $\psi$ denotes lensing potential and $\Phi$ Fermat potential.
  Both use arcsec² in the simulation.

[Manual](../README.md) · [Numerical methods](../numerical-methods/README.md) · [Scientific references](../references/README.md)
