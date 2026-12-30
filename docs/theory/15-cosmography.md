# 15. Cosmography

## Inferring a distance

A measured delay and a modelled Fermat difference for the same image
pair give $D_{\Delta t}=c\,\Delta t/\Delta\Phi$ when angles are in
radians. At fixed redshifts and dimensionless expansion history,
angular-diameter distances scale as $H_0^{-1}$. The time-delay distance
inherits that scaling. Delays can therefore constrain $H_0$ if the mass
distribution and line of sight are independently constrained.

## The discovery-model convention

[`Cosmology.chi` and `timeDelayDistance`](../../src/main/java/lensing/b1555/Cosmology.java) implement the
flat, matter-only Einstein–de Sitter geometry used for the reconstruction.
The radial comoving distance and angular-diameter distances are

$$
\chi(z)=\frac{2c}{H_0}\left(1-\frac{1}{\sqrt{1+z}}\right),\qquad
D_i=\frac{\chi_i}{1+z_i},\qquad
D_{ls}=\frac{\chi_s-\chi_l}{1+z_s}.
$$

Substitution cancels the explicit redshift factors and yields
$D_{\Delta t}=\chi_l\chi_s/(\chi_s-\chi_l)$. The model assumes
$z_l=0.5$, $z_s=1.5$ and uses $H_0=100h$ km s⁻¹ Mpc⁻¹ with $h=1$
for its numerical coefficients. A prediction of $2.73\,h^{-1}$ days
corresponds to $2.73/h$ days under this convention.

## A limitation of image constraints

For a single source redshift the mass-sheet transformation with $\lambda>0$

$$
\psi'=\lambda\psi+\tfrac12(1-\lambda)|\boldsymbol\theta|^2,\qquad
\boldsymbol\beta_s'=\lambda\boldsymbol\beta_s
$$

preserves the image positions. It gives $A'=\lambda A$, so absolute
magnifications change by $\lambda^{-2}$ while flux ratios are preserved.
Fermat differences scale by $\lambda$. Holding an observed delay fixed
therefore changes the inferred distance by $1/\lambda$.

The SIE family has no free uniform mass sheet. Restricting the model
family does not remove the physical uncertainty. The [B1555 analysis](../B1555_DISCOVERY.md)
fits positions and flux ratios and predicts delays. It provides no
independent measurement of $H_0$.

---

[Previous](14-time-delays.md) · [Contents](README.md) · [References](../references/README.md) · [Numerical methods](../numerical-methods/README.md)
