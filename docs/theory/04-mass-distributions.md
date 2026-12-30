# 04. Mass distributions

## From a spatial density to an Einstein radius

For a singular isothermal sphere (SIS) with one-dimensional velocity
dispersion $\sigma_v$, integrate the three-dimensional density along the
line of sight $z$ at physical projected radius $\xi$,

$$
\rho(r)=\frac{\sigma_v^2}{2\pi G r^2},\qquad
\Sigma(\xi)=\int_{-\infty}^{\infty}\rho(\sqrt{\xi^2+z^2})\,dz
=\frac{\sigma_v^2}{2G\xi}.
$$

Integrating over a disc gives $M_\mathrm{2D}(<\xi)=\pi\sigma_v^2\xi/G$.
The linear dependence cancels the impact radius in the bending angle,
so the reduced deflection has constant magnitude

$$
b_\mathrm{rad}=4\pi\left(\frac{\sigma_v}{c}\right)^2\frac{D_{ls}}{D_s}.
$$

An aligned source therefore produces a ring of angular radius $b$.
The ideal profile diverges at the centre and its total mass grows without
bound. Use it as a model over the image region.

## Elliptical extension

For the SIE, define an area-preserving elliptical radius
$m=\sqrt{q x^2+y^2/q}$. The projected density in critical-density
units is $\kappa=b/(2m)$. A contour $m=m_0$ has semiaxes
$m_0/\sqrt q$ and $m_0\sqrt q$, area $\pi m_0^2$ and axis ratio $q$.
Thus $b$ sets a mass scale even when the critical radius varies with angle.

[`Lens`](../../src/main/java/lensing/physics/Lens.java) accepts finite $b\ge0$ and
$0.01\le q\le1$. [`Cosmology.angularB`](../../src/main/java/lensing/b1555/Cosmology.java) converts the
dispersion normalisation to arcseconds for the discovery model. Its
inverse `Cosmology.dispersion` uses the same convention. The CLI parameter
`sigma` in `lens` is instead the angular width of the source.


---

[Previous](03-lens-equation.md) · [Contents](README.md) · [References](../references/README.md) · [Next](05-lensing-potential.md)
