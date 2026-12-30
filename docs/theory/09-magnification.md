# 09. Magnification

## Signed area and observed flux

At a regular image, $d^2\beta=|\det A|\,d^2\theta$. Conservation of
surface brightness then gives the local signed magnification

$$
\mu=\frac{1}{\det A}
=\frac{1}{(1-\kappa)^2-g_1^2-g_2^2},
$$

where $g_1,g_2$ denote total shear. The sign describes orientation.
For a steady point source with unlensed flux $F_s$, image $i$ has
flux $F_i=|\mu_i|F_s$ in this ideal model. The unresolved total
is $F_s\sum_i|\mu_i|$. Adding signed magnifications would allow
opposite parities to cancel.

## Spherical example

An SIS without external shear has radial eigenvalue $1$ and tangential
eigenvalue $1-b/R$. For a source at $(B,0)$ with $0<B<b$, the two
image radii are $b+B$ and $b-B$. Substitution gives

$$
\mu_+=1+\frac bB,\qquad \mu_-=1-\frac bB,\qquad
|\mu_+|+|\mu_-|=\frac{2b}{B}.
$$

At $B/b=0.2$, the [reference catalogue](../../src/test/resources/reference/strong-lens-v3/double_images.csv)
gives $+6$ and $-4$. The inner image fades as $B\to b$ from below.

## Numerical interpretation

[`Lens.evaluate`](../../src/main/java/lensing/physics/Lens.java) returns infinity at an exactly zero
determinant. [`PointSolver.Image.type`](../../src/main/java/lensing/physics/PointSolver.java) treats
$|\det A|\le10^{-10}$ as critical and marks the solution unresolved.
The catalogue then uses zero for the parity flag. Infinity in this
case indicates an unresolved point-source limit. For an extended source
integrate brightness across the image as in Chapter 12.


---

[Previous](08-jacobian.md) · [Contents](README.md) · [References](../references/README.md) · [Next](10-critical-curves.md)
