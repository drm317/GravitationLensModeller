# 07. Shear

## Trace-free distortion

Convergence describes the isotropic part of the potential curvature.
The remaining symmetric, trace-free part selects two orthogonal axes.
Use $g_1,g_2$ here for **total shear components** without division by
$1-\kappa$. The input $\gamma_1,\gamma_2$ describes the external field.

$$
\nabla\nabla\psi=\kappa I+
\begin{pmatrix}g_1&g_2\\g_2&-g_1\end{pmatrix},\qquad
g_1=\gamma_1+\tfrac12(H_{11}-H_{22}),\quad
g_2=\gamma_2+H_{12}.
$$

Here $H$ is the mass Hessian. [`Lens.Evaluation`](../../src/main/java/lensing/physics/Lens.java)
stores $g_1,g_2$ as `shear1` and `shear2`. Even an SIS with both input
components zero has nonzero local shear. Inserting its tangential Hessian
gives $(g_1,g_2)=-\kappa(\cos2\varphi,\sin2\varphi)$.

## Orientation and an independent check

For an external field of amplitude $\gamma$ with its positive eigenvector
at angle $\chi$ measured from $+x$ towards $+y$,

$$
\gamma_1=\gamma\cos(2\chi),\qquad
\gamma_2=\gamma\sin(2\chi).
$$

The double angle encodes the equivalence of axes separated by $\pi$.
The [validation routine](../../src/main/java/lensing/physics/Lens.java) requires $\gamma<1$, so
$I-\Gamma$ has positive eigenvalues $1-\gamma$ and $1+\gamma$.

For $b=0$, $\gamma_1=0.2$ and $\gamma_2=0$, a source circle of radius
$a$ maps to an image ellipse with semiaxes $a/0.8$ and $a/1.2$.
Its area increases by $1/0.96$ despite zero convergence. This checks
the signs in `Lens.map` and the distinction between local density and
area amplification.


---

[Previous](06-convergence.md) · [Contents](README.md) · [References](../references/README.md) · [Next](08-jacobian.md)
