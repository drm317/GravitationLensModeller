# Numerical methods

## Angular reduction of the point-image problem

The [lens equation](../theory/03-lens-equation.md) is a two-dimensional
root problem. The isothermal deflection is constant on a ray, so write
$\boldsymbol m=M\boldsymbol n$ and
$\boldsymbol v=\boldsymbol\beta_s+\boldsymbol\alpha_m(\boldsymbol n)$.
An image requires $R\boldsymbol m=\boldsymbol v$. Taking the planar
cross product eliminates $R$ and the dot product recovers it,

$$
F(\varphi)=m_xv_y-m_yv_x=0,\qquad
R=\frac{\boldsymbol m\cdot\boldsymbol v}{\boldsymbol m\cdot\boldsymbol m}.
$$

The denominator is positive under the shear bound. A negative radius
fails the direction condition. The singular centre is excluded for $b>0$.

[`AngularSearch.angular`](../../src/main/java/lensing/physics/AngularSearch.java) uses
$\boldsymbol m'=M\boldsymbol t$ and
$\boldsymbol v'=k\boldsymbol t$ with $k=b\sqrt q/u$. Thus

$$
F'=(M\boldsymbol t)\times\boldsymbol v+
k\boldsymbol m\times\boldsymbol t.
$$

Two close roots can fall into one mesh interval with identical endpoint
signs. `AngularSearch.roots` brackets sign changes of $F''$ on a regular angular
mesh. `crossings` uses those boundaries to locate the extrema of $F$
and then the roots of $F$. Bisection takes at most 70 iterations.
The periodic endpoints represent the same ray. The mass-free and
unsheared spherical branches use exact solutions.

## Error controls and interpretation

For scale $L=\max(b,|\boldsymbol\beta_s|)$, using 1 when both vanish,
the angular function tolerance is $64\epsilon_\mathrm{double}L$.

| Condition | Consequence in the point solver |
|---|---|
| Residual exceeds $2\times10^{-10}L$ | Reject candidate and mark unresolved |
| Absolute determinant below $10^{-4}$ | Warn about proximity to a caustic |
| Absolute determinant at most $10^{-10}$ | Mark image critical and catalogue unresolved |
| Radius within the singular tolerance for positive mass | Exclude the central candidate and warn |
| Capacity of 32 images exceeded | Report failure |

The solver also estimates source distance to a polygonal caustic.
A warning can occur even when every returned determinant is well resolved.
Inspect [`PointSolver.Solution`](../../src/main/java/lensing/physics/PointSolver.java) for status and warnings. Finite sampling can miss structure in $F''$.
Repeat with doubled `--solver-steps` and compare image positions, parity,
magnifications and delays. A low residual alone cannot certify completeness.

## Independent grids

| Control | Quantity refined |
|---|---|
| `--pixels N` | Image grid with pixel width $W/N$ |
| `--samples S` | Midpoint quadrature on $S\times S$ subpixels per pixel |
| `--curve-points N` | Angular sampling of the analytic critical curve |
| `--fermat-grid N` | Samples of the fixed-source arrival surface |

[`Simulation.rasters`](../../src/main/java/lensing/cli/Simulation.java) evaluates parity at the pixel
centre and brightness over subpixels. Near a critical curve the parity
can change within one pixel. Increase field width at fixed pixel scale
to test lost flux separately from discretisation.

## B1555+375 parameter estimation

[`B1555Model.evaluate`](../../src/main/java/lensing/b1555/B1555Model.java) matches four images to the
observations by minimising squared position differences over all 24
assignments. It enforces the observed parity pattern. The residual vector
contains eight coordinate offsets divided by 0.005 arcsec and three flux
ratio errors divided by $\sqrt2(0.2)r_i$ for observed ratios $r_i=F_i/F_A$.
This diagonal approximation ignores covariance from the common denominator.

[`B1555Fit.fit`](../../src/main/java/lensing/b1555/B1555Fit.java) uses central differences in seven
scaled parameters and a damped least-squares step,

$$
(J^TJ+\lambda D)\delta=-J^T\boldsymbol r,\qquad
D_{jj}=\max((J^TJ)_{jj},1).
$$

Here $J$ differentiates the fit residuals with respect to parameters.
A successful decrease reduces damping by a factor of four. A rejected
step increases it tenfold. The solution is local to the Table 4 seed.
The nominal degrees of freedom are $11-7=4$.

[Manual](../README.md) · [Experiments](../experiments/README.md)
