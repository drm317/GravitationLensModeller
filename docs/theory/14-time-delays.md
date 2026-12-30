# 14. Time delays

## Relative arrival time

For images $i$ and $j$ of one variable source define
$\Delta\Phi_{ij}=\Phi_i-\Phi_j$. A positive difference means that
image $i$ arrives later. For a single lens plane,

$$
D_{\Delta t}=(1+z_l)\frac{D_lD_s}{D_{ls}},\qquad
\Delta t_{ij}=\frac{D_{\Delta t}}{c}\Delta\Phi_{ij,\mathrm{rad}^2}.
$$

The factor $1+z_l$ accounts for time dilation at the deflector.
[`Fermat.delayDays`](../../src/main/java/lensing/physics/Fermat.java) takes the complete distance in
Mpc. For potential differences in arcsec² it evaluates the numerical
conversion

$$
\frac{\Delta t}{\mathrm{day}}=
\frac{D_{\Delta t}}{\mathrm{Mpc}}
\frac{3.0856775814913673\times10^{22}}{299792458\times86400}
\left(\frac{\pi}{648000}\right)^2
\frac{\Delta\Phi}{\mathrm{arcsec}^2}.
$$

Both angular factors require conversion. A nonpositive distance or a
nonfinite argument yields `NAN`. Without `--time-delay-distance`,
[`Simulation.catalogue`](../../src/main/java/lensing/cli/Simulation.java) leaves `delay_days` blank.

## Analytic double

For $0<B<b$ the SIS images have identical geometric terms $b^2/2$.
Their mass potentials are $b(b+B)$ and $b(b-B)$, giving

$$
\Phi_+=-\tfrac12 b^2-bB,\qquad
\Phi_-=-\tfrac12 b^2+bB,\qquad
\Phi_--\Phi_+=2bB.
$$

At $b=1$ and $B=0.2$ arcsec, the difference is 0.4 arcsec². A distance
of 1,000 Mpc yields 11.200201 days. Doubling that distance doubles the
delay while leaving the angular model fixed.

The solver sorts discrete images by increasing potential and stores
differences from the first image. For a pair of later images subtract
their reported delays. A continuous ring has no discrete reference row.


---

[Previous](13-fermat-principle.md) · [Contents](README.md) · [References](../references/README.md) · [Next](15-cosmography.md)
