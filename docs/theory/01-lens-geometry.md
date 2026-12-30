# 01. Lens geometry

## The single-plane approximation

Consider an observer, a foreground deflector at redshift $z_l$ and a source at
$z_s>z_l$. In geometric optics a ray follows a path determined by the
gravitational field. The thin-lens approximation concentrates the bending
in one plane. Between planes the background cosmology determines the
angular-diameter distances.

| Symbol | Meaning | Units |
|---|---|---|
| $D_l,D_s,D_{ls}$ | Observer–lens, observer–source and lens–source distances | Mpc |
| $\boldsymbol\theta$ | Observed direction relative to the lens centre | arcsec in C |
| $\boldsymbol\beta_s$ | Unlensed source direction relative to the same centre | arcsec in C |
| $\boldsymbol\xi,\boldsymbol\eta$ | Transverse positions in lens and source planes | Length |

For small angles **in radians**, the transverse positions obey

$$
\boldsymbol\xi=D_l\boldsymbol\theta,\qquad
\boldsymbol\eta=D_s\boldsymbol\beta_s
=D_s\boldsymbol\theta-D_{ls}\hat{\boldsymbol\alpha}(\boldsymbol\xi).
$$

The final term is the offset accumulated after bending. In a cosmological
geometry $D_{ls}$ generally differs from $D_s-D_l$. Dividing by $D_s$
isolates the distance ratio absorbed into the reduced deflection.

## Coordinate systems in C

[`Vec2`](../../include/lens.h) stores both angles as doubles. The simulator
places the lens at the origin with the major axis along $x$. The top raster
row has positive $y$. For field width $W$ and $N$ pixels per side, pixel
$(i,j)$ has centre $((i+1/2-N/2),(N/2-j-1/2))W/N$.

The [B1555 model](../../src/b1555_model.c) starts with sky offsets east and
north. After subtracting the lens centre, `to_lens_frame` projects onto
$(\sin p,\cos p)$ and $(-\cos p,\sin p)$ for position angle $p$ east of
north. At $p=0$ the local major axis points north and the minor axis west.
`to_sky_frame` reverses the rotation and restores the centre.


---

[Contents](README.md) · [References](../references/README.md) · [Next](02-deflection-angle.md)
