# Reproducible experiments

Run the blocks in order from the project root in one POSIX shell.
The temporary directory keeps generated files separate from archived results.

```sh
mvn compile
out=$(mktemp -d)
echo "$out"
```

## 1. Delay scaling for a spherical double

Keep the angular model fixed and vary only the time-delay distance in Mpc.

```sh
for distance in 1000 2000; do
    ./lens .2 0 .05 1 1 0 0 4 --point-only \
        --time-delay-distance "$distance" --prefix "$out/double-$distance"
done
```

Both catalogues should give horizontal positions 1.2 and −0.8 arcsec,
signed magnifications +6 and −4, and a potential difference of 0.4 arcsec².
The second delay increases from 11.200201 to 22.400402 days.
See [Chapter 14](../theory/14-time-delays.md).

## 2. Crossing a cusp

For the ellipsoid with axis ratio 0.7 the first row of the critical curve
maps to a cusp at approximately (0.263372, 0) arcsec. Place the source
on the major axis to either side and repeat at twice the angular resolution.

```sh
for x in .25 .27; do
    for steps in 4096 8192; do
        ./lens "$x" 0 .05 1 .7 0 0 4 --point-only \
            --solver-steps "$steps" --prefix "$out/cusp-$x-$steps"
    done
done
head -2 "$out/cusp-.25-4096_critical.csv"
```

Expect four images at 0.25 arcsec and two at 0.27 arcsec for both meshes.
Inspect the nearby images in the catalogues. Three branches meet at the
cusp and one continues outside. See [Chapter 11](../theory/11-caustics.md).

## 3. Raster convergence

```sh
for pixels in 100 200 400; do
    ./lens --pixels "$pixels" --samples 2 --prefix "$out/quad-$pixels"
done
```

The default Gaussian gives a captured magnification of approximately
19.82848 at all three resolutions. This tests integrated flux at fixed
field width. Pixel values and apparent arc widths can still change.
Compare the [extended-source calculation](../theory/12-image-formation.md)
with the point-source total of approximately 17.81314.

## 4. Reconstruct and refit B1555+375

```sh
./b1555 "$out/b1555"
mvn test
```

The published parameter reconstruction gives a reduced chi-square near
2.62142. The local refit gives about 2.21557. Check the separate position
and flux contributions against the [archived run](../../src/test/resources/reference/b1555/run.txt).
The [case study](../B1555_DISCOVERY.md) explains the fit assumptions.
The predicted time delays are excluded from the fit objective.

[Manual](../README.md) · [Numerical methods](../numerical-methods/README.md)
