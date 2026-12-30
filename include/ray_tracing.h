#ifndef RAY_TRACING_H
#define RAY_TRACING_H
#include "lens.h"

typedef struct {
    Vec2 centre;
    double sigma; /* arcsec */
} GaussianSource;

typedef struct {
    double width;        /* arcsec, square field centred on the lens */
    int pixels, samples; /* pixels per side, subpixels per pixel axis */
} ImageField;

/* Average surface brightness for a unit-peak source. Indices start at the
 * upper left. Singular rays contribute zero. Invalid inputs return NaN. */
double lens_gaussian_pixel(Lens lens, GaussianSource source, ImageField field, int i, int j);
#endif
