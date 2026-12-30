#include "ray_tracing.h"
#include <math.h>

double lens_gaussian_pixel(Lens lens, GaussianSource source, ImageField field, int i, int j) {
    const int N = field.pixels, S = field.samples;
    if (!lens_valid(lens) || !isfinite(source.centre.x) || !isfinite(source.centre.y) ||
        !isfinite(source.sigma) || source.sigma <= 0 || !isfinite(field.width) ||
        field.width <= 0 || S <= 0 || i < 0 || i >= N || j < 0 || j >= N)
        return NAN;
    const double step = field.width / N;
    double I = 0;
    for (int a = 0; a < S; a++)
        for (int b = 0; b < S; b++) {
            Vec2 t = {(i + (a + .5) / S - N * .5) * step, (N * .5 - j - (b + .5) / S) * step};
            Vec2 beta;
            if (!lens_map(lens, t, &beta))
                continue;
            const double u = (beta.x - source.centre.x) / source.sigma;
            const double v = (beta.y - source.centre.y) / source.sigma;
            I += exp(-.5 * (u * u + v * v));
        }
    return I / ((double)S * S);
}
