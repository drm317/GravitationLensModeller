#include "fermat.h"
#include <math.h>

bool lens_fermat(Lens l, Vec2 theta, Vec2 source, FermatPotential *out) {
    if (!out || !lens_valid(l) || !isfinite(theta.x) || !isfinite(theta.y) || !isfinite(source.x) ||
        !isfinite(source.y))
        return false;
    Vec2 a = {0, 0};
    if ((theta.x != 0 || theta.y != 0) && !lens_deflect(l, theta, &a))
        return false;
    const double dx = theta.x - source.x, dy = theta.y - source.y;
    out->geometric = .5 * (dx * dx + dy * dy);
    out->mass = theta.x * a.x + theta.y * a.y;
    out->shear =
        .5 * l.gamma1 * (theta.x * theta.x - theta.y * theta.y) + l.gamma2 * theta.x * theta.y;
    out->total = out->geometric - out->mass - out->shear;
    return isfinite(out->total);
}

double lens_delay_days(double delta, double Ddt) {
    if (!isfinite(delta) || !isfinite(Ddt) || Ddt <= 0)
        return NAN;
    const double asec = acos(-1.) / (180. * 3600.);
    return delta * Ddt * (3.0856775814913673e22 / 299792458. / 86400.) * asec * asec;
}
