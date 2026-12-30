/* Reproduction of Marlow et al. 1999, AJ 118, 654-658, Tables 2,4,5.
 * DOI 10.1086/300987. Independent C17 calculation using Strong Lens v3. */
#include "b1555.h"
#include <math.h>
#include <string.h>

#define C_KMS 299792.458
#define H0 100.0 /* h=1; time delays reported in h^-1 days */

/* East/North offsets in arcsec; MERLIN 5 GHz observed fluxes in mJy;
 * comparison predictions transcribed as numerical facts from Tables 2 and 5. */
const Datum obs[NIMG] = {{0, 0, 17.0, .0039, .0056, 8.20, .48},
                         {-.0726, .0480, 9.7, -.0753, .0436, -7.64, .49},
                         {-.4117, -.0280, 8.3, -.4127, -.0322, 2.78, 0},
                         {-.1619, -.3680, 1.3, -.1604, -.3664, -.50, 2.73}};
static double rad(void) { return acos(-1.) / 180.; }
static double chi(double z) { return 2 * C_KMS / H0 * (1 - 1 / sqrt(1 + z)); }
double time_delay_distance(double zl, double zs) { return chi(zl) * chi(zs) / (chi(zs) - chi(zl)); }
static double angular_b(double sigma, double zl, double zs) {
    return 4 * acos(-1.) * pow(sigma / C_KMS, 2) * (1 - chi(zl) / chi(zs)) * 3600 / rad();
}
double sigma_from_b(double b, double zl, double zs) {
    return C_KMS * sqrt(b * rad() / 3600 / (4 * acos(-1.) * (1 - chi(zl) / chi(zs))));
}
/* PA is measured East of North. Major axis is x in the local C frame.
 * Orthonormal major (sin PA,cos PA) and minor (-cos PA,sin PA) directions. */
Vec2 to_lens_frame(Model m, Vec2 p) {
    double s = sin(m.pa * rad()), c = cos(m.pa * rad());
    double x = p.x - m.cx, y = p.y - m.cy;
    return (Vec2){s * x + c * y, -c * x + s * y};
}
Vec2 to_sky_frame(Model m, Vec2 p) {
    double s = sin(m.pa * rad()), c = cos(m.pa * rad());
    return (Vec2){m.cx + s * p.x - c * p.y, m.cy + c * p.x + s * p.y};
}
Lens mass_model(Model m) { return (Lens){m.b, m.q, 0, 0}; }
double squared_norm(const double *v, int n) {
    double s = 0;
    for (int i = 0; i < n; i++)
        s += v[i] * v[i];
    return s;
}

/* Minimise the total squared sky separation over all 24 assignments.
 * Each level assigns one observation to an unused model image. */
static void match_images(const Vec2 pos[NIMG], int row, int assignment[NIMG],
                         double cost, int best[NIMG], double *minimum) {
    if (row == NIMG) {
        if (cost < *minimum) {
            *minimum = cost;
            memcpy(best, assignment, NIMG * sizeof *best);
        }
        return;
    }
    for (int i = 0; i < NIMG; ++i) {
        bool used = false;
        for (int j = 0; j < row; ++j)
            if (assignment[j] == i)
                used = true;
        if (used)
            continue;
        assignment[row] = i;
        double separation2 = pow(pos[i].x - obs[row].e, 2) + pow(pos[i].y - obs[row].n, 2);
        match_images(pos, row + 1, assignment, cost + separation2, best, minimum);
    }
}

bool evaluate_model(Model m, Evaluation *out) {
    Lens l = mass_model(m);
    ImageSolution s;
    if (!lens_valid(l) || m.b < .05 || m.b > 1 || !isfinite(m.pa) ||
        !lens_solve_images(l, to_lens_frame(m, (Vec2){m.sx, m.sy}), 1024, &s) || s.count != NIMG ||
        s.status != SOLVE_OK)
        return false;
    Vec2 pos[NIMG];
    for (int i = 0; i < NIMG; i++)
        pos[i] = to_sky_frame(m, s.images[i].theta);
    int best[NIMG], assignment[NIMG];
    double minimum = INFINITY;
    match_images(pos, 0, assignment, 0, best, &minimum);
    if (!isfinite(minimum))
        return false;
    memset(out, 0, sizeof *out);
    for (int i = 0; i < NIMG; i++) {
        out->a[i] = (Image){pos[best[i]], s.images[best[i]]};
        out->res[2 * i] = (pos[best[i]].x - obs[i].e) / .005;
        out->res[2 * i + 1] = (pos[best[i]].y - obs[i].n) / .005;
    }
    if (out->a[0].p.mu <= 0 || out->a[1].p.mu >= 0 || out->a[2].p.mu <= 0 || out->a[3].p.mu >= 0)
        return false;
    for (int i = 1; i < NIMG; i++) {
        double r = obs[i].flux / obs[0].flux;
        double rmodel = fabs(out->a[i].p.mu / out->a[0].p.mu);
        /* Eq. 1 is diagonal in ratios. Propagate independent 20% errors on
         * both flux densities; ignore covariance from common denominator.
         * This interpretation reproduces the paper's rounded chi^2/dof. */
        out->res[2 * NIMG + i - 1] = (rmodel - r) / (sqrt(2.) * .2 * r);
    }
    out->chi_pos = squared_norm(out->res, 2 * NIMG);
    out->chi_flux = squared_norm(out->res + 2 * NIMG, NIMG - 1);
    return true;
}

Model table4_model(void) {
    return (Model){angular_b(133.394, .5, 1.5), .4543, 1.9689, -.1651, -.2403, -.1801, -.1532};
}
