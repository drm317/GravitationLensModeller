#include "simulation.h"
#include "output.h"
#include "ray_tracing.h"
#include <math.h>

static int parity(double det) { return (det > 0) - (det < 0); }

bool write_rasters(const Config *c) {
    FILE *im = open_output(c->prefix, ".pgm", "wb");
    FILE *pa = open_output(c->prefix, "_parity.ppm", "wb");
    FILE *gr = c->grid ? open_output(c->prefix, "_grid.csv", "w") : NULL;
    if (!im || !pa || (c->grid && !gr)) {
        close_output(im);
        close_output(pa);
        close_output(gr);
        return false;
    }
    const int N = c->pixels;
    const GaussianSource source = {{c->sx, c->sy}, c->sigma};
    const ImageField field = {c->width, N, c->samples};
    const double step = c->width / N;
    fprintf(im, "P5\n%d %d\n65535\n", N, N);
    fprintf(pa, "P6\n%d %d\n255\n", N, N);
    if (gr)
        fputs("theta_x,theta_y,beta_x,beta_y,A11,A12,A21,A22,detA,mu_signed,kappa,shear1,shear2,"
              "parity\n",
              gr);
    double flux = 0, edge = 0;
    for (int j = 0; j < N; j++)
        for (int i = 0; i < N; i++) {
            double I = lens_gaussian_pixel(c->lens, source, field, i, j);
            flux += I;
            if ((i == 0 || i == N - 1 || j == 0 || j == N - 1) && I > edge)
                edge = I;
            int value = (int)lround(65535 * I);
            fputc(value >> 8, im);
            fputc(value & 255, im);
            Vec2 t = {(i + .5 - N * .5) * step, (N * .5 - j - .5) * step};
            LensEvaluation e;
            const bool ok = lens_evaluate(c->lens, t, &e);
            const int p = ok ? parity(e.det) : 0;
            /* Cyan positive, orange negative, dark singular/critical. */
            unsigned char rgb[3] = {35, 39, 46};
            if (p > 0) {
                rgb[0] = 54;
                rgb[1] = 155;
                rgb[2] = 197;
            } else if (p < 0) {
                rgb[0] = 230;
                rgb[1] = 129;
                rgb[2] = 60;
            }
            fwrite(rgb, 1, 3, pa);
            if (gr) {
                if (ok)
                    fprintf(gr,
                            "%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%."
                            "12g,%.12g,%d\n",
                            t.x, t.y, e.beta.x, e.beta.y, e.A.a11, e.A.a12, e.A.a21, e.A.a22, e.det,
                            e.mu, e.kappa, e.shear1, e.shear2, p);
                else
                    fprintf(gr,
                            "%.12g,%.12g,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,undefined\n",
                            t.x, t.y);
            }
        }
    bool ok = close_output(im);
    if (!close_output(pa))
        ok = false;
    if (!close_output(gr))
        ok = false;
    if (ok) {
        const double ratio = step / c->sigma;
        printf("Captured extended-source flux magnification: %.10g\n",
               flux * ratio * ratio / (2 * acos(-1.0)));
        printf("Maximum edge brightness (source peak = 1): %.6g\n", edge);
        if (edge > 1e-3)
            fputs("Warning: image may extend outside the field of view.\n", stderr);
    }
    return ok;
}

bool write_curves(const Config *c) {
    FILE *f = open_output(c->prefix, "_critical.csv", "w"),
         *p = open_output(c->prefix, "_pseudocaustic.csv", "w");
    if (!f || !p) {
        close_output(f);
        close_output(p);
        return false;
    }
    fputs("phi_rad,theta_x,theta_y,beta_x,beta_y,detA\n", f);
    fputs("phi_rad,beta_x,beta_y\n", p);
    double maxdet = 0;
    bool ok = true;
    if (c->lens.b > 0) {
        for (int i = 0; i <= c->curve_points; i++) {
            const double phi = 2 * acos(-1.0) * i / c->curve_points;
            Vec2 t, b, ps;
            LensEvaluation e;
            if (!lens_critical(c->lens, phi, &t, &b) || !lens_evaluate(c->lens, t, &e) ||
                !lens_pseudocaustic(c->lens, phi, &ps)) {
                ok = false;
                break;
            }
            maxdet = fmax(maxdet, fabs(e.det));
            fprintf(f, "%.15g,%.15g,%.15g,%.15g,%.15g,%.15g\n", phi, t.x, t.y, b.x, b.y, e.det);
            fprintf(p, "%.15g,%.15g,%.15g\n", phi, ps.x, ps.y);
        }
    }
    if (!close_output(f))
        ok = false;
    if (!close_output(p))
        ok = false;
    if (ok && c->lens.b > 0)
        printf("Critical curve: %d segments, max |det A| at samples = %.3g\n", c->curve_points,
               maxdet);
    if (ok && c->lens.b == 0)
        puts("No mass critical curve or caustic (CSV headers only).");
    return ok;
}

bool write_catalogue(const Config *c, const ImageSolution *result) {
    FILE *f = open_output(c->prefix, "_images.csv", "w");
    if (!f)
        return false;
    fputs("image,theta_x,theta_y,residual_arcsec,detA,mu_signed,mu_abs,parity,type,geometric_"
          "arcsec2,mass_potential_arcsec2,shear_potential_arcsec2,fermat_arcsec2,relative_fermat_"
          "arcsec2,delay_days,in_field\n",
          f);
    printf("Point-source solution: %s, %zu discrete image(s)\n", solve_status_name(result->status),
           result->count);
    if (result->status == SOLVE_RING)
        printf("Continuous Einstein ring: radius %.10g arcsec; no discrete image delays.\n",
               result->ring_radius);
    if (result->warnings & SOLVER_NEAR_CAUSTIC)
        fputs("Warning: near a caustic; image multiplicity/magnification may be unresolved; refine "
              "and inspect.\n",
              stderr);
    if (result->warnings & SOLVER_NEAR_SINGULAR)
        fputs("Warning: candidate at the singular centre excluded (pseudocaustic).\n", stderr);
    if (result->status == SOLVE_UNRESOLVED)
        fputs("Warning: unresolved point-image solution; not a complete discrete catalogue.\n",
              stderr);
    double total = 0;
    for (size_t i = 0; i < result->count; i++) {
        const PointImage *p = &result->images[i];
        double days = c->Ddt > 0 ? lens_delay_days(p->relative_fermat, c->Ddt) : NAN;
        int sign = p->type == IMAGE_CRITICAL ? 0 : parity(p->det);
        bool field = fabs(p->theta.x) <= c->width / 2 && fabs(p->theta.y) <= c->width / 2;
        fprintf(f, "%zu,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%d,%s,%.15g,%.15g,%.15g,%.15g,%.15g,",
                i + 1, p->theta.x, p->theta.y, p->residual, p->det, p->mu, fabs(p->mu), sign,
                image_type_name(p->type), p->fermat.geometric, p->fermat.mass, p->fermat.shear,
                p->fermat.total, p->relative_fermat);
        if (c->Ddt > 0)
            fprintf(f, "%.15g", days);
        fprintf(f, ",%d\n", field ? 1 : 0);
        printf("  %zu: (% .8f, % .8f) arcsec  mu=% .8g  %-8s  delta_phi=%.8g arcsec^2", i + 1,
               p->theta.x, p->theta.y, p->mu, image_type_name(p->type), p->relative_fermat);
        if (c->Ddt > 0)
            printf("  delay=%.8g d", days);
        if (!field)
            printf("  [outside image field]");
        putchar('\n');
        total += fabs(p->mu);
    }
    if (result->status == SOLVE_OK)
        printf("Point-source total unsigned magnification: %.10g\n", total);
    return close_output(f);
}

bool write_arrival_grid(const Config *c) {
    if (!c->fermat_grid)
        return true;
    FILE *f = open_output(c->prefix, "_fermat.csv", "w");
    if (!f)
        return false;
    fputs("theta_x,theta_y,fermat_arcsec2\n", f);
    int N = c->fermat_grid;
    for (int j = 0; j < N; j++)
        for (int i = 0; i < N; i++) {
            const Vec2 t = {(i + .5 - N * .5) * c->width / N, (N * .5 - j - .5) * c->width / N};
            FermatPotential p;
            if (!lens_fermat(c->lens, t, (Vec2){c->sx, c->sy}, &p)) {
                close_output(f);
                return false;
            }
            fprintf(f, "%.15g,%.15g,%.15g\n", t.x, t.y, p.total);
        }
    return close_output(f);
}

bool write_metadata(const Config *c, const ImageSolution *solution) {
    FILE *f = open_output(c->prefix, "_config.json", "w");
    if (!f)
        return false;
    fprintf(f,
            "{\n"
            "  \"source_x\": %.17g, \"source_y\": %.17g, \"sigma\": %.17g,\n"
            "  \"b\": %.17g, \"q\": %.17g, \"gamma1\": %.17g, \"gamma2\": %.17g,\n"
            "  \"field_width\": %.17g, \"pixels\": %d, \"samples\": %d,\n"
            "  \"curve_points\": %d, \"grid\": %s,\n"
            "  \"point_only\": %s, \"solver_steps\": %d, \"fermat_grid\": %d,\n"
            "  \"solver_status\": \"%s\", \"solver_warnings\": %u, \"point_image_count\": %zu,\n"
            "  \"ring_radius\": %.17g, \"time_delay_distance_mpc\": ",

            c->sx, c->sy, c->sigma, c->lens.b, c->lens.q, c->lens.gamma1, c->lens.gamma2, c->width,
            c->pixels, c->samples, c->curve_points, c->grid ? "true" : "false",
            c->point_only ? "true" : "false", c->solver_steps, c->fermat_grid,
            solve_status_name(solution->status), solution->warnings, solution->count,
            solution->ring_radius);
    if (c->Ddt > 0)
        fprintf(f, "%.17g", c->Ddt);
    else
        fputs("null", f);
    fputs("\n}\n", f);
    return close_output(f);
}
