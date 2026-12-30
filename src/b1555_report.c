#include "b1555.h"
#include "output.h"
#include <math.h>

static const char labels[] = "ABCD";
static void display(const char *title, Model m, Evaluation e) {
    printf("\n%s\nb=%.9f arcsec q=%.7f PA=%.6f deg sigma=%.6f km/s\n", title, m.b, m.q, m.pa,
           sigma_from_b(m.b, .5, 1.5));
    printf("Lens (E,N)=(%.7f, %.7f)  source=(%.7f, %.7f) arcsec\n", m.cx, m.cy, m.sx, m.sy);
    printf("chi2_pos=%.5f chi2_flux=%.5f chi2/dof=%.6f\n", e.chi_pos, e.chi_flux,
           (e.chi_pos + e.chi_flux) / 4);
    for (int i = 0; i < 4; i++)
        printf("%c  (% .7f, % .7f)  mu=% .5f  delay=%.5f h^-1 d  ratio=%.5f\n", labels[i],
               e.a[i].pos.x, e.a[i].pos.y, e.a[i].p.mu,
               lens_delay_days(e.a[i].p.relative_fermat, time_delay_distance(.5, 1.5)),
               fabs(e.a[i].p.mu / e.a[0].p.mu));
}

static bool catalogue(const char *prefix, Evaluation pub, Evaluation refit) {
    FILE *f = open_output(prefix, "_images.csv", "w");
    if (!f)
        return false;
    fputs("image,observed_east_arcsec,observed_north_arcsec,observed_flux_mjy,paper_east_arcsec,"
          "paper_north_arcsec,paper_mu,paper_delay_h_inv_days,table4_east_arcsec,table4_north_"
          "arcsec,table4_mu,table4_delay_h_inv_days,table4_residual_mas,refit_east_arcsec,refit_"
          "north_arcsec,refit_mu,refit_delay_h_inv_days,refit_residual_mas,observed_ratio,paper_"
          "ratio,table4_ratio,refit_ratio,table4_delay_alt_h_inv_days,refit_delay_alt_h_inv_days\n",
          f);
    for (int i = 0; i < 4; i++) {
        Image a = pub.a[i], b = refit.a[i];
        Datum d = obs[i];
        fprintf(f,
                "%c,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%."
                "12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
                labels[i], d.e, d.n, d.flux, d.pe, d.pn, d.mu, d.delay, a.pos.x, a.pos.y, a.p.mu,
                lens_delay_days(a.p.relative_fermat, time_delay_distance(.5, 1.5)),
                1000 * hypot(a.pos.x - d.pe, a.pos.y - d.pn), b.pos.x, b.pos.y, b.p.mu,
                lens_delay_days(b.p.relative_fermat, time_delay_distance(.5, 1.5)),
                1000 * hypot(b.pos.x - d.pe, b.pos.y - d.pn), d.flux / obs[0].flux,
                fabs(d.mu / obs[0].mu), fabs(a.p.mu / pub.a[0].p.mu),
                fabs(b.p.mu / refit.a[0].p.mu),
                lens_delay_days(a.p.relative_fermat, time_delay_distance(1, 3)),
                lens_delay_days(b.p.relative_fermat, time_delay_distance(1, 3)));
    }
    return close_output(f);
}
static bool parameters(const char *prefix, Model pub, Evaluation pe, Model refit, Evaluation re,
                       int iterations) {
    FILE *f = open_output(prefix, "_parameters.csv", "w");
    if (!f)
        return false;
    fputs("model,b_arcsec,axis_ratio,pa_deg,lens_east_arcsec,lens_north_arcsec,source_east_arcsec,"
          "source_north_arcsec,sigma_kms_z05_15,sigma_kms_z1_3,chi2_position,chi2_flux,chi2_dof,"
          "iterations\n",
          f);
    Model m[2] = {pub, refit};
    Evaluation e[2] = {pe, re};
    for (int i = 0; i < 2; i++)
        fprintf(f,
                "%s,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%d\n",
                i ? "refit" : "table4", m[i].b, m[i].q, m[i].pa, m[i].cx, m[i].cy, m[i].sx, m[i].sy,
                sigma_from_b(m[i].b, .5, 1.5), sigma_from_b(m[i].b, 1, 3), e[i].chi_pos,
                e[i].chi_flux, (e[i].chi_pos + e[i].chi_flux) / 4, i ? iterations : 0);
    return close_output(f);
}
/* Produce sky-coordinate critical curve, caustic and pseudo-caustic; both
 * lens and source plane use the MERLIN A reference origin. */
static bool curves(const char *prefix, const char *tag, Model m) {
    char suffix[80];
    snprintf(suffix, sizeof suffix, "_%s_curves.csv", tag);
    FILE *f = open_output(prefix, suffix, "w");
    if (!f)
        return false;
    fputs("phi_rad,critical_east_arcsec,critical_north_arcsec,caustic_east_arcsec,caustic_north_"
          "arcsec,pseudo_east_arcsec,pseudo_north_arcsec\n",
          f);
    for (int i = 0; i <= 1440; i++) {
        double phi = 2 * acos(-1.) * i / 1440;
        Vec2 a, b, c;
        if (!lens_critical(mass_model(m), phi, &a, &b) ||
            !lens_pseudocaustic(mass_model(m), phi, &c)) {
            close_output(f);
            return false;
        }
        a = to_sky_frame(m, a);
        b = to_sky_frame(m, b);
        c = to_sky_frame(m, c);
        fprintf(f, "%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g\n", phi, a.x, a.y, b.x, b.y, c.x,
                c.y);
    }
    return close_output(f);
}
static bool surface(const char *prefix, Model m) {
    FILE *f = open_output(prefix, "_refit_fermat.csv", "w");
    if (!f)
        return false;
    fputs("east_arcsec,north_arcsec,fermat_arcsec2\n", f);
    const int N = 240;
    for (int j = 0; j < N; j++)
        for (int i = 0; i < N; i++) {
            Vec2 t = {m.cx + (.5 + i - N * .5) * .9 / N, m.cy + (N * .5 - j - .5) * .9 / N};
            FermatPotential p;
            if (!lens_fermat(mass_model(m), to_lens_frame(m, t),
                             to_lens_frame(m, (Vec2){m.sx, m.sy}), &p)) {
                close_output(f);
                return false;
            }
            fprintf(f, "%.12g,%.12g,%.15g\n", t.x, t.y, p.total);
        }
    return close_output(f);
}
bool write_report(const char *prefix, Model pub, Evaluation p, Model refit, Evaluation e,
                  int iterations) {
    printf("EdS cosmology: H0=100 h, Ddt=%.8f h^-1 Mpc (z_l=.5,z_s=1.5), alternate %.8f (1,3)\n",
           time_delay_distance(.5, 1.5), time_delay_distance(1, 3));
    display("Direct forward calculation from Table 4", pub, p);
    display("Independent local image-plane fit to Table 2", refit, e);
    printf("Refit iterations: %d\n", iterations);
    if (!catalogue(prefix, p, e) || !parameters(prefix, pub, p, refit, e, iterations) ||
        !curves(prefix, "table4", pub) || !curves(prefix, "refit", refit) ||
        !surface(prefix, refit))
        return false;
    return true;
}
