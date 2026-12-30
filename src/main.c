#include "simulation.h"
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void usage(FILE *f) {
    fputs(
        "Usage: lens [source_x source_y sigma b q gamma1 gamma2 field_width]\n"
        "            [--pixels N] [--samples N] [--curve-points N]\n"
        "            [--prefix PATH] [--grid] [--point-only]\n"
        "            [--solver-steps N] [--time-delay-distance MPC] [--fermat-grid N]\n"
        "Defaults: 0.04 0.03 0.045 1 0.7 0 0 4\n"
        "          --pixels 800 --samples 2 --curve-points 1440 --prefix lens\n"
        "Angles in arcsec; sigma > 0, b >= 0, .01 <= q <= 1, |gamma| < 1.\n"
        "--samples N = N x N subpixels, --grid writes pixel-centre diagnostics CSV.\n"
        "Point-image solver defaults to 4096 angular intervals; time-delay distance is optional.\n"
        "Time-delay distance Ddt = (1+z_l) D_l D_s/D_ls in Mpc; without it, delays stay in "
        "arcsec^2.\n"
        "--fermat-grid N writes N x N arrival-time surface CSV; --point-only skips raster "
        "rendering.\n"
        "Output prefix may contain an existing directory.\n",
        f);
}

static bool real_value(const char *s, double *v) {
    char *end;
    errno = 0;
    *v = strtod(s, &end);
    return !errno && end != s && *end == '\0' && isfinite(*v);
}

static bool int_value(const char *s, int *v, int min, int max) {
    char *end;
    errno = 0;
    long n = strtol(s, &end, 10);
    if (errno || end == s || *end || n < min || n > max)
        return false;
    *v = (int)n;
    return true;
}

static bool parse(int argc, char **argv, Config *cfg) {
    double p[] = {.04, .03, .045, 1, .7, 0, 0, 4};
    *cfg = (Config){
        .pixels = 800, .samples = 2, .curve_points = 1440, .prefix = "lens", .solver_steps = 4096};
    int n = 0;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        if (strcmp(a, "--grid") == 0)
            cfg->grid = true;
        else if (strcmp(a, "--point-only") == 0)
            cfg->point_only = true;
        else if (strncmp(a, "--", 2) == 0) {
            if (i + 1 == argc)
                return false;
            const char *v = argv[++i];
            if (strcmp(a, "--pixels") == 0) {
                if (!int_value(v, &cfg->pixels, 16, 4096))
                    return false;
            } else if (strcmp(a, "--samples") == 0) {
                if (!int_value(v, &cfg->samples, 1, 16))
                    return false;
            } else if (strcmp(a, "--curve-points") == 0) {
                if (!int_value(v, &cfg->curve_points, 16, 100000))
                    return false;
            } else if (strcmp(a, "--solver-steps") == 0) {
                if (!int_value(v, &cfg->solver_steps, 64, 1000000))
                    return false;
            } else if (strcmp(a, "--fermat-grid") == 0) {
                if (!int_value(v, &cfg->fermat_grid, 16, 2048))
                    return false;
            } else if (strcmp(a, "--time-delay-distance") == 0) {
                if (!real_value(v, &cfg->Ddt) || cfg->Ddt <= 0)
                    return false;
            } else if (strcmp(a, "--prefix") == 0) {
                if (!*v || strlen(v) > 4000)
                    return false;
                cfg->prefix = v;
            } else
                return false;
        } else {
            if (n == 8 || !real_value(a, &p[n]))
                return false;
            n++;
        }
    }
    cfg->sx = p[0];
    cfg->sy = p[1];
    cfg->sigma = p[2];
    cfg->lens = (Lens){p[3], p[4], p[5], p[6]};
    cfg->width = p[7];
    return p[2] > 0 && p[7] > 0 && lens_valid(cfg->lens) && !(cfg->point_only && cfg->grid);
}

int main(int argc, char **argv) {
    Config c;
    if (argc == 2 && strcmp(argv[1], "--help") == 0) {
        usage(stdout);
        return EXIT_SUCCESS;
    }
    if (!parse(argc, argv, &c)) {
        usage(stderr);
        return EXIT_FAILURE;
    }
    ImageSolution solution;
    if (!lens_solve_images(c.lens, (Vec2){c.sx, c.sy}, c.solver_steps, &solution)) {
        fputs("Point-image solve failed.\n", stderr);
        return EXIT_FAILURE;
    }
    if (!write_catalogue(&c, &solution) || (!c.point_only && !write_rasters(&c)) ||
        !write_curves(&c) || !write_arrival_grid(&c) || !write_metadata(&c, &solution))
        return EXIT_FAILURE;
    printf("Output prefix: %s\n", c.prefix);
    return EXIT_SUCCESS;
}
