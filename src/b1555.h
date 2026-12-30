#ifndef B1555_H
#define B1555_H
#include "point_solver.h"

#define NIMG 4
#define NR (2 * NIMG + NIMG - 1) /* East/North positions and ratios relative to A */
typedef struct {
    double b, q, pa, cx, cy, sx, sy;
} Model;
typedef struct {
    double e, n, flux, pe, pn, mu, delay;
} Datum;
typedef struct {
    Vec2 pos;
    PointImage p;
} Image;
typedef struct {
    Image a[NIMG];
    double res[NR], chi_pos, chi_flux;
} Evaluation;

extern const Datum obs[NIMG];
Model table4_model(void);
Vec2 to_lens_frame(Model m, Vec2 sky_position);
Vec2 to_sky_frame(Model m, Vec2 local_position);
Lens mass_model(Model m);
double sigma_from_b(double b, double zl, double zs);
double time_delay_distance(double zl, double zs);
double squared_norm(const double *v, int n);
bool evaluate_model(Model m, Evaluation *out);
bool fit_model(Model seed, Model *best, Evaluation *ev, int *iterations);
bool write_report(const char *prefix, Model pub, Evaluation p, Model refit, Evaluation e,
                  int iterations);
#endif
