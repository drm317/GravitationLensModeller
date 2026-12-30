#include "b1555.h"
#include <math.h>
#include <string.h>

#define NP 7
/* Scaled parameter coordinates make LM finite differences well conditioned:
 * b, centre and source in units of .1 arcsec, angle in 10 degree units. */
static void pack(Model m, double x[NP]) {
    x[0] = m.b / .1;
    x[1] = m.q;
    x[2] = m.pa / 10;
    x[3] = m.cx / .1;
    x[4] = m.cy / .1;
    x[5] = m.sx / .1;
    x[6] = m.sy / .1;
}
static Model unpack(const double x[NP]) {
    return (Model){.1 * x[0], x[1], 10 * x[2], .1 * x[3], .1 * x[4], .1 * x[5], .1 * x[6]};
}
static bool solve_linear(double a[NP][NP + 1], double x[NP]) {
    for (int i = 0; i < NP; i++) {
        int p = i;
        for (int j = i + 1; j < NP; j++)
            if (fabs(a[j][i]) > fabs(a[p][i]))
                p = j;
        if (fabs(a[p][i]) < 1e-20)
            return false;
        for (int k = i; k <= NP; k++) {
            double t = a[i][k];
            a[i][k] = a[p][k];
            a[p][k] = t;
        }
        double pivot = a[i][i];
        for (int k = i; k <= NP; k++)
            a[i][k] /= pivot;
        for (int j = 0; j < NP; j++)
            if (j != i) {
                double v = a[j][i];
                for (int k = i; k <= NP; k++)
                    a[j][k] -= v * a[i][k];
            }
    }
    for (int i = 0; i < NP; i++)
        x[i] = a[i][NP];
    return true;
}
/* Local Levenberg-Marquardt image-plane least squares from Table 4.
 * This deliberately does not use Table 5 as a fitting target. */
bool fit_model(Model seed, Model *best, Evaluation *ev, int *iterations) {
    double x[NP];
    pack(seed, x);
    if (!evaluate_model(seed, ev))
        return false;
    double cost = squared_norm(ev->res, NR), lambda = 1e-3;
    int i;
    for (i = 0; i < 150; i++) {
        double J[NR][NP];
        for (int j = 0; j < NP; j++) {
            double v = x[j], h = 1e-5 * fmax(1., fabs(v));
            x[j] = v + h;
            Evaluation ep, em;
            bool p = evaluate_model(unpack(x), &ep);
            x[j] = v - h;
            bool m = evaluate_model(unpack(x), &em);
            x[j] = v;
            if (!p || !m)
                return false;
            for (int k = 0; k < NR; k++)
                J[k][j] = (ep.res[k] - em.res[k]) / (2 * h);
        }
        double a[NP][NP + 1] = {{0}}, dx[NP], trial[NP];
        for (int j = 0; j < NP; j++)
            for (int k = 0; k < NR; k++) {
                a[j][NP] -= J[k][j] * ev->res[k];
                for (int l = 0; l < NP; l++)
                    a[j][l] += J[k][j] * J[k][l];
            }
        double gradient_squared = 0;
        for (int j = 0; j < NP; j++)
            gradient_squared += a[j][NP] * a[j][NP];
        if (gradient_squared < 1e-12)
            break;
        for (int j = 0; j < NP; j++)
            a[j][j] += lambda * fmax(a[j][j], 1.);
        if (!solve_linear(a, dx))
            return false;
        for (int j = 0; j < NP; j++)
            trial[j] = x[j] + dx[j];
        Evaluation next;
        if (evaluate_model(unpack(trial), &next) && squared_norm(next.res, NR) < cost) {
            double change = cost - squared_norm(next.res, NR);
            memcpy(x, trial, sizeof x);
            *ev = next;
            cost = squared_norm(ev->res, NR);
            lambda = fmax(1e-10, lambda * .25);
            if (change < 1e-12 * (1 + cost))
                break;
        } else {
            lambda *= 10;
            if (lambda > 1e13)
                return false;
        }
    }
    *best = unpack(x);
    *iterations = i + 1;
    return i < 150;
}
