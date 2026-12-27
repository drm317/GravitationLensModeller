#ifndef STRONG_LENS_H
#define STRONG_LENS_H

#include <stdbool.h>

typedef struct { double x, y; } Vec2;
typedef struct { double b, q, gamma1, gamma2; } Lens;
typedef struct { double a11, a12, a21, a22; } Mat2;

typedef struct {
    Vec2 beta;
    Mat2 A;
    double det, mu, kappa, shear1, shear2;
} LensEvaluation;

/* b in arcsec, q in [0.01,1], external shear amplitude < 1.
 * The major axis of the projected mass density is the x axis. */
bool lens_valid(Lens l);

/* Reduced deflection from SIE mass only (no external shear). The singular
 * origin is undefined for b > 0; functions return false there. */
bool lens_deflect(Lens l, Vec2 theta, Vec2 *alpha);
bool lens_map(Lens l, Vec2 theta, Vec2 *beta);
bool lens_evaluate(Lens l, Vec2 theta, LensEvaluation *out);

/* Closed tangential critical curve and its mapped caustic. phi in radians.
 * These do not exist for b=0 under the supported shear condition. */
bool lens_critical(Lens l, double phi, Vec2 *theta, Vec2 *beta);

/* Source-plane limiting curve for theta -> 0 along angle phi.
 * This is NOT a true caustic (magnification need not diverge there). */
bool lens_pseudocaustic(Lens l, double phi, Vec2 *beta);
#endif
