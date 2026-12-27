#include "lens.h"
#include <math.h>

bool lens_valid(Lens l) {
    return isfinite(l.b) && l.b >= 0 && isfinite(l.q) &&
        l.q >= .01 && l.q <= 1 && isfinite(l.gamma1) &&
        isfinite(l.gamma2) && hypot(l.gamma1, l.gamma2) < 1;
}

bool lens_deflect(Lens l, Vec2 t, Vec2 *alpha) {
    if (!isfinite(t.x) || !isfinite(t.y)) return false;
    if (l.b == 0) { *alpha = (Vec2){0,0}; return true; }
    const double R = hypot(t.x,t.y);
    if (R == 0) return false;
    /* Work with unit vectors for stable, scale-independent deflection. */
    const double c = t.x/R, s = t.y/R;
    const double r = hypot(l.q*c,s);
    const double e = sqrt((1-l.q)*(1+l.q));
    if (e == 0) { *alpha = (Vec2){l.b*c,l.b*s}; return true; }
    const double k = l.b*sqrt(l.q)/e;
    *alpha = (Vec2){k*atan(e*c/r),k*atanh(e*s/r)};
    return isfinite(alpha->x) && isfinite(alpha->y);
}

bool lens_map(Lens l, Vec2 t, Vec2 *beta) {
    Vec2 a;
    if (!lens_deflect(l,t,&a)) return false;
    *beta = (Vec2){(1-l.gamma1)*t.x-l.gamma2*t.y-a.x,
                   (1+l.gamma1)*t.y-l.gamma2*t.x-a.y};
    return isfinite(beta->x) && isfinite(beta->y);
}

bool lens_evaluate(Lens l, Vec2 t, LensEvaluation *out) {
    if (!lens_map(l,t,&out->beta)) return false;
    double h11=0,h12=0,h22=0;
    if (l.b > 0) {
        const double R=hypot(t.x,t.y);
        const double c=t.x/R, s=t.y/R;
        const double K=(l.b/R)*sqrt(l.q)/hypot(l.q*c,s);
        /* Hessian of the SIE potential = K times tangential projector. */
        h11=K*s*s; h12=-K*c*s; h22=K*c*c;
    }
    out->kappa=(h11+h22)/2;
    out->shear1=l.gamma1+(h11-h22)/2;
    out->shear2=l.gamma2+h12;
    out->A=(Mat2){1-l.gamma1-h11,-l.gamma2-h12,
                  -l.gamma2-h12,1+l.gamma1-h22};
    /* Matrix-determinant lemma avoids cancellation of terms of order K^2. */
    const double Mdet=1-l.gamma1*l.gamma1-l.gamma2*l.gamma2;
    out->det=Mdet-(1+l.gamma1)*h11-(1-l.gamma1)*h22-2*l.gamma2*h12;
    out->mu=out->det == 0 ? INFINITY : 1/out->det;
    return isfinite(out->det) && isfinite(out->kappa);
}

bool lens_critical(Lens l, double phi, Vec2 *theta, Vec2 *beta) {
    if (l.b == 0 || !lens_valid(l) || !isfinite(phi)) return false;
    const double c=cos(phi),s=sin(phi);
    const double Mdet=1-l.gamma1*l.gamma1-l.gamma2*l.gamma2;
    const double R=l.b*sqrt(l.q)/hypot(l.q*c,s) *
        (1-l.gamma1*(c*c-s*s)-2*l.gamma2*c*s)/Mdet;
    *theta=(Vec2){R*c,R*s};
    return lens_map(l,*theta,beta);
}

bool lens_pseudocaustic(Lens l, double phi, Vec2 *beta) {
    if (l.b == 0 || !lens_valid(l) || !isfinite(phi)) return false;
    Vec2 a;
    if (!lens_deflect(l,(Vec2){cos(phi),sin(phi)},&a)) return false;
    *beta=(Vec2){-a.x,-a.y};
    return true;
}
