#ifndef FERMAT_H
#define FERMAT_H
#include "lens.h"

typedef struct {
    double geometric, mass, shear, total; /* arcsec^2 */
} FermatPotential;

/* Potential is continuous at the singular origin (unlike the deflection). */
bool lens_fermat(Lens l, Vec2 theta, Vec2 source, FermatPotential *out);
/* Ddt is the time-delay distance (1+z_l)D_l D_s/D_ls, in Mpc.
 * It already includes the lens-redshift factor. Returns NaN for invalid input. */
double lens_delay_days(double relative_fermat_arcsec2, double Ddt_mpc);
#endif
