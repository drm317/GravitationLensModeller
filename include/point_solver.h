#ifndef POINT_SOLVER_H
#define POINT_SOLVER_H
#include "lens.h"
#include <stddef.h>

#define LENS_MAX_IMAGES 32

typedef struct {
    double geometric, mass, shear, total; /* arcsec^2 */
} FermatPotential;

typedef enum {
    IMAGE_MINIMUM, IMAGE_SADDLE, IMAGE_MAXIMUM, IMAGE_CRITICAL
} ImageType;

typedef struct {
    Vec2 theta;
    double residual;     /* norm(beta(theta)-beta_source), arcsec */
    double det, mu;      /* local signed magnification */
    ImageType type;
    FermatPotential fermat;
    double relative_fermat; /* relative to earliest discrete image, arcsec^2 */
} PointImage;

typedef enum {
    SOLVE_OK, SOLVE_RING, SOLVE_UNRESOLVED, SOLVE_ERROR
} SolveStatus;

enum {
    SOLVER_NEAR_CAUSTIC = 1u,
    SOLVER_NEAR_SINGULAR = 2u
};

typedef struct {
    PointImage images[LENS_MAX_IMAGES]; /* sorted by Fermat potential */
    size_t count;
    SolveStatus status;
    unsigned warnings;
    double ring_radius; /* only for SOLVE_RING */
} ImageSolution;

/* Potential is continuous at the singular origin (unlike the deflection). */
bool lens_fermat(Lens l, Vec2 theta, Vec2 source, FermatPotential *out);
/* Bounded angular solve: steps >= 64; increase near degenerate configurations.
 * Returns false on invalid input, capacity exhaustion or numerical failure.
 * A ring is a non-discrete solution, never represented as sampled point images.
 * Unresolved solutions must not be interpreted as a complete image catalogue. */
bool lens_solve_images(Lens l, Vec2 source, int steps, ImageSolution *out);
const char *image_type_name(ImageType type);
const char *solve_status_name(SolveStatus status);
/* Ddt is the time-delay distance (1+z_l)D_l D_s/D_ls, in Mpc.
 * It already includes the lens-redshift factor. Returns NaN for invalid input. */
double lens_delay_days(double relative_fermat_arcsec2, double Ddt_mpc);
#endif
