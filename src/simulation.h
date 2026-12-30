#ifndef SIMULATION_H
#define SIMULATION_H
#include "point_solver.h"

typedef struct {
    Lens lens;
    double sx, sy, sigma, width;
    int pixels, samples, curve_points, solver_steps, fermat_grid;
    double Ddt;
    bool grid, point_only;
    const char *prefix;
} Config;

bool write_rasters(const Config *c);
bool write_curves(const Config *c);
bool write_catalogue(const Config *c, const ImageSolution *result);
bool write_arrival_grid(const Config *c);
bool write_metadata(const Config *c, const ImageSolution *solution);
#endif
