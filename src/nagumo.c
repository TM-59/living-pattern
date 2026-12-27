/* The FitzHugh-Nagumo excitable system and medium. Theory: docs/theory/06-fitzhugh-nagumo.md. */
#include "nagumo.h"

#include <math.h>

/* Not implemented yet: every result is NaN or a failure, so every check against theory fails. */
void fhn_derivative(const FhnParams *p, const double y[2], double dy[2])
{
    dy[0] = dy[1] = NAN * p->a * y[0];
}

void fhn_step(const FhnParams *p, double y[2], double dt)
{
    y[0] = y[1] = NAN * p->a * dt;
}

void fhn_rest(const FhnParams *p, double y[2])
{
    y[0] = y[1] = NAN * p->a;
}

int fhn_branches(const FhnParams *p, double *middle, double *upper)
{
    *middle = *upper = NAN * p->a;
    return -1;
}

double fhn_excursion(const FhnParams *p, double v0, double dt, double tmax)
{
    return NAN * (p->a + v0 + dt + tmax);
}

double fhn_threshold(const FhnParams *p, double dt, double tmax)
{
    return NAN * (p->a + dt + tmax);
}

double fhn_front_speed(const FhnParams *p, double d)
{
    return NAN * (p->a + d);
}

int fhn_medium_init(FhnMedium *m, const FhnParams *p, int nx, int ny, double h)
{
    (void)(p->a + h);
    *m = (FhnMedium){0};
    return -1 - (nx > ny);
}

void fhn_medium_free(FhnMedium *m)
{
    *m = (FhnMedium){0};
}

void fhn_medium_wave(FhnMedium *m, const FhnParams *p, int rows)
{
    (void)(p->a + rows);
    *m = (FhnMedium){0};
}

void fhn_medium_step(FhnMedium *m, const FhnParams *p, double d, double dt)
{
    (void)(p->a + d + dt);
    *m = (FhnMedium){0};
}

double fhn_medium_excited(const FhnMedium *m)
{
    return NAN * m->nx;
}
