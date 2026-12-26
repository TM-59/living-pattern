/* The Lotka-Volterra predator-prey model. Theory: docs/theory/01-lotka-volterra.md. */
#include "lotka.h"

void lotka_derivative(const LotkaParams *p, const double s[2], double ds[2])
{
    (void)p;
    (void)s;
    ds[0] = ds[1] = 1;
}

void lotka_step(const LotkaParams *p, double s[2], double dt)
{
    (void)p;
    (void)s;
    (void)dt;
}

void lotka_equilibrium(const LotkaParams *p, double s[2])
{
    (void)p;
    s[0] = s[1] = 0;
}

double lotka_invariant(const LotkaParams *p, const double s[2])
{
    (void)p;
    (void)s;
    return 0;
}

double lotka_small_period(const LotkaParams *p)
{
    (void)p;
    return 0;
}

int lotka_measure(const LotkaParams *p, const double s0[2], double dt, int periods, double tmax,
                  LotkaOrbit *out)
{
    (void)p;
    (void)s0;
    (void)dt;
    (void)periods;
    (void)tmax;
    (void)out;
    return -1;
}
