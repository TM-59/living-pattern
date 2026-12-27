/* The SIR epidemic. Theory: docs/theory/02-sir.md. */
#include "sir.h"

#include <math.h>

/* Not implemented yet: every result is NaN, so every check against theory fails. */
void sir_derivative(const SirParams *p, const double y[3], double dy[3])
{
    (void)p;
    (void)y;
    dy[0] = dy[1] = dy[2] = NAN;
}

void sir_step(const SirParams *p, double y[3], double dt)
{
    (void)p;
    (void)dt;
    y[0] = y[1] = y[2] = NAN;
}

double sir_r0(const SirParams *p)
{
    (void)p;
    return NAN;
}

double sir_invariant(const SirParams *p, const double y[3])
{
    (void)p;
    (void)y;
    return NAN;
}

double sir_peak(const SirParams *p, double s0, double i0)
{
    (void)p;
    return NAN * s0 * i0;
}

double sir_final_susceptible(const SirParams *p, double s0, double i0)
{
    (void)p;
    return NAN * s0 * i0;
}

int sir_run(const SirParams *p, double s0, double i0, double dt, double cutoff, double tmax,
            SirRun *out)
{
    (void)p;
    (void)out;
    (void)(s0 + i0 + dt + cutoff + tmax);
    return -1;
}
