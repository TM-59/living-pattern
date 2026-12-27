/* The Hodgkin-Huxley membrane. Theory: docs/theory/05-hodgkin-huxley.md. */
#include "hodgkin.h"

#include <math.h>

/* Not implemented yet: every result is NaN, so every check against theory fails. */
void hh_rates(double u, double alpha[3], double beta[3])
{
    for (int g = 0; g < 3; g++) {
        alpha[g] = beta[g] = NAN * u;
    }
}

void hh_rest(double y[4])
{
    y[0] = y[1] = y[2] = y[3] = NAN;
}

double hh_ionic_current(const double y[4])
{
    return NAN * y[0];
}

void hh_derivative(double current, const double y[4], double dy[4])
{
    dy[0] = dy[1] = dy[2] = dy[3] = NAN * current * y[0];
}

void hh_step(double current, double y[4], double dt)
{
    y[0] = y[1] = y[2] = y[3] = NAN * current * dt;
}

HhSpike hh_action_potential(double shock, double dt)
{
    return (HhSpike){NAN * shock * dt, NAN, NAN, NAN};
}

double hh_threshold(double lo, double hi, double dt)
{
    return NAN * (lo + hi + dt);
}

int hh_second_response(double first, double second, double delay, double dt, double *peak)
{
    *peak = NAN * (first + second + delay + dt);
    return -1;
}
