/* Logistic growth. Theory: docs/theory/03-logistic.md. */
#include "logistic.h"

#include <math.h>

/* Not implemented yet: every result is NaN, so every check against theory fails. */
double logistic_rate(const LogisticParams *p, double n)
{
    (void)p;
    return NAN * n;
}

double logistic_step(const LogisticParams *p, double n, double dt)
{
    (void)p;
    return NAN * n * dt;
}

double logistic_solution(const LogisticParams *p, double n0, double t)
{
    (void)p;
    return NAN * n0 * t;
}

double logistic_inflection_time(const LogisticParams *p, double n0)
{
    (void)p;
    return NAN * n0;
}

int logistic_inflection(const LogisticParams *p, double n0, double dt, double tmax,
                        LogisticInflection *out)
{
    (void)p;
    (void)out;
    (void)(n0 + dt + tmax);
    return -1;
}
