/* Logistic growth. Theory: docs/theory/03-logistic.md. */
#include "logistic.h"
#include "ode.h"

#include <math.h>

/* S08 */
double logistic_rate(const LogisticParams *p, double n)
{
    return p->r * n * (1 - n / p->k);
}

static void rhs(const void *p, const double *y, double *dy)
{
    dy[0] = logistic_rate(p, y[0]);
}

/* S08 */
double logistic_step(const LogisticParams *p, double n, double dt)
{
    ode_rk4(rhs, p, 1, &n, dt);
    return n;
}

/* S08 */
double logistic_solution(const LogisticParams *p, double n0, double t)
{
    return p->k / (1 + (p->k / n0 - 1) * exp(-p->r * t));
}

/* S09 */
double logistic_inflection_time(const LogisticParams *p, double n0)
{
    return log(p->k / n0 - 1) / p->r;
}

/* S09: the vertex of the parabola through the three samples of dN/dt around the largest one. */
int logistic_inflection(const LogisticParams *p, double n0, double dt, double tmax,
                        LogisticInflection *out)
{
    if (!p || !out || !(p->r > 0) || !(p->k > 0) || !(n0 > 0) || !(n0 < p->k / 2) || !(dt > 0)) {
        return -1;
    }
    double n[3] = {0, 0, n0}, v[3] = {0, 0, logistic_rate(p, n0)};
    for (long step = 1; step * dt <= tmax; step++) {
        n[0] = n[1];
        n[1] = n[2];
        n[2] = logistic_step(p, n[1], dt);
        v[0] = v[1];
        v[1] = v[2];
        v[2] = logistic_rate(p, n[2]);
        if (step >= 2 && v[1] >= v[0] && v[1] >= v[2]) {
            double curve = v[0] - 2 * v[1] + v[2], slope = 0.5 * (v[2] - v[0]);
            double u = curve < 0 ? -slope / curve : 0;
            out->t = (step - 1 + u) * dt;
            out->n = n[1] + 0.5 * u * (n[2] - n[0]) + 0.5 * u * u * (n[0] - 2 * n[1] + n[2]);
            out->rate = v[1] + 0.5 * slope * u;
            return 0;
        }
    }
    return -1;
}
