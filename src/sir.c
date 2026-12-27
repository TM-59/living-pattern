/* The SIR epidemic. Theory: docs/theory/02-sir.md. */
#include "sir.h"
#include "ode.h"

#include <math.h>

/* S05 */
void sir_derivative(const SirParams *p, const double y[3], double dy[3])
{
    double infections = p->beta * y[0] * y[1], removals = p->gamma * y[1];
    dy[0] = -infections;
    dy[1] = infections - removals;
    dy[2] = removals;
}

static void rhs(const void *p, const double *y, double *dy)
{
    sir_derivative(p, y, dy);
}

/* S05 */
void sir_step(const SirParams *p, double y[3], double dt)
{
    ode_rk4(rhs, p, 3, y, dt);
}

/* S06 */
double sir_r0(const SirParams *p)
{
    return p->beta / p->gamma;
}

/* S05 */
double sir_invariant(const SirParams *p, const double y[3])
{
    return y[0] + y[1] - log(y[0]) / sir_r0(p);
}

/* S06: i is largest where s = 1 / R0, or at the start when s0 is already below it. */
double sir_peak(const SirParams *p, double s0, double i0)
{
    double r0 = sir_r0(p);
    return r0 * s0 <= 1 ? i0 : s0 + i0 - (1 + log(r0 * s0)) / r0;
}

/* S07: the root below min(s0, 1 / R0), by bisection; the left side minus the right side falls from
 * +infinity at s = 0 to a value that is not positive there. */
double sir_final_susceptible(const SirParams *p, double s0, double i0)
{
    double r0 = sir_r0(p), lo = 0, hi = fmin(s0, 1 / r0);
    for (int k = 0; k < 200; k++) {
        double mid = 0.5 * (lo + hi);
        if (log(s0 / mid) > r0 * (s0 + i0 - mid)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/* S05, S06 and S07: follow one epidemic to its end. */
int sir_run(const SirParams *p, double s0, double i0, double dt, double cutoff, double tmax,
            SirRun *out)
{
    if (!p || !out || !(p->beta > 0) || !(p->gamma > 0) || !(s0 > 0) || !(i0 > 0) || !(dt > 0) ||
        !(cutoff > 0)) {
        return -1;
    }
    double y[3] = {s0, i0, 0}, c0 = sir_invariant(p, y);
    *out = (SirRun){.peak = i0};
    for (long n = 1; n * dt <= tmax; n++) {
        double before = y[1], d0[3], d1[3];
        sir_derivative(p, y, d0);
        sir_step(p, y, dt);
        sir_derivative(p, y, d1);
        if (d0[1] > 0 && d1[1] <= 0) {
            /* The peak is inside this step: di/dt is close to linear in time across it. */
            double u = dt * d0[1] / (d0[1] - d1[1]);
            out->peak = before + 0.5 * d0[1] * u;
            out->t_peak = (n - 1) * dt + u;
        }
        out->drift = fmax(out->drift, fabs(sir_invariant(p, y) - c0));
        out->leak = fmax(out->leak, fabs(y[0] + y[1] + y[2] - s0 - i0));
        if (y[1] < cutoff && y[1] < before) {
            out->s_end = y[0];
            out->duration = n * dt;
            return 0;
        }
    }
    return -1;
}
