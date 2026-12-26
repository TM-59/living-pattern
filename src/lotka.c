/* The Lotka-Volterra predator-prey model. Theory: docs/theory/01-lotka-volterra.md. */
#include "lotka.h"

#include <math.h>

/* S01 */
void lotka_derivative(const LotkaParams *p, const double s[2], double ds[2])
{
    ds[0] = p->alpha * s[0] - p->beta * s[0] * s[1];
    ds[1] = p->delta * s[0] * s[1] - p->gamma * s[1];
}

/* The populations and their running integrals z = (x, y, int x dt, int y dt), so that the time
 * averages of S04 are integrated to the same order as the orbit. */
static void augmented(const LotkaParams *p, const double z[4], double dz[4])
{
    lotka_derivative(p, z, dz);
    dz[2] = z[0];
    dz[3] = z[1];
}

static void rk4(const LotkaParams *p, double z[4], double dt)
{
    double k1[4], k2[4], k3[4], k4[4], w[4];
    augmented(p, z, k1);
    for (int i = 0; i < 4; i++) {
        w[i] = z[i] + 0.5 * dt * k1[i];
    }
    augmented(p, w, k2);
    for (int i = 0; i < 4; i++) {
        w[i] = z[i] + 0.5 * dt * k2[i];
    }
    augmented(p, w, k3);
    for (int i = 0; i < 4; i++) {
        w[i] = z[i] + dt * k3[i];
    }
    augmented(p, w, k4);
    for (int i = 0; i < 4; i++) {
        z[i] += dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    }
}

/* S01: one classical Runge-Kutta step. */
void lotka_step(const LotkaParams *p, double s[2], double dt)
{
    double z[4] = {s[0], s[1], 0, 0};
    rk4(p, z, dt);
    s[0] = z[0];
    s[1] = z[1];
}

/* S01 */
void lotka_equilibrium(const LotkaParams *p, double s[2])
{
    s[0] = p->gamma / p->delta;
    s[1] = p->alpha / p->beta;
}

/* S02 */
double lotka_invariant(const LotkaParams *p, const double s[2])
{
    return p->delta * s[0] - p->gamma * log(s[0]) + p->beta * s[1] - p->alpha * log(s[1]);
}

/* S03 */
double lotka_small_period(const LotkaParams *p)
{
    return 2 * acos(-1.0) / sqrt(p->alpha * p->gamma);
}

/* The cubic Hermite interpolant on one step at fraction u in [0, 1], from the values v0, v1 and the
 * derivatives d0, d1 at both ends of a step of length h. */
static double hermite(double v0, double v1, double d0, double d1, double h, double u)
{
    double u2 = u * u, u3 = u2 * u;
    return (2 * u3 - 3 * u2 + 1) * v0 + (u3 - 2 * u2 + u) * h * d0 + (-2 * u3 + 3 * u2) * v1 +
           (u3 - u2) * h * d1;
}

/* S02, S03 and S04: integrate an orbit, track V and read the period and the time averages off the
 * upward crossings of x = x*. */
int lotka_measure(const LotkaParams *p, const double s0[2], double dt, int periods, double tmax,
                  LotkaOrbit *out)
{
    if (!p || !out || !(p->alpha > 0) || !(p->beta > 0) || !(p->gamma > 0) || !(p->delta > 0) ||
        !(s0[0] > 0) || !(s0[1] > 0) || !(dt > 0) || periods < 1) {
        return -1;
    }
    double xs = p->gamma / p->delta, v0 = lotka_invariant(p, s0);
    double z[4] = {s0[0], s0[1], 0, 0};
    double t_first = 0, ix_first = 0, iy_first = 0;
    int crossings = 0;
    out->drift = 0;
    for (long n = 0; n * dt < tmax; n++) {
        double next[4] = {z[0], z[1], z[2], z[3]}, d0[4], d1[4];
        rk4(p, next, dt);
        out->drift = fmax(out->drift, fabs(lotka_invariant(p, next) - v0));
        if (z[0] < xs && next[0] >= xs) {
            augmented(p, z, d0);
            augmented(p, next, d1);
            double lo = 0, hi = 1;
            for (int it = 0; it < 60; it++) {
                double mid = 0.5 * (lo + hi);
                if (hermite(z[0], next[0], d0[0], d1[0], dt, mid) < xs) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            double u = 0.5 * (lo + hi), t = (n + u) * dt;
            double ix = hermite(z[2], next[2], d0[2], d1[2], dt, u);
            double iy = hermite(z[3], next[3], d0[3], d1[3], dt, u);
            if (crossings == 0) {
                t_first = t;
                ix_first = ix;
                iy_first = iy;
            } else if (crossings == periods) {
                out->first = t_first;
                out->periods = periods;
                out->period = (t - t_first) / periods;
                out->mean_x = (ix - ix_first) / (t - t_first);
                out->mean_y = (iy - iy_first) / (t - t_first);
                return 0;
            }
            crossings++;
        }
        for (int i = 0; i < 4; i++) {
            z[i] = next[i];
        }
    }
    return -1;
}
