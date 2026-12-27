/* The Hodgkin-Huxley membrane. Theory: docs/theory/05-hodgkin-huxley.md. */
#include "hodgkin.h"
#include "ode.h"

#include <math.h>

enum { U, M, H, N };

static const double G_NA = 120, G_K = 36, G_L = 0.3; /* mS/cm^2 */
static const double E_NA = 115, E_K = -12, E_L = 10.613; /* mV from rest */

/* z / (exp(z) - 1), continuous through z = 0. */
static double ratio(double z)
{
    return fabs(z) < 1e-9 ? 1 - 0.5 * z : z / expm1(z);
}

/* S13 */
void hh_rates(double u, double alpha[3], double beta[3])
{
    alpha[0] = ratio((25 - u) / 10);
    beta[0] = 4 * exp(-u / 18);
    alpha[1] = 0.07 * exp(-u / 20);
    beta[1] = 1 / (exp((30 - u) / 10) + 1);
    alpha[2] = 0.1 * ratio((10 - u) / 10);
    beta[2] = 0.125 * exp(-u / 80);
}

/* S13 */
void hh_rest(double y[4])
{
    double alpha[3], beta[3];
    hh_rates(0, alpha, beta);
    y[U] = 0;
    for (int g = 0; g < 3; g++) {
        y[M + g] = alpha[g] / (alpha[g] + beta[g]);
    }
}

/* S13 */
double hh_ionic_current(const double y[4])
{
    double n2 = y[N] * y[N];
    return G_NA * y[M] * y[M] * y[M] * y[H] * (y[U] - E_NA) + G_K * n2 * n2 * (y[U] - E_K) +
           G_L * (y[U] - E_L);
}

/* S13 */
void hh_derivative(double current, const double y[4], double dy[4])
{
    double alpha[3], beta[3];
    hh_rates(y[U], alpha, beta);
    dy[U] = current - hh_ionic_current(y);
    for (int g = 0; g < 3; g++) {
        dy[M + g] = alpha[g] * (1 - y[M + g]) - beta[g] * y[M + g];
    }
}

static void rhs(const void *p, const double *y, double *dy)
{
    hh_derivative(*(const double *)p, y, dy);
}

/* S13 */
void hh_step(double current, double y[4], double dt)
{
    ode_rk4(rhs, &current, 4, y, dt);
}

/* S14 */
HhSpike hh_action_potential(double shock, double dt)
{
    HhSpike out = {-INFINITY, NAN, NAN, NAN};
    double y[4], t20 = NAN, t_peak = 0, t_zero = NAN, low = 0;
    hh_rest(y);
    y[U] += shock;
    int turned = 0; /* u has begun to rise by itself */
    for (long k = 1; k * dt <= 30; k++) {
        double before = y[U];
        hh_step(0, y, dt);
        double t = k * dt;
        turned = turned || y[U] > before;
        if (turned && y[U] > out.peak) {
            out.peak = y[U];
            t_peak = t;
        }
        if (before < 20 && y[U] >= 20 && isnan(t20)) {
            t20 = t - dt * (y[U] - 20) / (y[U] - before);
        }
        if (before > 0 && y[U] <= 0 && isnan(t_zero)) {
            t_zero = t - dt * y[U] / (y[U] - before);
        }
        low = fmin(low, y[U]);
    }
    out.undershoot = -low;
    out.rise = t_peak - t20;
    out.fall = t_zero - t_peak;
    return out;
}

/* S14 */
double hh_threshold(double lo, double hi, double dt)
{
    for (int k = 0; k < 40; k++) {
        double mid = 0.5 * (lo + hi);
        if (hh_action_potential(mid, dt).peak > 50) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/* S15 */
int hh_second_response(double first, double second, double delay, double dt, double *peak)
{
    double y[4];
    hh_rest(y);
    y[U] += first;
    for (long k = 0; k < lround(delay / dt); k++) {
        hh_step(0, y, dt);
    }
    y[U] += second;
    int rising = 0;
    for (long k = 0; k * dt <= 10; k++) {
        double before = y[U];
        hh_step(0, y, dt);
        if (y[U] > before) {
            rising = 1;
            *peak = y[U];
        } else if (rising) {
            return 1;
        }
        if (y[U] <= 0) {
            return 0;
        }
    }
    return 0;
}
