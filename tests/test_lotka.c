/* The Lotka-Volterra model against theory: docs/theory/01-lotka-volterra.md (S01-S04). The
 * equilibrium, the invariant and the period are written out here again, independently of
 * src/lotka.c, so a wrong formula there cannot pass. */
#include "../src/lotka.h"
#include "check.h"

#include <math.h>

static const LotkaParams P = {2.0 / 3.0, 4.0 / 3.0, 1.0, 1.0};
static const double DT = 0.002, XS = 1.0, YS = 0.5; /* x* = gamma / delta, y* = alpha / beta */

static double invariant(double x, double y)
{
    return P.delta * x - P.gamma * log(x) + P.beta * y - P.alpha * log(y);
}

static double t0(void)
{
    return 2 * acos(-1.0) / sqrt(P.alpha * P.gamma);
}

/* Measure an orbit of amplitude eps, starting at (x* e^eps, y*). */
static LotkaOrbit orbit(double eps, int periods)
{
    LotkaOrbit o = {NAN, NAN, NAN, INFINITY, NAN, 0};
    double s0[2] = {XS * exp(eps), YS};
    if (lotka_measure(&P, s0, DT, periods, 1e4, &o) != 0) {
        o.period = o.mean_x = o.mean_y = NAN;
        o.drift = INFINITY;
    }
    return o;
}

/* S01: the derivative vanishes at (x*, y*) and the integrator leaves it there. */
static void test_equilibrium_is_a_fixed_point(void)
{
    double s[2], ds[2] = {NAN, NAN};
    lotka_equilibrium(&P, s);
    CHECK_REL(s[0], XS, 1e-15);
    CHECK_REL(s[1], YS, 1e-15);
    lotka_derivative(&P, s, ds);
    CHECK(ds[0] == 0 && ds[1] == 0);
    double moved = 0;
    for (int i = 0; i < 10000; i++) {
        lotka_step(&P, s, 0.01);
        moved = fmax(moved, fmax(fabs(s[0] - XS) / XS, fabs(s[1] - YS) / YS));
    }
    CHECK_LE(moved, 1e-12);
}

/* Distance at t = 10 between a run with step dt and a reference run with step 0.001. */
static double error_at_10(double dt, const double ref[2])
{
    double s[2] = {2.0, 0.5};
    int n = (int)lround(10 / dt);
    for (int i = 0; i < n; i++) {
        lotka_step(&P, s, dt);
    }
    return hypot(s[0] - ref[0], s[1] - ref[1]);
}

/* S01: halving the step divides the error by 2^4. */
static void test_rk4_error_falls_as_dt_to_the_fourth(void)
{
    double ref[2] = {2.0, 0.5};
    for (int i = 0; i < 10000; i++) {
        lotka_step(&P, ref, 0.001);
    }
    double observed = log2(error_at_10(0.1, ref) / error_at_10(0.05, ref));
    CHECK_REL(observed, 4.0, 0.025);
}

/* S02: V is constant along the orbit through (2, 0.5) for 20 periods. */
static void test_invariant_is_conserved(void)
{
    LotkaOrbit o = orbit(log(2.0), 20);
    double energy = invariant(2.0, 0.5) - invariant(XS, YS);
    CHECK(o.periods == 20);
    CHECK_LE(o.drift / energy, 1e-6);
    double s[2] = {2.0, 0.5};
    CHECK_REL(lotka_invariant(&P, s), invariant(2.0, 0.5), 1e-15);
}

/* S03: small orbits have the period 2 pi / sqrt(alpha gamma). */
static void test_small_oscillation_period(void)
{
    CHECK_REL(lotka_small_period(&P), t0(), 1e-15);
    CHECK_REL(orbit(0.001, 5).period, t0(), 1e-5);
}

/* S03: T - T0 grows as the square of the amplitude, and T grows monotonically. */
static void test_period_grows_with_amplitude(void)
{
    double ratio = (orbit(0.02, 3).period - t0()) / (orbit(0.01, 3).period - t0());
    CHECK_REL(ratio, 4.0, 0.02);
    const double eps[4] = {0.25, 0.5, 1.0, 1.5};
    double last = t0();
    for (int i = 0; i < 4; i++) {
        double t = orbit(eps[i], 3).period;
        printf("  period at amplitude %.2f: %.9f\n", eps[i], t);
        CHECK(t > last);
        last = t;
    }
}

/* S04: over full periods the means are the equilibrium values. */
static void test_time_averages_equal_equilibrium(void)
{
    LotkaOrbit o = orbit(log(3.0), 3);
    CHECK_REL(o.mean_x, P.gamma / P.delta, 1e-8);
    CHECK_REL(o.mean_y, P.alpha / P.beta, 1e-8);
}

int main(void)
{
    RUN(test_equilibrium_is_a_fixed_point);
    RUN(test_rk4_error_falls_as_dt_to_the_fourth);
    RUN(test_invariant_is_conserved);
    RUN(test_small_oscillation_period);
    RUN(test_period_grows_with_amplitude);
    RUN(test_time_averages_equal_equilibrium);
    CHECK_DONE();
}
