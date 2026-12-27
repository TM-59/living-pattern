/* Logistic growth against theory: docs/theory/03-logistic.md (S08, S09). The analytic solution is
 * written here in another form, N = K / 2 (1 + tanh((r t - c) / 2)) and its coth twin above K. */
#include "../src/logistic.h"
#include "check.h"

#include <math.h>

static const LogisticParams P = {0.7, 250.0};
static const double DT = 0.01;

static double solution(double n0, double t)
{
    double c = log(fabs(P.k / n0 - 1)), u = tanh(0.5 * (P.r * t - c));
    return 0.5 * P.k * (1 + (n0 < P.k ? u : 1 / u));
}

/* S08: the integrated curve follows the analytic one for 20 time units, from below and above K. */
static void test_logistic_curve_matches_the_solution(void)
{
    const double start[4] = {0.004, 0.2, 0.9, 3.0};
    for (int k = 0; k < 4; k++) {
        double n0 = start[k] * P.k, n = n0, worst = 0, formula = 0;
        for (int i = 1; i <= 2000; i++) {
            n = logistic_step(&P, n, DT);
            double want = solution(n0, i * DT);
            worst = fmax(worst, isnan(n) ? INFINITY : fabs(n - want) / want);
            double f = logistic_solution(&P, n0, i * DT);
            formula = fmax(formula, isnan(f) ? INFINITY : fabs(f - want) / want);
        }
        printf("  N0 = %.3f K\n", start[k]);
        CHECK_LE(worst, 1e-8);
        CHECK_LE(formula, 1e-12);
    }
}

/* S08: the shared Runge-Kutta step has a global error of order dt^4. */
static void test_logistic_error_falls_as_dt_to_the_fourth(void)
{
    double err[2];
    for (int k = 0; k < 2; k++) {
        double dt = k ? 0.1 : 0.2, n = 0.1 * P.k;
        int steps = k ? 50 : 25;
        for (int i = 0; i < steps; i++) {
            n = logistic_step(&P, n, dt);
        }
        err[k] = fabs(n - solution(0.1 * P.k, 5.0));
    }
    CHECK_REL(log2(err[0] / err[1]), 4.0, 0.05);
}

/* S08: 0 and K are the only equilibria; a small population leaves 0 and approaches K. */
static void test_logistic_equilibria(void)
{
    CHECK(logistic_rate(&P, 0) == 0);
    CHECK(logistic_rate(&P, P.k) == 0);
    double low = 1e-6 * P.k, high = (1 - 1e-6) * P.k;
    CHECK_REL(log(logistic_step(&P, low, DT) / low) / DT, P.r, 1e-5);
    CHECK_REL(log((P.k - logistic_step(&P, high, DT)) / (P.k - high)) / DT, -P.r, 1e-5);
}

/* S09: growth is fastest at N = K / 2, at the rate r K / 4, at t = ln(K / N0 - 1) / r. */
static void test_logistic_inflection(void)
{
    const double start[2] = {0.004, 0.2};
    for (int k = 0; k < 2; k++) {
        double n0 = start[k] * P.k, want = log(1 / start[k] - 1) / P.r;
        LogisticInflection m = {NAN, NAN, NAN};
        CHECK(logistic_inflection(&P, n0, DT, 100, &m) == 0);
        CHECK_REL(m.t, want, 1e-5);
        CHECK_REL(m.n, P.k / 2, 1e-5);
        CHECK_REL(m.rate, P.r * P.k / 4, 1e-5);
        CHECK_REL(logistic_inflection_time(&P, n0), want, 1e-14);
    }
}

int main(void)
{
    RUN(test_logistic_curve_matches_the_solution);
    RUN(test_logistic_error_falls_as_dt_to_the_fourth);
    RUN(test_logistic_equilibria);
    RUN(test_logistic_inflection);
    CHECK_DONE();
}
