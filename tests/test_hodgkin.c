/* The Hodgkin-Huxley membrane against the values printed in the 1952 paper: docs/theory/
 * 05-hodgkin-huxley.md (S13-S15). The authors integrated the equations by hand calculator. */
#include "../src/hodgkin.h"
#include "check.h"

#include <math.h>

static const double DT = 0.005;

/* S13: the gates at rest are alpha / (alpha + beta) with the rates of the paper at u = 0, and the
 * leak potential 10.613 mV leaves almost no current there. */
static void test_hh_rest(void)
{
    double y[4], am = 2.5 / (exp(2.5) - 1), ah = 0.07, an = 0.1 / (exp(1.0) - 1);
    hh_rest(y);
    CHECK(y[0] == 0);
    CHECK_REL(y[1], am / (am + 4), 1e-12);
    CHECK_REL(y[2], ah / (ah + 1 / (exp(3.0) + 1)), 1e-12);
    CHECK_REL(y[3], an / (an + 0.125), 1e-12);
    for (int k = 0; k < 40000; k++) {
        hh_step(0, y, DT);
    }
    CHECK_LE(fabs(y[0]), 0.05);
}

/* S13: the state 5 ms after a 15 mV shock converges as dt^4. */
static void test_hh_error_falls_as_dt_to_the_fourth(void)
{
    double u[3];
    const int steps[3] = {1000, 2000, 16000};
    for (int k = 0; k < 3; k++) {
        double y[4];
        hh_rest(y);
        y[0] += 15;
        for (int i = 0; i < steps[k]; i++) {
            hh_step(0, y, 5.0 / steps[k]);
        }
        u[k] = y[0];
    }
    CHECK_REL(log2(fabs(u[0] - u[2]) / fabs(u[1] - u[2])), 4.0, 0.05);
}

/* S14: 6 mV does not fire, 7 mV does (Fig. 12), so the threshold is between them. */
static void test_hh_threshold_is_between_6_and_7_mv(void)
{
    CHECK_LE(hh_action_potential(6, DT).peak, 6);
    CHECK(hh_action_potential(7, DT).peak > 90);
    double threshold = hh_threshold(5, 10, DT);
    printf("  threshold %.4f mV\n", threshold);
    CHECK(threshold > 6 && threshold < 7);
    /* All or none: just above it the spike is nearly as high as from 15 mV. */
    CHECK(hh_action_potential(threshold + 0.01, DT).peak > 0.9 * hh_action_potential(15, DT).peak);
}

/* S14: heights and durations of the calculated action potentials of Table 4 at 6.3 C. */
static void test_hh_spike_matches_table_4(void)
{
    CHECK_REL(hh_action_potential(7, DT).peak, 102.1, 0.02);
    CHECK_REL(hh_action_potential(90, DT).peak, 108.5, 0.02);
    CHECK_REL(hh_action_potential(100, DT).peak, 108.8, 0.02);
    HhSpike s = hh_action_potential(15, DT);
    CHECK_REL(s.peak, 105.4, 0.02);
    CHECK_REL(s.undershoot, 11.2, 0.05);
    CHECK_REL(s.rise, 0.59, 0.05);
    CHECK_REL(s.fall, 2.21, 0.05);
}

/* S15: after a 15 mV shock at 0 ms, a 90 mV shock at 5 ms only decays; at 6 and 8 ms it gives
 * spikes that grow but stay below the control (Fig. 20). */
static void test_hh_refractory_period(void)
{
    double none, p6 = NAN, p8 = NAN;
    CHECK(hh_second_response(15, 90, 5, DT, &none) == 0);
    CHECK(hh_second_response(15, 90, 6, DT, &p6) == 1);
    CHECK(hh_second_response(15, 90, 8, DT, &p8) == 1);
    CHECK_LE(fabs(p6 - 74), 5);
    CHECK_LE(fabs(p8 - 98), 5);
    CHECK(p6 < p8 && p8 < hh_action_potential(90, DT).peak);
}

int main(void)
{
    RUN(test_hh_rest);
    RUN(test_hh_error_falls_as_dt_to_the_fourth);
    RUN(test_hh_threshold_is_between_6_and_7_mv);
    RUN(test_hh_spike_matches_table_4);
    RUN(test_hh_refractory_period);
    CHECK_DONE();
}
