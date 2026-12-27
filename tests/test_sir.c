/* The SIR epidemic against theory: docs/theory/02-sir.md (S05-S07). The first integral, the peak
 * and the final-size equation are written out here again, independently of src/sir.c. */
#include "../src/sir.h"
#include "check.h"

#include <math.h>

static const double DT = 0.002, I0 = 1e-6; /* time in units of the infectious period */

/* Follow an epidemic with gamma = 1 from s0 = 1 - I0 until i < 1e-14. */
static SirRun epidemic(double r0)
{
    SirParams p = {r0, 1.0};
    SirRun run;
    if (sir_run(&p, 1 - I0, I0, DT, 1e-14, 5000, &run) != 0) {
        run = (SirRun){NAN, NAN, NAN, INFINITY, INFINITY, NAN};
    }
    return run;
}

/* The root of s = s0 exp(-r0 (s0 + i0 - s)) by fixed-point iteration from 0, which rises to the
 * smallest root. */
static double final_susceptible(double r0, double s0, double i0)
{
    double s = 0;
    for (int k = 0; k < 20000; k++) {
        s = s0 * exp(-r0 * (s0 + i0 - s));
    }
    return s;
}

/* S05: s + i + r and C = s + i - ln(s) / R0 stay constant. */
static void test_sir_first_integral_is_constant(void)
{
    SirRun run = epidemic(3.0);
    CHECK_LE(run.leak, 1e-12);
    CHECK_LE(run.drift, 1e-9);
    SirParams p = {6.0, 2.0};
    double y[3] = {0.6, 0.3, 0.1};
    CHECK_REL(sir_invariant(&p, y), 0.9 - log(0.6) / 3.0, 1e-14);
}

/* S06: whether i grows changes at R0 s0 = 1; bisect the simulated growth over one infectious
 * period for the R0 at which it changes. */
static void test_sir_threshold_is_at_r0_one(void)
{
    double s0[2] = {1 - I0, 0.4};
    for (int k = 0; k < 2; k++) {
        double lo = 0.1, hi = 10;
        for (int it = 0; it < 50; it++) {
            SirParams p = {0.5 * (lo + hi), 1.0};
            double y[3] = {s0[k], I0, 1 - s0[k] - I0};
            for (int n = 0; n < 500; n++) {
                sir_step(&p, y, DT);
            }
            if (y[1] > I0) {
                hi = p.beta;
            } else {
                lo = p.beta;
            }
        }
        double measured = 0.5 * (lo + hi);
        CHECK_REL(measured * s0[k], 1.0, 1e-5);
    }
}

/* S06: below the threshold i only falls; above it the peak is s0 + i0 - (1 + ln(R0 s0)) / R0. */
static void test_sir_peak(void)
{
    CHECK(epidemic(0.9).peak == I0);
    const double r0[3] = {1.5, 3.0, 8.0};
    for (int k = 0; k < 3; k++) {
        SirParams p = {r0[k], 1.0};
        double want = 1 - (1 + log(r0[k] * (1 - I0))) / r0[k];
        CHECK_REL(epidemic(r0[k]).peak, want, 1e-5);
        CHECK_REL(sir_peak(&p, 1 - I0, I0), want, 1e-14);
    }
}

/* S07: what is left at the end solves the final-size equation, on both sides of the threshold. */
static void test_sir_final_size(void)
{
    const double r0[7] = {0.8, 0.95, 1.05, 1.5, 2.0, 3.0, 5.0};
    for (int k = 0; k < 7; k++) {
        SirParams p = {r0[k], 1.0};
        double want = final_susceptible(r0[k], 1 - I0, I0);
        CHECK_REL(epidemic(r0[k]).s_end, want, 1e-8);
        CHECK_REL(sir_final_susceptible(&p, 1 - I0, I0), want, 1e-12);
    }
}

int main(void)
{
    RUN(test_sir_first_integral_is_constant);
    RUN(test_sir_threshold_is_at_r0_one);
    RUN(test_sir_peak);
    RUN(test_sir_final_size);
    CHECK_DONE();
}
