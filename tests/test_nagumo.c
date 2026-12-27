/* The FitzHugh-Nagumo system and medium against theory: docs/theory/06-fitzhugh-nagumo.md
 * (S16-S18). The rest state is computed here again with Cardano's formula and the other branches
 * from the quadratic that is left, independently of src/nagumo.c. */
#include "../src/nagumo.h"
#include "check.h"

#include <math.h>

static const FhnParams P = {0.7, 0.8, 0.08, 0};

/* The one real root of v^3 + 3 q v + 2 r = 0 with q = 1/b - 1 > 0 and 2 r = 3 (a / b - I). */
static double rest_v(const FhnParams *p)
{
    double q = 1 / p->b - 1, r = 1.5 * (p->a / p->b - p->current), s = sqrt(q * q * q + r * r);
    return cbrt(s - r) - cbrt(s + r);
}

static double middle_v(void)
{
    double v = rest_v(&P);
    return 0.5 * (-v - sqrt(12 - 3 * v * v));
}

/* S16: the nullclines cross where Cardano's formula says, and the system settles there. */
static void test_fhn_rest_is_the_nullcline_crossing(void)
{
    const double current[3] = {0, 0.2, -0.3};
    for (int k = 0; k < 3; k++) {
        FhnParams p = P;
        p.current = current[k];
        double y[2], dy[2] = {NAN, NAN}, z[2] = {0.5, 0};
        fhn_rest(&p, y);
        CHECK_REL(y[0], rest_v(&p), 1e-12);
        CHECK_REL(y[1], (rest_v(&p) + p.a) / p.b, 1e-12);
        fhn_derivative(&p, y, dy);
        CHECK(fabs(dy[0]) < 1e-13 && fabs(dy[1]) < 1e-13);
        for (int i = 0; i < 100000; i++) {
            fhn_step(&p, z, 0.01);
        }
        CHECK_REL(z[0], rest_v(&p), 1e-9);
    }
}

/* S17: at eps = 0.08, a displacement that stays below the middle branch only decays; one well
 * above it goes round the excited branch. */
static void test_fhn_is_excitable(void)
{
    double middle, upper;
    CHECK(fhn_branches(&P, &middle, &upper) == 0);
    CHECK_REL(middle, middle_v(), 1e-12);
    CHECK_REL(upper, -rest_v(&P) - middle_v(), 1e-12);
    double below = middle_v() - 0.01;
    CHECK(fhn_excursion(&P, below, 0.01, 200) == below);
    CHECK(fhn_excursion(&P, middle_v() + 0.5, 0.01, 200) > 1.5);
}

/* S17: as eps -> 0 the threshold tends to the middle branch v2, with the first-order correction
 * eps (v2 - v*) / (1 - v2^2)^2. */
static void test_fhn_threshold_tends_to_the_middle_branch(void)
{
    double v2 = middle_v(), slope = (v2 - rest_v(&P)) / pow(1 - v2 * v2, 2);
    FhnParams p = P;
    p.eps = 0.001;
    double fine = fhn_threshold(&p, 0.01, 1000);
    CHECK_REL(fine, v2, 0.01);
    CHECK_REL((fine - v2) / p.eps, slope, 0.05);
    p.eps = 0.002;
    CHECK_REL((fhn_threshold(&p, 0.01, 1000) - fine) / 0.001, slope, 0.05);
}

/* Where v falls through zero along the first row, by linear interpolation. */
static double front(const FhnMedium *m)
{
    for (int i = 0; i + 1 < m->nx; i++) {
        if (m->v[i] > 0 && m->v[i + 1] <= 0) {
            return m->h * (i + m->v[i] / (m->v[i] - m->v[i + 1]));
        }
    }
    return NAN;
}

/* S18: with w frozen, a front runs into the resting medium at sqrt(d / 6) (v1 - 2 v2 + v3). */
static void test_fhn_front_speed(void)
{
    FhnParams p = P;
    p.eps = 0;
    double v1 = rest_v(&P), v2 = middle_v(), v3 = -v1 - v2, want = sqrt(1.0 / 6) * (v1 - 2 * v2 + v3);
    CHECK_REL(fhn_front_speed(&P, 1), want, 1e-12);
    FhnMedium m;
    double speed = NAN;
    if (fhn_medium_init(&m, &p, 600, 1, 0.1) == 0) {
        for (int i = 0; i < 100; i++) {
            m.v[i] = v3;
        }
        for (int k = 0; k < 10000; k++) {
            fhn_medium_step(&m, &p, 1, 0.002);
        }
        double from = front(&m);
        for (int k = 0; k < 10000; k++) {
            fhn_medium_step(&m, &p, 1, 0.002);
        }
        speed = (front(&m) - from) / 20;
        fhn_medium_free(&m);
    }
    CHECK_REL(speed, want, 0.01);
}

/* The excited share at t = 400 after a wave was started in the first `rows` of 200 rows. */
static double excited_at_400(double b, int rows)
{
    FhnParams p = P;
    FhnMedium m;
    p.b = b;
    if (fhn_medium_init(&m, &p, 200, 200, 0.5) != 0) {
        return NAN;
    }
    fhn_medium_wave(&m, &p, rows);
    for (int i = 0; i < 8000; i++) {
        fhn_medium_step(&m, &p, 1, 0.05);
    }
    double share = fhn_medium_excited(&m);
    fhn_medium_free(&m);
    return share;
}

/* S18: a whole wave leaves the sheet at rest. A wave with a free end curls into a spiral that keeps
 * the sheet excited when b = 0.5; when b = 0.8 the free end draws back and the wave is lost. */
static void test_fhn_broken_wave_becomes_a_lasting_spiral(void)
{
    double whole = excited_at_400(0.5, 200), spiral = excited_at_400(0.5, 100);
    double lost = excited_at_400(0.8, 100);
    printf("  excited share at t = 400: whole wave %.4f, broken wave %.4f, broken wave at b = 0.8 "
           "%.4f\n",
           whole, spiral, lost);
    CHECK(whole == 0);
    CHECK(spiral > 0.05);
    CHECK(lost == 0);
}

int main(void)
{
    RUN(test_fhn_rest_is_the_nullcline_crossing);
    RUN(test_fhn_is_excitable);
    RUN(test_fhn_threshold_tends_to_the_middle_branch);
    RUN(test_fhn_front_speed);
    RUN(test_fhn_broken_wave_becomes_a_lasting_spiral);
    CHECK_DONE();
}
