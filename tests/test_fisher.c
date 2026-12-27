/* Wright-Fisher genetic drift against theory: docs/theory/04-wright-fisher.md (S10-S12). The
 * sampled quantities must lie within four standard errors of theory; the seeds are fixed, so a run
 * always gives the same numbers. */
#include "../src/fisher.h"
#include "check.h"

#include <math.h>

/* The share of `runs` populations in which an allele starting from count copies is fixed, and the
 * mean time those fixations took. */
static double fixed_share(uint64_t seed, int copies, int count, long runs, double *mean_time)
{
    long fixed = 0;
    double time = 0;
    for (long k = 0; k < runs; k++) {
        long t = 0;
        int end = fisher_run(&seed, copies, count, &t);
        if (end < 0) {
            return NAN;
        }
        if (end == 1) {
            fixed++;
            time += t;
        }
    }
    *mean_time = time / fixed;
    return (double)fixed / runs;
}

/* S10: a new neutral mutation (one copy) is fixed with probability 1 / (2N). */
static void test_fisher_new_allele_fixes_with_probability_1_over_2n(void)
{
    const int copies[3] = {20, 50, 100};
    const long runs = 400000;
    for (int k = 0; k < 3; k++) {
        double want = 1.0 / copies[k], sigma = sqrt(want * (1 - want) / runs), t = NAN;
        double got = fixed_share(101 + (uint64_t)k, copies[k], 1, runs, &t);
        printf("  2N = %d: %.6f, theory %.6f, %+.2f standard errors\n", copies[k], got, want,
               (got - want) / sigma);
        CHECK_LE(fabs(got - want) / sigma, 4.0);
        CHECK_REL(fisher_fixation_probability(copies[k], 1), want, 1e-15);
    }
}

/* S10: from frequency x the probability is x. */
static void test_fisher_fixation_probability_is_the_frequency(void)
{
    const int count[3] = {6, 15, 24};
    const long runs = 20000;
    for (int k = 0; k < 3; k++) {
        double want = count[k] / 30.0, sigma = sqrt(want * (1 - want) / runs), t = NAN;
        double got = fixed_share(201 + (uint64_t)k, 30, count[k], runs, &t);
        CHECK_LE(fabs(got - want) / sigma, 4.0);
    }
}

/* S10 without random numbers: applying the transition matrix of 2N = 10 again and again to "is
 * fixed" gives the fixation probability i / 2N. */
static void test_fisher_transition_matrix_gives_the_same(void)
{
    enum { C = 10 };
    double u[C + 1] = {0}, worst = 0, rows = 0;
    u[C] = 1;
    for (int t = 0; t < 500; t++) {
        double next[C + 1];
        for (int i = 0; i <= C; i++) {
            double sum = 0, mass = 0;
            for (int j = 0; j <= C; j++) {
                sum += fisher_transition(C, i, j) * u[j];
                mass += fisher_transition(C, i, j);
            }
            next[i] = sum;
            rows = fmax(rows, isnan(mass) ? INFINITY : fabs(mass - 1));
        }
        for (int i = 0; i <= C; i++) {
            u[i] = next[i];
        }
    }
    for (int i = 0; i <= C; i++) {
        worst = fmax(worst, isnan(u[i]) ? INFINITY : fabs(u[i] - (double)i / C));
    }
    CHECK_LE(rows, 1e-12);
    CHECK_LE(worst, 1e-10);
}

/* S11: the mean of 2 x (1 - x) decays by the factor 1 - 1 / (2N) per generation. */
static void test_fisher_heterozygosity_decays(void)
{
    enum { COPIES = 40, RUNS = 50000, T = 80 };
    static double sum[T + 1], sum2[T + 1];
    uint64_t seed = 301;
    for (int k = 0; k < RUNS; k++) {
        int count = COPIES / 2;
        for (int t = 0; t <= T; t++) {
            double x = (double)count / COPIES, h = 2 * x * (1 - x);
            sum[t] += h;
            sum2[t] += h * h;
            count = fisher_next(&seed, COPIES, count);
        }
    }
    for (int t = 10; t <= T; t *= 2) {
        double mean = sum[t] / RUNS, sem = sqrt((sum2[t] / RUNS - mean * mean) / RUNS);
        double want = 0.5 * pow(39.0 / 40.0, t);
        printf("  t = %d: %.6f, theory %.6f, %+.2f standard errors\n", t, mean, want,
               (mean - want) / sem);
        CHECK_LE(fabs(mean - want) / sem, 4.0);
        CHECK_REL(fisher_heterozygosity(0.5, COPIES, t), want, 1e-12);
    }
}

/* S12: the fixations of a new allele take 4N generations on average. */
static void test_fisher_fixation_takes_4n_generations(void)
{
    double got = NAN, want = -200 * 0.99 * log(0.99) / 0.01;
    double share = fixed_share(103, 100, 1, 400000, &got);
    CHECK(share > 0);
    CHECK_REL(got, want, 0.05);
    CHECK_REL(fisher_fixation_time(100, 1), want, 1e-12);
}

int main(void)
{
    RUN(test_fisher_new_allele_fixes_with_probability_1_over_2n);
    RUN(test_fisher_fixation_probability_is_the_frequency);
    RUN(test_fisher_transition_matrix_gives_the_same);
    RUN(test_fisher_heterozygosity_decays);
    RUN(test_fisher_fixation_takes_4n_generations);
    CHECK_DONE();
}
