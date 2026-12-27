/* Figures and measured values of docs/theory/04-wright-fisher.md. */
#include "../src/fisher.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

/* S10: eight populations from x = 0.5. */
static int trajectories(void)
{
    enum { N = 8, M = 300, COPIES = 100 };
    const char *colors[N] = {"#1f77b4", "#d62728", "#2ca02c", "#9467bd",
                             "#ff7f0e", "#17becf", "#8c564b", "#7f7f7f"};
    static double t[M + 1], x[N][M + 1];
    static char names[N][24];
    uint64_t seed = 401;
    Series s[N];
    for (int k = 0; k < N; k++) {
        int count = COPIES / 2;
        for (int j = 0; j <= M; j++) {
            t[j] = j;
            x[k][j] = (double)count / COPIES;
            count = fisher_next(&seed, COPIES, count);
        }
        snprintf(names[k], sizeof names[k], "population %d", k + 1);
        s[k] = (Series){names[k], t, x[k], M + 1, colors[k], SVG_LINE};
    }
    Chart c = {"Wright-Fisher drift, 2N = 100", "generation", "allele frequency x",
               0, 400, 0, 2, NULL, 0, 4};
    return svg_plot(fig_path("fisher-trajectories.svg"), &c, s, N);
}

/* S10 and S12: share and mean time of the fixations of one new copy against 2N. */
static int fixation(void)
{
    enum { N = 6, RUNS = 400000 };
    const int copies[N] = {10, 20, 40, 60, 80, 100};
    static double lx[N], lu[N], x[N], time[N], gx[2], gy[2], tx[51], ty[51];
    uint64_t seed = 501;
    for (int k = 0; k < N; k++) {
        long fixed = 0;
        double sum = 0;
        for (long r = 0; r < RUNS; r++) {
            long t;
            if (fisher_run(&seed, copies[k], 1, &t) == 1) {
                fixed++;
                sum += t;
            }
        }
        double u = (double)fixed / RUNS, want = fisher_fixation_probability(copies[k], 1);
        x[k] = copies[k];
        time[k] = sum / fixed;
        lx[k] = log10(copies[k]);
        lu[k] = log10(u);
        fprintf(values, "| fisher fixation | 2N = %d, %d populations | %ld fixed, share %.6f (1/2N "
                        "= %.6f, %+.2f standard errors); mean time %.2f generations (diffusion "
                        "%.2f) |\n",
                copies[k], RUNS, fixed, u, want, (u - want) / sqrt(want * (1 - want) / RUNS),
                time[k], fisher_fixation_time(copies[k], 1));
    }
    gx[0] = 0.8;
    gx[1] = 2.2;
    gy[0] = -0.8;
    gy[1] = -2.2;
    Series s[2] = {{"1 / (2N)", gx, gy, 2, "#555555", SVG_LINE},
                   {"share fixed in the simulation", lx, lu, N, "#d62728", SVG_DOTS}};
    Chart c = {"Fixation of a new neutral allele", "log10 2N", "log10 fixation probability",
               0.8, 2.2, -2.4, -0.4, NULL, 0, 4};
    for (int j = 0; j <= 50; j++) {
        tx[j] = 5 + 2 * j;
        ty[j] = fisher_fixation_time(5 + 2 * j, 1);
    }
    Series st[2] = {{"diffusion limit, about 4N", tx, ty, 51, "#555555", SVG_LINE},
                    {"mean time in the simulation", x, time, N, "#d62728", SVG_DOTS}};
    Chart ct = {"Time to fixation of a new neutral allele", "gene copies 2N", "generations",
                0, 120, 0, 300, NULL, 0, 6};
    return svg_plot(fig_path("fisher-fixation.svg"), &c, s, 2) |
           svg_plot(fig_path("fisher-fixation-time.svg"), &ct, st, 2);
}

/* S11: mean heterozygosity over 50 000 populations. */
static int heterozygosity(void)
{
    enum { N = 3, RUNS = 50000, T = 100, STEP = 10 };
    const int copies[N] = {20, 40, 100};
    const char *colors[N] = {"#d62728", "#1f77b4", "#2ca02c"};
    static double lt[T + 1], lh[N][T + 1], dt[T / STEP + 1], dh[N][T / STEP + 1];
    static char names[2 * N][32];
    uint64_t seed = 601;
    Series s[2 * N];
    for (int k = 0; k < N; k++) {
        for (int r = 0; r < RUNS; r++) {
            int count = copies[k] / 2;
            for (int t = 0; t <= T; t++) {
                double x = (double)count / copies[k];
                if (t % STEP == 0) {
                    dh[k][t / STEP] += 2 * x * (1 - x) / RUNS;
                }
                count = fisher_next(&seed, copies[k], count);
            }
        }
        for (int t = 0; t <= T; t++) {
            lt[t] = t;
            lh[k][t] = fisher_heterozygosity(0.5, copies[k], t);
        }
        for (int t = STEP; t <= T; t += STEP) {
            dt[t / STEP] = t;
            fprintf(values, "| fisher heterozygosity | 2N = %d, t = %d | %.6f (theory %.6f) |\n",
                    copies[k], t, dh[k][t / STEP], lh[k][t]);
        }
        snprintf(names[k], sizeof names[k], "theory, 2N = %d", copies[k]);
        snprintf(names[N + k], sizeof names[N + k], "simulated, 2N = %d", copies[k]);
        s[k] = (Series){names[k], lt, lh[k], T + 1, colors[k], SVG_LINE};
        s[N + k] = (Series){names[N + k], dt, dh[k], T / STEP + 1, colors[k], SVG_DOTS};
    }
    Chart c = {"Loss of heterozygosity", "generation", "mean of 2 x (1 - x)", 0, 100, 0, 0.8,
               NULL, 0, 4};
    return svg_plot(fig_path("fisher-heterozygosity.svg"), &c, s, 2 * N);
}

int figs_fisher(void)
{
    return trajectories() | fixation() | heterozygosity();
}
