/* Figures and measured values of docs/theory/02-sir.md. */
#include "../src/sir.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const double DT = 0.002, I0 = 1e-6;

/* S05: s, i and r against time for R0 = 3. */
static int timeseries(void)
{
    enum { M = 600 };
    static double t[M + 1], s[M + 1], i[M + 1], r[M + 1];
    SirParams p = {3.0, 1.0};
    double y[3] = {1 - I0, I0, 0};
    for (int j = 0; j <= M; j++) {
        t[j] = 0.05 * j;
        s[j] = y[0];
        i[j] = y[1];
        r[j] = y[2];
        for (int n = 0; n < 25 && j < M; n++) {
            sir_step(&p, y, DT);
        }
    }
    Series series[3] = {{"susceptible s", t, s, M + 1, "#1f77b4", SVG_LINE},
                        {"infectious i", t, i, M + 1, "#d62728", SVG_LINE},
                        {"removed r", t, r, M + 1, "#2ca02c", SVG_LINE}};
    Chart c = {"SIR epidemic, R0 = 3, i0 = 1e-6", "time (mean infectious periods)", "fraction",
               0, 30, 0, 1.5, NULL, 0, 6};
    return svg_plot(fig_path("sir-timeseries.svg"), &c, series, 3);
}

/* S06: orbits in the (s, i) plane with the predicted peaks. */
static int phase(void)
{
    enum { N = 4, M = 4000 };
    const double r0[N] = {0.8, 1.5, 3.0, 5.0};
    const char *colors[N] = {"#7f7f7f", "#2ca02c", "#1f77b4", "#d62728"};
    static double s[N][M + 1], i[N][M + 1], px[N], py[N];
    static char names[N][32];
    Series series[N + 1];
    int peaks = 0;
    for (int k = 0; k < N; k++) {
        /* A larger start than in the tests, so that the subcritical orbit is visible. */
        SirParams p = {r0[k], 1.0};
        double y[3] = {0.95, 0.05, 0};
        for (int j = 0; j <= M; j++) {
            s[k][j] = y[0];
            i[k][j] = y[1];
            for (int n = 0; n < 5 && j < M; n++) {
                sir_step(&p, y, DT);
            }
        }
        if (r0[k] * 0.95 > 1) {
            px[peaks] = 1 / r0[k];
            py[peaks++] = sir_peak(&p, 0.95, 0.05);
        }
        snprintf(names[k], sizeof names[k], "R0 = %.1f", r0[k]);
        series[k] = (Series){names[k], s[k], i[k], M + 1, colors[k], SVG_LINE};
    }
    series[N] = (Series){"predicted peak at s = 1 / R0", px, py, peaks, "#222222", SVG_DOTS};
    Chart c = {"SIR orbits from s = 0.95, i = 0.05", "susceptible s", "infectious i",
               0, 1, 0, 1, NULL, 0, 5};
    return svg_plot(fig_path("sir-phase.svg"), &c, series, N + 1);
}

/* S07: the fraction ever infected against R0, and the peak values of S06. */
static int final_size(void)
{
    enum { N = 18, M = 250 };
    static double mx[N], mz[N], lx[M + 1], lz[M + 1];
    for (int j = 0; j <= M; j++) {
        lx[j] = 0.02 * j;
        SirParams p = {lx[j] > 0 ? lx[j] : 1e-9, 1.0};
        lz[j] = 1 - sir_final_susceptible(&p, 1 - I0, I0);
    }
    for (int k = 0; k < N; k++) {
        mx[k] = 0.5 + 0.25 * k;
        SirParams p = {mx[k], 1.0};
        SirRun run;
        /* At R0 = 1 the epidemic decays only as a power of time; stop it at a larger i. */
        if (sir_run(&p, 1 - I0, I0, DT, 1e-12, 50000, &run) != 0) {
            return -1;
        }
        mz[k] = 1 - run.s_end;
        fprintf(values, "| sir | R0 = %.2f | infected %.9f, final-size equation %.9f; peak i %.9f, "
                        "theory %.9f |\n",
                mx[k], mz[k], 1 - sir_final_susceptible(&p, 1 - I0, I0), run.peak,
                sir_peak(&p, 1 - I0, I0));
    }
    Series series[2] = {{"final-size equation", lx, lz, M + 1, "#555555", SVG_LINE},
                        {"simulated epidemic", mx, mz, N, "#d62728", SVG_DOTS}};
    Chart c = {"Final size of the epidemic", "R0 = beta / gamma", "fraction ever infected",
               0, 5, 0, 1.25, NULL, 0, 5};
    return svg_plot(fig_path("sir-final-size.svg"), &c, series, 2);
}

int figs_sir(void)
{
    return timeseries() | phase() | final_size();
}
