/* Figures and measured values of docs/theory/05-hodgkin-huxley.md. */
#include "../src/hodgkin.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const double DT = 0.005;

/* S13: steady gate values against the depolarisation. */
static int gates(void)
{
    enum { M = 160 };
    static double u[M + 1], x[3][M + 1];
    for (int j = 0; j <= M; j++) {
        double alpha[3], beta[3];
        u[j] = -40 + j;
        hh_rates(u[j], alpha, beta);
        for (int g = 0; g < 3; g++) {
            x[g][j] = alpha[g] / (alpha[g] + beta[g]);
        }
    }
    double y[4];
    hh_rest(y);
    fprintf(values, "| hh rest | u = 0 | m %.6f, h %.6f, n %.6f; residual current %.6f uA/cm^2 |\n",
            y[1], y[2], y[3], hh_ionic_current(y));
    for (int i = 0; i < 40000; i++) {
        hh_step(0, y, DT);
    }
    fprintf(values, "| hh rest | after 200 ms | u = %.6f mV |\n", y[0]);
    Series s[3] = {{"m (sodium, opens)", u, x[0], M + 1, "#d62728", SVG_LINE},
                   {"h (sodium, closes)", u, x[1], M + 1, "#ff7f0e", SVG_LINE},
                   {"n (potassium, opens)", u, x[2], M + 1, "#1f77b4", SVG_LINE}};
    Chart c = {"Steady gate values", "depolarisation u (mV)", "alpha / (alpha + beta)",
               -40, 120, 0, 1.4, "rest", 0, 4};
    return svg_plot(fig_path("hh-gates.svg"), &c, s, 3);
}

/* S14: responses to 6, 7, 15 and 90 mV. */
static int threshold(void)
{
    enum { N = 4, M = 500 };
    const double shock[N] = {6, 7, 15, 90};
    const char *colors[N] = {"#7f7f7f", "#2ca02c", "#1f77b4", "#d62728"};
    static double t[M + 1], u[N][M + 1];
    static char names[N][24];
    Series s[N];
    for (int k = 0; k < N; k++) {
        double y[4];
        hh_rest(y);
        y[0] += shock[k];
        for (int j = 0; j <= M; j++) {
            t[j] = 0.02 * j;
            u[k][j] = y[0];
            for (int i = 0; i < 4 && j < M; i++) {
                hh_step(0, y, DT);
            }
        }
        HhSpike r = hh_action_potential(shock[k], DT);
        fprintf(values, "| hh response | %.0f mV | peak %.2f mV, undershoot %.2f mV, ", shock[k],
                r.peak, r.undershoot);
        if (!isnan(r.rise)) {
            fprintf(values, "20 mV to peak %.3f ms, ", r.rise);
        }
        fprintf(values, "peak to rest %.3f ms |\n", r.fall);
        snprintf(names[k], sizeof names[k], "%.0f mV", shock[k]);
        s[k] = (Series){names[k], t, u[k], M + 1, colors[k], SVG_LINE};
    }
    Chart c = {"Response to an initial depolarisation, 6.3 C", "time (ms)", "u (mV)",
               0, 10, -20, 130, NULL, 0, 5};
    return svg_plot(fig_path("hh-threshold.svg"), &c, s, N);
}

/* S14: peak of the response against the size of the shock. */
static int all_or_none(void)
{
    enum { N = 61 };
    static double x[N], y[N];
    for (int k = 0; k < N; k++) {
        x[k] = 0.5 + 0.25 * k;
        y[k] = hh_action_potential(x[k], DT).peak;
    }
    double at = hh_threshold(5, 10, DT);
    fprintf(values, "| hh threshold | bisected | %.4f mV; peak just above it (+0.01 mV) %.2f mV, "
                    "just below it (-0.01 mV) %.2f mV |\n",
            at, hh_action_potential(at + 0.01, DT).peak, hh_action_potential(at - 0.01, DT).peak);
    Series s[1] = {{"peak of the response", x, y, N, "#1f77b4", SVG_DOTS}};
    Chart c = {"All-or-none response", "initial depolarisation (mV)", "peak u (mV)",
               0, 16, 0, 160, "threshold", at, 8};
    return svg_plot(fig_path("hh-all-or-none.svg"), &c, s, 1);
}

/* S15: 90 mV at 5, 6 and 8 ms after 15 mV, and the gates after the first shock. */
static int refractory(void)
{
    enum { N = 3, M = 500, G = 1000 };
    const double delay[N] = {5, 6, 8};
    const char *colors[N] = {"#d62728", "#ff7f0e", "#2ca02c"};
    static double t0[M + 1], u0[M + 1], t[N][M + 1], u[N][M + 1], tg[G + 1], h[G + 1], n[G + 1];
    static char names[N][32];
    Series s[N + 1];
    double y[4], rest[4];
    hh_rest(y);
    hh_rest(rest);
    y[0] += 15;
    for (int j = 0; j <= G; j++) {
        tg[j] = 0.02 * j;
        h[j] = y[2];
        n[j] = y[3];
        if (j <= M) {
            t0[j] = 0.03 * j;
        }
        for (int i = 0; i < 4 && j < G; i++) {
            hh_step(0, y, DT);
        }
    }
    hh_rest(y);
    y[0] += 15;
    for (int j = 0; j <= M; j++) {
        u0[j] = y[0];
        for (int i = 0; i < 6 && j < M; i++) {
            hh_step(0, y, DT);
        }
    }
    s[0] = (Series){"15 mV at 0 ms", t0, u0, M + 1, "#7f7f7f", SVG_LINE};
    for (int k = 0; k < N; k++) {
        double peak = 0;
        int fires = hh_second_response(15, 90, delay[k], DT, &peak);
        fprintf(values, "| hh second shock | 90 mV at %.0f ms | %s", delay[k],
                fires ? "rises again" : "only decays |\n");
        if (fires) {
            fprintf(values, ", peak %.2f mV |\n", peak);
        }
        hh_rest(y);
        y[0] += 15;
        for (long i = 0; i < lround(delay[k] / DT); i++) {
            hh_step(0, y, DT);
        }
        t[k][0] = delay[k];
        u[k][0] = y[0];
        y[0] += 90;
        for (int j = 1; j <= M; j++) {
            t[k][j] = delay[k] + (j - 1) * DT;
            u[k][j] = y[0];
            hh_step(0, y, DT);
        }
        snprintf(names[k], sizeof names[k], "then 90 mV at %.0f ms", delay[k]);
        s[k + 1] = (Series){names[k], t[k], u[k], M + 1, colors[k], SVG_LINE};
    }
    double lo = 5, hi = 6, peak;
    for (int it = 0; it < 8; it++) {
        double mid = 0.5 * (lo + hi);
        if (hh_second_response(15, 90, mid, DT, &peak) == 1) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    fprintf(values, "| hh second shock | 90 mV rises again from | %.2f ms after the first shock |\n",
            0.5 * (lo + hi));
    Chart c = {"A second shock during recovery", "time (ms)", "u (mV)", 0, 15, -20, 180,
               NULL, 0, 5};
    double span[2] = {0, 20}, h0[2] = {rest[2], rest[2]}, n0[2] = {rest[3], rest[3]};
    Series g[4] = {{"h (sodium, closes)", tg, h, G + 1, "#ff7f0e", SVG_LINE},
                   {"n (potassium, opens)", tg, n, G + 1, "#1f77b4", SVG_LINE},
                   {"h at rest", span, h0, 2, "#fdd0a2", SVG_LINE},
                   {"n at rest", span, n0, 2, "#c6dbef", SVG_LINE}};
    Chart cg = {"Gates after a 15 mV shock", "time (ms)", "gate value", 0, 20, 0, 1.25, NULL, 0, 5};
    return svg_plot(fig_path("hh-refractory.svg"), &c, s, N + 1) |
           svg_plot(fig_path("hh-recovery.svg"), &cg, g, 4);
}

int figs_hodgkin(void)
{
    return gates() | threshold() | all_or_none() | refractory();
}
