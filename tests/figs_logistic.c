/* Figures and measured values of docs/theory/03-logistic.md. */
#include "../src/logistic.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const LogisticParams P = {0.7, 250.0};
static const double DT = 0.01;

/* S08: integrated populations on the analytic curves. */
static int curves(void)
{
    enum { N = 3, M = 150, D = 16 };
    const double start[N] = {0.004, 0.2, 1.5};
    const char *colors[N] = {"#1f77b4", "#2ca02c", "#d62728"};
    static double lt[M + 1], ln[N][M + 1], dt[D], dn[N][D];
    static char names[2 * N][48];
    Series s[2 * N];
    for (int k = 0; k < N; k++) {
        double n0 = start[k] * P.k, n = n0, worst = 0;
        for (int j = 0; j <= M; j++) {
            lt[j] = 0.1 * j;
            ln[k][j] = logistic_solution(&P, n0, lt[j]);
        }
        for (int i = 0, d = 0; i <= 1500; i++) {
            if (i % 100 == 0) {
                dt[d] = i * DT;
                dn[k][d++] = n;
            }
            double want = logistic_solution(&P, n0, i * DT);
            worst = fmax(worst, fabs(n - want) / want);
            n = logistic_step(&P, n, DT);
        }
        fprintf(values, "| logistic | N0 = %.3f K, 0 <= t <= 15 | largest relative difference "
                        "from the solution %.2e |\n", start[k], worst);
        snprintf(names[k], sizeof names[k], "solution, N0 = %.3f K", start[k]);
        snprintf(names[N + k], sizeof names[N + k], "integrated, N0 = %.3f K", start[k]);
        s[k] = (Series){names[k], lt, ln[k], M + 1, colors[k], SVG_LINE};
        s[N + k] = (Series){names[N + k], dt, dn[k], D, colors[k], SVG_DOTS};
    }
    Chart c = {"Logistic growth, r = 0.7, K = 250", "time t", "population N",
               0, 15, 0, 500, NULL, 0, 5};
    return svg_plot(fig_path("logistic-curves.svg"), &c, s, 2 * N);
}

/* S08: log10 of the relative error at t = 5 against log10 dt. */
static int convergence(void)
{
    enum { N = 6 };
    const int steps[N] = {10, 20, 40, 80, 160, 320};
    static double ex[N], ey[N], gx[2], gy[2];
    double n0 = 0.1 * P.k, want = logistic_solution(&P, n0, 5);
    for (int k = 0; k < N; k++) {
        double n = n0, dt = 5.0 / steps[k];
        for (int i = 0; i < steps[k]; i++) {
            n = logistic_step(&P, n, dt);
        }
        ex[k] = log10(dt);
        ey[k] = log10(fabs(n - want) / want);
        fprintf(values, "| logistic convergence | dt = %.6f | relative error at t = 5: %.3e |\n", dt,
                fabs(n - want) / want);
    }
    gx[0] = ex[0];
    gx[1] = ex[N - 1];
    gy[1] = ey[N - 1];
    gy[0] = gy[1] + 4 * (gx[0] - gx[1]);
    Series s[2] = {{"slope 4", gx, gy, 2, "#555555", SVG_LINE},
                   {"Runge-Kutta, N0 = 0.1 K", ex, ey, N, "#1f77b4", SVG_DOTS}};
    Chart c = {"Error of the integrated population at t = 5", "log10 dt", "log10 relative error",
               -2, 0, -12, -2, NULL, 0, 5};
    return svg_plot(fig_path("logistic-convergence.svg"), &c, s, 2);
}

/* S09: dN/dt against N along the integrated growth. */
static int rate(void)
{
    enum { M = 1800 };
    static double x[M + 1], y[M + 1];
    double n = 0.004 * P.k, px = P.k / 2, py = P.r * P.k / 4;
    LogisticInflection m;
    if (logistic_inflection(&P, n, DT, 100, &m) != 0) {
        return -1;
    }
    fprintf(values, "| logistic inflection | N0 = 0.004 K | t %.9f (theory %.9f), N %.6f (K / 2 = "
                    "%.1f), dN/dt %.9f (r K / 4 = %.2f) |\n",
            m.t, logistic_inflection_time(&P, n), m.n, px, m.rate, py);
    for (int j = 0; j <= M; j++) {
        x[j] = n;
        y[j] = logistic_rate(&P, n);
        n = logistic_step(&P, n, DT);
    }
    Series s[2] = {{"along the integrated growth", x, y, M + 1, "#1f77b4", SVG_LINE},
                   {"theory: (K / 2, r K / 4)", &px, &py, 1, "#d62728", SVG_DOTS}};
    Chart c = {"Growth rate against population", "population N", "dN/dt", 0, 250, 0, 60,
               NULL, 0, 5};
    return svg_plot(fig_path("logistic-rate.svg"), &c, s, 2);
}

int figs_logistic(void)
{
    return curves() | convergence() | rate();
}
