/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * The Lotka-Volterra figures are here; each further model has its own tests/figs_<model>.c. Every
 * curve is computed by the models in src; nothing is drawn by hand. */
#include "../src/lotka.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static const LotkaParams P = {2.0 / 3.0, 4.0 / 3.0, 1.0, 1.0};
static const double DT = 0.002;
static char dir[512];
FILE *values;

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

static int measure(double eps, int periods, LotkaOrbit *o)
{
    double eq[2];
    lotka_equilibrium(&P, eq);
    double s0[2] = {eq[0] * exp(eps), eq[1]};
    return lotka_measure(&P, s0, DT, periods, 1e4, o);
}

/* S01: closed orbits around the equilibrium. */
static int phase(void)
{
    enum { N = 4, M = 400 };
    const double eps[N] = {0.25, 0.5, 1.0, log(3.0)};
    const char *colors[N] = {"#2ca02c", "#1f77b4", "#9467bd", "#d62728"};
    static double ox[N][M + 1], oy[N][M + 1];
    static char names[N][48];
    double eq[2];
    lotka_equilibrium(&P, eq);
    Series s[N + 1];
    for (int k = 0; k < N; k++) {
        LotkaOrbit o;
        if (measure(eps[k], 1, &o) != 0) {
            return -1;
        }
        double s0[2] = {eq[0] * exp(eps[k]), eq[1]}, h = o.period / (M * 10);
        for (int j = 0; j <= M; j++) {
            ox[k][j] = s0[0];
            oy[k][j] = s0[1];
            for (int i = 0; i < 10 && j < M; i++) {
                lotka_step(&P, s0, h);
            }
        }
        snprintf(names[k], sizeof names[k], "amplitude %.3f, period %.4f", eps[k], o.period);
        s[k] = (Series){names[k], ox[k], oy[k], M + 1, colors[k], SVG_LINE};
        fprintf(values, "| phase | amplitude %.4f | period %.9f, closes to %.2e |\n", eps[k],
                o.period, hypot(ox[k][M] - ox[k][0], oy[k][M] - oy[k][0]));
    }
    s[N] = (Series){"equilibrium (x*, y*)", &eq[0], &eq[1], 1, "#222222",
                    SVG_DOTS};
    Chart c = {"Lotka-Volterra orbits", "prey x", "predator y", 0, 3.5, 0, 2.1, NULL, 0, 7};
    return svg_plot(fig_path("phase.svg"), &c, s, N + 1);
}

/* S01: log10 error at t = 10 against log10 dt. */
static int convergence(void)
{
    enum { N = 6 };
    const double steps[N] = {0.4, 0.2, 0.1, 0.05, 0.025, 0.0125};
    static double ex[N], ey[N], gx[2], gy[2];
    double ref[2] = {2.0, 0.5};
    for (int i = 0; i < 20000; i++) {
        lotka_step(&P, ref, 0.0005);
    }
    for (int k = 0; k < N; k++) {
        double s[2] = {2.0, 0.5};
        int n = (int)lround(10 / steps[k]);
        for (int i = 0; i < n; i++) {
            lotka_step(&P, s, steps[k]);
        }
        double err = hypot(s[0] - ref[0], s[1] - ref[1]);
        ex[k] = log10(steps[k]);
        ey[k] = log10(err);
        fprintf(values, "| convergence | dt = %.4f | error at t = 10: %.3e |\n", steps[k], err);
    }
    gx[0] = ex[0];
    gx[1] = ex[N - 1];
    gy[1] = ey[N - 1];
    gy[0] = gy[1] + 4 * (gx[0] - gx[1]);
    Series s[2] = {{"Runge-Kutta, start (2, 0.5)", ex, ey, N, "#1f77b4", SVG_DOTS},
                   {"slope 4", gx, gy, 2, "#555555", SVG_LINE}};
    Chart c = {"Runge-Kutta error at t = 10", "log10 dt", "log10 error", 0, 0, 0, 0, NULL, 0, 0};
    return svg_plot(fig_path("convergence.svg"), &c, s, 2);
}

/* S02: (V(t) - V(0)) / (V(0) - V*) over 20 periods for two steps. */
static int invariant(void)
{
    enum { M = 400 };
    const double steps[2] = {0.002, 0.004};
    const char *colors[2] = {"#1f77b4", "#d62728"};
    const char *names[2] = {"dt = 0.002", "dt = 0.004"};
    static double tx[2][M + 1], vy[2][M + 1];
    double eq[2], s0[2] = {2.0, 0.5};
    lotka_equilibrium(&P, eq);
    double v0 = lotka_invariant(&P, s0), energy = v0 - lotka_invariant(&P, eq);
    LotkaOrbit o;
    if (lotka_measure(&P, s0, DT, 20, 1e4, &o) != 0) {
        return -1;
    }
    double tend = o.first + 20 * o.period;
    Series s[2];
    for (int k = 0; k < 2; k++) {
        double z[2] = {2.0, 0.5}, worst = 0;
        long total = lround(tend / steps[k]), every = total / M;
        for (int j = 0; j <= M; j++) {
            tx[k][j] = j * every * steps[k];
            vy[k][j] = (lotka_invariant(&P, z) - v0) / energy;
            worst = fmax(worst, fabs(vy[k][j]));
            vy[k][j] *= 1e12; /* plotted in units of 1e-12 */
            for (long i = 0; i < every && j < M; i++) {
                lotka_step(&P, z, steps[k]);
            }
        }
        fprintf(values, "| invariant | %s, 20 periods (t = %.2f) | largest sampled |V - V(0)| / "
                        "(V(0) - V*) = %.3e |\n",
                names[k], tend, worst);
        s[k] = (Series){names[k], tx[k], vy[k], M + 1, colors[k], SVG_LINE};
    }
    Chart c = {"Drift of the conserved quantity, start (2, 0.5)", "t",
               "(V(t) - V(0)) / (V(0) - V*), units of 1e-12", 0, 0, 0, 0, NULL, 0, 0};
    return svg_plot(fig_path("invariant.svg"), &c, s, 2);
}

/* S03: measured period against amplitude, with the small-oscillation period. */
static int period(void)
{
    enum { N = 15 };
    static double ax[N], ty[N], lx[2] = {0, 1.6}, ly[2];
    ly[0] = ly[1] = lotka_small_period(&P);
    for (int k = 0; k < N; k++) {
        LotkaOrbit o;
        ax[k] = 0.1 * (k + 1);
        if (measure(ax[k], 3, &o) != 0) {
            return -1;
        }
        ty[k] = o.period;
        fprintf(values, "| period | amplitude %.2f | %.9f (T0 = %.9f, ratio %.6f) |\n", ax[k],
                ty[k], ly[0], ty[k] / ly[0]);
    }
    Series s[2] = {{"T0 = 2 pi / sqrt(alpha gamma)", lx, ly, 2, "#555555", SVG_LINE},
                   {"measured period", ax, ty, N, "#d62728", SVG_DOTS}};
    Chart c = {"Period against amplitude", "amplitude eps (start x = x* e^eps, y = y*)", "period",
               0, 1.6, 7, 13, NULL, 0, 8};
    return svg_plot(fig_path("period.svg"), &c, s, 2);
}

/* S04: x(t) and y(t) over three periods with their equilibrium values. */
static int timeseries(void)
{
    enum { M = 600 };
    static double tx[M + 1], xs[M + 1], ys[M + 1], hx[2], hx1[2], hy1[2];
    LotkaOrbit o;
    if (measure(log(3.0), 3, &o) != 0) {
        return -1;
    }
    double eq[2], z[2] = {3.0, 0.5}, tend = 3 * o.period, h = tend / (M * 10);
    lotka_equilibrium(&P, eq);
    for (int j = 0; j <= M; j++) {
        tx[j] = j * 10 * h;
        xs[j] = z[0];
        ys[j] = z[1];
        for (int i = 0; i < 10 && j < M; i++) {
            lotka_step(&P, z, h);
        }
    }
    hx[0] = 0;
    hx[1] = tend;
    hx1[0] = hx1[1] = eq[0];
    hy1[0] = hy1[1] = eq[1];
    fprintf(values, "| time averages | start (3, 0.5), 3 periods | mean x %.12f (x* = %.12f), "
                    "mean y %.12f (y* = %.12f) |\n",
            o.mean_x, eq[0], o.mean_y, eq[1]);
    Series s[4] = {{"prey x", tx, xs, M + 1, "#1f77b4", SVG_LINE},
                   {"predator y", tx, ys, M + 1, "#d62728", SVG_LINE},
                   {"x* = gamma / delta", hx, hx1, 2, "#9ecae1", SVG_LINE},
                   {"y* = alpha / beta", hx, hy1, 2, "#fcae91", SVG_LINE}};
    Chart c = {"Populations against time, start (3, 0.5)", "t", "population", 0, tend, 0, 5,
               NULL, 0, 0};
    return svg_plot(fig_path("timeseries.svg"), &c, s, 4);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nLotka-Volterra: alpha = 2/3, beta = 4/3, gamma = 1, delta = 1, "
                    "dt = %.3f unless stated.\n\n| Figure | Point | Value |\n|---|---|---|\n",
            DT);
    int bad = phase() | convergence() | invariant() | period() | timeseries() |
              figs_sir() | figs_logistic() | figs_fisher() | figs_hodgkin() | figs_nagumo();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
