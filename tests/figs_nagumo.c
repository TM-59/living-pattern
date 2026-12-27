/* Figures and measured values of docs/theory/06-fitzhugh-nagumo.md. */
#include "../src/nagumo.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const FhnParams P = {0.7, 0.8, 0.08, 0};

/* S16: nullclines, the rest state and three orbits. */
static int phase(void)
{
    enum { N = 3, M = 1500, L = 100 };
    const double start[N] = {-0.85, -0.6, -0.4};
    const char *colors[N] = {"#1f77b4", "#ff7f0e", "#d62728"};
    static double v[N][M + 1], w[N][M + 1], nv[L + 1], cubic[L + 1], line[L + 1];
    static char names[N][32];
    double rest[2];
    fhn_rest(&P, rest);
    fprintf(values, "| fhn rest | a = 0.7, b = 0.8, I = 0 | v* = %.9f, w* = %.9f |\n", rest[0],
            rest[1]);
    for (int j = 0; j <= L; j++) {
        nv[j] = -2.5 + 0.05 * j;
        cubic[j] = nv[j] - nv[j] * nv[j] * nv[j] / 3;
        line[j] = (nv[j] + P.a) / P.b;
    }
    Series s[N + 3];
    s[0] = (Series){"dv/dt = 0", nv, cubic, L + 1, "#7f7f7f", SVG_LINE};
    s[1] = (Series){"dw/dt = 0", nv, line, L + 1, "#bdbdbd", SVG_LINE};
    for (int k = 0; k < N; k++) {
        double y[2] = {start[k], rest[1]};
        for (int j = 0; j <= M; j++) {
            v[k][j] = y[0];
            w[k][j] = y[1];
            for (int i = 0; i < 10; i++) {
                fhn_step(&P, y, 0.01);
            }
        }
        snprintf(names[k], sizeof names[k], "from v = %.2f", start[k]);
        s[k + 2] = (Series){names[k], v[k], w[k], M + 1, colors[k], SVG_LINE};
    }
    s[N + 2] = (Series){"rest state", &rest[0], &rest[1], 1, "#222222", SVG_DOTS};
    Chart c = {"FitzHugh-Nagumo phase plane, eps = 0.08", "v", "w", -2.5, 2.5, -1, 3, NULL, 0, 5};
    return svg_plot(fig_path("fhn-phase.svg"), &c, s, N + 3);
}

/* S17: bisected threshold against eps with the first-order formula. */
static int threshold(void)
{
    enum { N = 8 };
    const double eps[N] = {0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08};
    static double x[N], y[N], lx[2] = {0, 0.08}, ly[2];
    double rest[2], v2, v3;
    fhn_rest(&P, rest);
    if (fhn_branches(&P, &v2, &v3) != 0) {
        return -1;
    }
    double slope = (v2 - rest[0]) / pow(1 - v2 * v2, 2);
    ly[0] = v2;
    ly[1] = v2 + slope * lx[1];
    fprintf(values, "| fhn branches | at w* | v2 = %.9f, v3 = %.9f; slope of the threshold in eps "
                    "%.6f |\n", v2, v3, slope);
    for (int k = 0; k < N; k++) {
        FhnParams p = P;
        p.eps = eps[k];
        x[k] = eps[k];
        y[k] = fhn_threshold(&p, 0.01, 2000);
        fprintf(values, "| fhn threshold | eps = %.3f | v0 = %.6f (first order %.6f) |\n", eps[k],
                y[k], v2 + slope * eps[k]);
    }
    Series s[2] = {{"v2 + first-order term", lx, ly, 2, "#555555", SVG_LINE},
                   {"bisected on the orbits", x, y, N, "#d62728", SVG_DOTS}};
    Chart c = {"Excitability threshold", "eps", "threshold in v", 0, 0.08, -0.8, -0.5, NULL, 0, 4};
    return svg_plot(fig_path("fhn-threshold.svg"), &c, s, 2);
}

/* S17: largest v against the displaced v0. */
static int excursion(void)
{
    enum { N = 101 };
    const double eps[2] = {0.08, 0.02};
    const char *names[2] = {"eps = 0.08", "eps = 0.02"}, *colors[2] = {"#1f77b4", "#d62728"};
    static double x[N], y[2][N];
    double v2, v3;
    fhn_branches(&P, &v2, &v3);
    Series s[2];
    for (int k = 0; k < 2; k++) {
        FhnParams p = P;
        p.eps = eps[k];
        for (int j = 0; j < N; j++) {
            x[j] = -1 + 0.006 * j;
            y[k][j] = fhn_excursion(&p, x[j], 0.01, 2000);
        }
        s[k] = (Series){names[k], x, y[k], N, colors[k], SVG_LINE};
    }
    Chart c = {"Largest v after a displacement", "v0", "largest v", -1, -0.4, -1, 3, "v2", v2, 4};
    return svg_plot(fig_path("fhn-excursion.svg"), &c, s, 2);
}

/* S18: the front at four times with the predicted positions. */
static int front(void)
{
    enum { N = 600, K = 4 };
    const char *colors[K] = {"#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"};
    static double x[N], v[K][N], px[K], py[K];
    static char names[K][16];
    FhnParams p = P;
    FhnMedium m;
    double v2, v3, speed = fhn_front_speed(&P, 1);
    p.eps = 0;
    fhn_branches(&P, &v2, &v3);
    if (fhn_medium_init(&m, &p, N, 1, 0.1) != 0) {
        return -1;
    }
    for (int i = 0; i < 100; i++) {
        m.v[i] = v3;
    }
    Series s[K + 1];
    for (int k = 0; k < K; k++) {
        for (int i = 0; i < 5000; i++) {
            fhn_medium_step(&m, &p, 1, 0.002);
        }
        double at = NAN;
        for (int i = 0; i < N; i++) {
            x[i] = 0.1 * i;
            v[k][i] = m.v[i];
            if (i > 0 && v[k][i - 1] > 0 && v[k][i] <= 0) {
                at = 0.1 * (i - 1 + v[k][i - 1] / (v[k][i - 1] - v[k][i]));
            }
        }
        px[k] = k == 0 ? at : px[0] + speed * 10 * k;
        fprintf(values, "| fhn front | t = %d | v = 0 at x = %.4f (predicted %.4f, speed %.6f) |\n",
                10 * (k + 1), at, px[k], speed);
        snprintf(names[k], sizeof names[k], "t = %d", 10 * (k + 1));
        s[k] = (Series){names[k], x, v[k], N, colors[k], SVG_LINE};
    }
    fhn_medium_free(&m);
    s[K] = (Series){"predicted from t = 10", px, py, K, "#222222", SVG_DOTS};
    Chart c = {"Front into the resting medium, w frozen", "x", "v", 0, 60, -2, 4, NULL, 0, 6};
    return svg_plot(fig_path("fhn-front.svg"), &c, s, K + 1);
}

/* The state of a cell in the spiral figure: 2 excited, 1 refractory, 0 neither. */
static int state(const FhnMedium *m, int i, int j)
{
    int k = j * m->nx + i;
    return m->v[k] > 0 ? 2 : m->w[k] > 0.4 ? 1 : 0;
}

/* S18: a broken wave at three times, one rectangle per run of equal cells (every second row and
 * column) to keep the file small. */
static int spiral(void)
{
    enum { SIDE = 200, PANEL = 210, GAP = 20 };
    const int when[3] = {30, 80, 400};
    const char *fill[3] = {"", "#c9ced6", "#1d2a3a"};
    FhnParams p = P;
    FhnMedium m;
    p.b = 0.5;
    FILE *fp = fopen(fig_path("fhn-spiral.svg"), "w");
    if (!fp || fhn_medium_init(&m, &p, SIDE, SIDE, 0.5) != 0) {
        return -1;
    }
    int width = 3 * PANEL + 4 * GAP, height = PANEL + 2 * GAP + 10, step = 0;
    fprintf(fp,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 %d %d\" width=\"%d\" "
            "height=\"%d\" font-family=\"sans-serif\" font-size=\"14\">\n"
            "<rect width=\"%d\" height=\"%d\" fill=\"#ffffff\"/>\n",
            width, height, width, height, width, height);
    fhn_medium_wave(&m, &p, SIDE / 2);
    for (int k = 0; k < 3; k++) {
        for (; step < when[k] * 20; step++) {
            fhn_medium_step(&m, &p, 1, 0.05);
        }
        double cell = 2.0 * PANEL / SIDE;
        int ox = GAP + k * (PANEL + GAP), oy = GAP + 10;
        fprintf(fp, "<text x=\"%d\" y=\"%d\" text-anchor=\"middle\" fill=\"#222\">t = %d</text>\n"
                    "<rect x=\"%d\" y=\"%d\" width=\"%d\" height=\"%d\" fill=\"#f4f1e8\"/>\n",
                ox + PANEL / 2, GAP + 2, when[k], ox, oy, PANEL, PANEL);
        for (int j = 0; j < SIDE; j += 2) {
            for (int i = 0; i < SIDE;) {
                int end = i, now = state(&m, i, j);
                while (end < SIDE && state(&m, end, j) == now) {
                    end += 2;
                }
                if (now > 0) {
                    fprintf(fp, "<rect x=\"%.1f\" y=\"%.1f\" width=\"%.1f\" height=\"%.1f\" "
                                "fill=\"%s\"/>\n",
                            ox + i * cell / 2, oy + j * cell / 2, (end - i) * cell / 2, cell,
                            fill[now]);
                }
                i = end;
            }
        }
        fprintf(fp, "<rect x=\"%d\" y=\"%d\" width=\"%d\" height=\"%d\" fill=\"none\" "
                    "stroke=\"#888\"/>\n", ox, oy, PANEL, PANEL);
        fprintf(values, "| fhn spiral | b = 0.5, t = %d | excited share %.4f |\n", when[k],
                fhn_medium_excited(&m));
    }
    fhn_medium_free(&m);
    fprintf(fp, "</svg>\n");
    return fclose(fp) == 0 ? 0 : -1;
}

int figs_nagumo(void)
{
    return phase() | threshold() | excursion() | front() | spiral();
}
