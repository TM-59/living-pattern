/* The FitzHugh-Nagumo excitable system dv/dt = v - v^3/3 - w + I, dw/dt = eps (v + a - b w), alone
 * and in a medium where v diffuses. All quantities are pure numbers.
 * Theory: docs/theory/06-fitzhugh-nagumo.md. */
#ifndef NAGUMO_H
#define NAGUMO_H

typedef struct {
    double a, b;    /* the straight nullcline w = (v + a) / b; 0 < b < 1 */
    double eps;     /* speed of the recovery w relative to v */
    double current; /* stimulus I */
} FhnParams;

/* A sheet of nx by ny cells of side h with no flux through its edges, row by row. */
typedef struct {
    int nx, ny;
    double h;
    double *v, *w;
    double *next; /* scratch for one step */
} FhnMedium;

/* The right-hand side: dy = (dv, dw) / dt at y = (v, w). */
void fhn_derivative(const FhnParams *p, const double y[2], double dy[2]);

/* One Runge-Kutta step of length dt, in place. */
void fhn_step(const FhnParams *p, double y[2], double dt);

/* The rest state: the crossing of the two nullclines (the only one because b < 1). */
void fhn_rest(const FhnParams *p, double y[2]);

/* The two other roots of v - v^3/3 - w* + I = 0 at the rest value w*: the middle one, which is the
 * threshold for eps -> 0, and the upper one, the excited state. Returns 0, or -1 when there are
 * none (the rest state is not excitable). */
int fhn_branches(const FhnParams *p, double *middle, double *upper);

/* The largest v reached after v is set to v0 at the rest value of w, until v falls below its rest
 * value or time tmax. */
double fhn_excursion(const FhnParams *p, double v0, double dt, double tmax);

/* The v0 above which that excursion passes v = 1, by bisection between rest and upper branch. */
double fhn_threshold(const FhnParams *p, double dt, double tmax);

/* The speed of the front from the rest to the excited state when w is frozen at its rest value and
 * v diffuses with coefficient d: sqrt(d / 6) (v1 - 2 v2 + v3); NAN when not excitable. */
double fhn_front_speed(const FhnParams *p, double d);

/* Allocate a sheet at rest. Returns 0 on success. */
int fhn_medium_init(FhnMedium *m, const FhnParams *p, int nx, int ny, double h);
void fhn_medium_free(FhnMedium *m);

/* Start a wave towards larger x in the first `rows` rows: an excited band in the middle of the
 * sheet with a refractory band behind it. With rows < ny the wave has a free end. */
void fhn_medium_wave(FhnMedium *m, const FhnParams *p, int rows);

/* One explicit step of dv/dt = f(v, w) + d (v_xx + v_yy), dw/dt = g(v, w). */
void fhn_medium_step(FhnMedium *m, const FhnParams *p, double d, double dt);

/* The share of the cells with v > 0. */
double fhn_medium_excited(const FhnMedium *m);

#endif
