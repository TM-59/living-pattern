/* The Lotka-Volterra predator-prey model dx/dt = alpha x - beta x y, dy/dt = delta x y - gamma y.
 * Populations and time are pure numbers. Theory: docs/theory/01-lotka-volterra.md. */
#ifndef LOTKA_H
#define LOTKA_H

typedef struct {
    double alpha; /* prey birth rate */
    double beta;  /* predation rate */
    double gamma; /* predator death rate */
    double delta; /* predator births per predation */
} LotkaParams;

/* What lotka_measure reads off an orbit. */
typedef struct {
    double period;    /* mean of the full periods between upward crossings of x = x* */
    double mean_x;    /* time average of x over those periods */
    double mean_y;    /* time average of y over those periods */
    double drift;     /* largest |V(t) - V(0)| along the run */
    double first;     /* time of the first upward crossing */
    int periods;      /* full periods measured */
} LotkaOrbit;

/* The right-hand side: ds = (dx/dt, dy/dt) at s = (x, y). */
void lotka_derivative(const LotkaParams *p, const double s[2], double ds[2]);

/* One classical Runge-Kutta step of length dt, in place. */
void lotka_step(const LotkaParams *p, double s[2], double dt);

/* The coexistence equilibrium (gamma / delta, alpha / beta). */
void lotka_equilibrium(const LotkaParams *p, double s[2]);

/* The conserved quantity V = delta x - gamma ln x + beta y - alpha ln y. */
double lotka_invariant(const LotkaParams *p, const double s[2]);

/* The small-oscillation period 2 pi / sqrt(alpha gamma). */
double lotka_small_period(const LotkaParams *p);

/* Integrate from s0 with step dt until periods full periods have been measured (by tmax) and
 * fill out. Returns 0, or -1 when an argument is out of range or the periods were not reached. */
int lotka_measure(const LotkaParams *p, const double s0[2], double dt, int periods, double tmax,
                  LotkaOrbit *out);

#endif
