/* The SIR epidemic ds/dt = -beta s i, di/dt = beta s i - gamma i, dr/dt = gamma i for the
 * susceptible, infectious and removed fractions of a closed population.
 * Theory: docs/theory/02-sir.md. */
#ifndef SIR_H
#define SIR_H

typedef struct {
    double beta;  /* transmission rate */
    double gamma; /* removal rate; 1 / gamma is the mean infectious period */
} SirParams;

/* What sir_run reads off an epidemic. */
typedef struct {
    double peak;     /* largest infectious fraction */
    double t_peak;   /* when it occurs */
    double s_end;    /* susceptible fraction left at the end */
    double drift;    /* largest |C(t) - C(0)| of the first integral */
    double leak;     /* largest |s + i + r - (s + i + r at t = 0)| */
    double duration; /* time until the infectious fraction fell below the cutoff */
} SirRun;

/* The right-hand side: dy = (ds, di, dr) / dt at y = (s, i, r). */
void sir_derivative(const SirParams *p, const double y[3], double dy[3]);

/* One Runge-Kutta step of length dt, in place. */
void sir_step(const SirParams *p, double y[3], double dt);

/* The basic reproduction number beta / gamma. */
double sir_r0(const SirParams *p);

/* The first integral C = s + i - ln(s) / R0. */
double sir_invariant(const SirParams *p, const double y[3]);

/* The largest infectious fraction from (s0, i0) in theory. */
double sir_peak(const SirParams *p, double s0, double i0);

/* The susceptible fraction left at the end, from the final-size equation
 * ln(s0 / s) = R0 (s0 + i0 - s). */
double sir_final_susceptible(const SirParams *p, double s0, double i0);

/* Integrate from (s0, i0, 0) until the infectious fraction is below cutoff and falling. Returns 0,
 * or -1 when an argument is out of range or tmax was reached first. */
int sir_run(const SirParams *p, double s0, double i0, double dt, double cutoff, double tmax,
            SirRun *out);

#endif
