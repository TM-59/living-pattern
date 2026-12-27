/* Logistic growth dN/dt = r N (1 - N / K). Theory: docs/theory/03-logistic.md. */
#ifndef LOGISTIC_H
#define LOGISTIC_H

typedef struct {
    double r; /* growth rate of a small population */
    double k; /* carrying capacity */
} LogisticParams;

/* What logistic_inflection reads off a growing population. */
typedef struct {
    double t;    /* time of fastest growth */
    double n;    /* population then */
    double rate; /* dN/dt then */
} LogisticInflection;

/* dN/dt at population n. */
double logistic_rate(const LogisticParams *p, double n);

/* The population one Runge-Kutta step of length dt later. */
double logistic_step(const LogisticParams *p, double n, double dt);

/* The analytic solution at time t from n0 at time 0. */
double logistic_solution(const LogisticParams *p, double n0, double t);

/* The analytic time of fastest growth from n0 < k / 2: ln(k / n0 - 1) / r. */
double logistic_inflection_time(const LogisticParams *p, double n0);

/* Integrate from n0 and find where dN/dt is largest. Returns 0, or -1 when an argument is out of
 * range (0 < n0 < k / 2 is needed) or the maximum was not reached by tmax. */
int logistic_inflection(const LogisticParams *p, double n0, double dt, double tmax,
                        LogisticInflection *out);

#endif
