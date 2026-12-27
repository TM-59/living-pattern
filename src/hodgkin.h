/* The Hodgkin-Huxley membrane (squid giant axon, 6.3 C) with the constants of the 1952 paper.
 * u is the depolarisation from rest in mV (the paper's -V), time is in ms, currents are in
 * uA/cm^2, conductances in mS/cm^2 and the capacitance is 1 uF/cm^2, so a charge of 1 nC/cm^2
 * delivered at once raises u by 1 mV. Theory: docs/theory/05-hodgkin-huxley.md. */
#ifndef HODGKIN_H
#define HODGKIN_H

/* What hh_action_potential reads off the response to one shock; times are NAN when not reached. */
typedef struct {
    double peak;       /* largest u after the shock's own depolarisation, mV */
    double undershoot; /* depth of the phase below rest after the spike, mV */
    double rise;       /* time from u = 20 mV on the way up to the peak, ms */
    double fall;       /* time from the peak back to u = 0, ms */
} HhSpike;

/* Opening and closing rates (1/ms) of the gates m, h and n at depolarisation u. */
void hh_rates(double u, double alpha[3], double beta[3]);

/* The state (u, m, h, n) at rest: u = 0 and each gate at alpha / (alpha + beta). */
void hh_rest(double y[4]);

/* The ionic current through the membrane, outward positive. */
double hh_ionic_current(const double y[4]);

/* The right-hand side under an applied current (depolarising positive). */
void hh_derivative(double current, const double y[4], double dy[4]);

/* One Runge-Kutta step of length dt, in place. */
void hh_step(double current, double y[4], double dt);

/* The response to a sudden depolarisation of the resting membrane by shock mV, for 30 ms. */
HhSpike hh_action_potential(double shock, double dt);

/* The smallest sudden depolarisation of the resting membrane that fires a spike (u > 50 mV),
 * between lo (which must not fire) and hi (which must), by bisection. */
double hh_threshold(double lo, double hi, double dt);

/* A shock of `first` mV at time 0 and one of `second` mV after `delay` ms. Returns 1 and the peak
 * of the second response when u turns upwards again before it is back at rest, 0 when it only
 * falls. */
int hh_second_response(double first, double second, double delay, double dt, double *peak);

#endif
