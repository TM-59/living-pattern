/* The FitzHugh-Nagumo excitable system and medium. Theory: docs/theory/06-fitzhugh-nagumo.md. */
#include "nagumo.h"
#include "ode.h"

#include <math.h>
#include <stdlib.h>

/* S16 */
void fhn_derivative(const FhnParams *p, const double y[2], double dy[2])
{
    dy[0] = y[0] - y[0] * y[0] * y[0] / 3 - y[1] + p->current;
    dy[1] = p->eps * (y[0] + p->a - p->b * y[1]);
}

static void rhs(const void *p, const double *y, double *dy)
{
    fhn_derivative(p, y, dy);
}

/* S16 */
void fhn_step(const FhnParams *p, double y[2], double dt)
{
    ode_rk4(rhs, p, 2, y, dt);
}

/* S16: v - v^3/3 - (v + a) / b + I falls monotonically in v because b < 1; bisect its root. */
void fhn_rest(const FhnParams *p, double y[2])
{
    double lo = -10, hi = 10;
    for (int k = 0; k < 100; k++) {
        double v = 0.5 * (lo + hi);
        if (v - v * v * v / 3 - (v + p->a) / p->b + p->current > 0) {
            lo = v;
        } else {
            hi = v;
        }
    }
    y[0] = 0.5 * (lo + hi);
    y[1] = (y[0] + p->a) / p->b;
}

/* S17: dividing the cubic by (v - v*) leaves v^2 + v* v + v*^2 - 3 = 0. */
int fhn_branches(const FhnParams *p, double *middle, double *upper)
{
    double y[2];
    fhn_rest(p, y);
    double disc = 12 - 3 * y[0] * y[0];
    if (disc <= 0 || y[0] >= -1) {
        return -1;
    }
    *middle = 0.5 * (-y[0] - sqrt(disc));
    *upper = 0.5 * (-y[0] + sqrt(disc));
    return 0;
}

/* S17 */
double fhn_excursion(const FhnParams *p, double v0, double dt, double tmax)
{
    double y[2], rest, top = v0;
    fhn_rest(p, y);
    rest = y[0];
    y[0] = v0;
    for (long k = 1; k * dt <= tmax && y[0] >= rest; k++) {
        fhn_step(p, y, dt);
        top = fmax(top, y[0]);
    }
    return top;
}

/* S17 */
double fhn_threshold(const FhnParams *p, double dt, double tmax)
{
    double y[2], middle, upper;
    if (fhn_branches(p, &middle, &upper) != 0) {
        return NAN;
    }
    fhn_rest(p, y);
    double lo = y[0], hi = fmin(upper, 1);
    for (int k = 0; k < 40; k++) {
        double mid = 0.5 * (lo + hi);
        if (fhn_excursion(p, mid, dt, tmax) > 1) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/* S18 */
double fhn_front_speed(const FhnParams *p, double d)
{
    double y[2], middle, upper;
    if (fhn_branches(p, &middle, &upper) != 0) {
        return NAN;
    }
    fhn_rest(p, y);
    return sqrt(d / 6) * (y[0] - 2 * middle + upper);
}

int fhn_medium_init(FhnMedium *m, const FhnParams *p, int nx, int ny, double h)
{
    size_t n = (size_t)nx * (size_t)ny;
    if (nx < 2 || ny < 1 || !(h > 0)) {
        return -1;
    }
    *m = (FhnMedium){nx, ny, h, malloc(n * sizeof(double)), malloc(n * sizeof(double)),
                     malloc(n * sizeof(double))};
    if (!m->v || !m->w || !m->next) {
        fhn_medium_free(m);
        return -1;
    }
    double y[2];
    fhn_rest(p, y);
    for (size_t i = 0; i < n; i++) {
        m->v[i] = y[0];
        m->w[i] = y[1];
    }
    return 0;
}

void fhn_medium_free(FhnMedium *m)
{
    free(m->v);
    free(m->w);
    free(m->next);
    m->v = m->w = m->next = NULL;
}

/* S18 */
void fhn_medium_wave(FhnMedium *m, const FhnParams *p, int rows)
{
    double y[2], middle, upper = 2;
    fhn_rest(p, y);
    fhn_branches(p, &middle, &upper);
    for (int j = 0; j < rows; j++) {
        for (int i = 0; i < m->nx / 2; i++) {
            if (i >= m->nx * 2 / 5) {
                m->v[j * m->nx + i] = upper;
            } else if (i >= m->nx / 5) {
                m->w[j * m->nx + i] = y[1] + 1;
            }
        }
    }
}

/* S18: the five-point Laplacian; a neighbour outside the sheet is the cell itself (no flux). */
void fhn_medium_step(FhnMedium *m, const FhnParams *p, double d, double dt)
{
    int nx = m->nx, ny = m->ny;
    double c = d / (m->h * m->h);
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            int k = j * nx + i;
            double here = m->v[k], y[2] = {here, m->w[k]}, dy[2];
            double sum = (i > 0 ? m->v[k - 1] : here) + (i < nx - 1 ? m->v[k + 1] : here) +
                         (j > 0 ? m->v[k - nx] : here) + (j < ny - 1 ? m->v[k + nx] : here);
            fhn_derivative(p, y, dy);
            m->next[k] = here + dt * (dy[0] + c * (sum - 4 * here));
            m->w[k] += dt * dy[1];
        }
    }
    double *old = m->v;
    m->v = m->next;
    m->next = old;
}

/* S18 */
double fhn_medium_excited(const FhnMedium *m)
{
    long n = (long)m->nx * m->ny, on = 0;
    for (long k = 0; k < n; k++) {
        on += m->v[k] > 0;
    }
    return (double)on / n;
}
