/* Wright-Fisher genetic drift. Theory: docs/theory/04-wright-fisher.md. */
#include "fisher.h"

#include <math.h>

/* Not implemented yet: every result is out of range or NaN, so every check against theory fails. */
int fisher_next(uint64_t *rng, int copies, int count)
{
    (void)rng;
    return -1 - copies - count;
}

double fisher_transition(int copies, int i, int j)
{
    return NAN * (copies + i + j);
}

int fisher_run(uint64_t *rng, int copies, int count, long *generations)
{
    (void)rng;
    (void)generations;
    return -1 - copies - count;
}

double fisher_fixation_probability(int copies, int count)
{
    return NAN * (copies + count);
}

double fisher_heterozygosity(double h0, int copies, int t)
{
    return NAN * (h0 + copies + t);
}

double fisher_fixation_time(int copies, int count)
{
    return NAN * (copies + count);
}
