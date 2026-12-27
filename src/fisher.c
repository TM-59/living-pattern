/* Wright-Fisher genetic drift. Theory: docs/theory/04-wright-fisher.md. */
#include "fisher.h"
#include "rng.h"

#include <math.h>
#include <stddef.h>

/* S10: every copy picks its parent independently, which is the model itself and an exact binomial
 * draw. */
int fisher_next(uint64_t *rng, int copies, int count)
{
    double x = (double)count / copies;
    int drawn = 0;
    for (int k = 0; k < copies; k++) {
        drawn += rng_uniform(rng) < x;
    }
    return drawn;
}

/* S10 */
double fisher_transition(int copies, int i, int j)
{
    if (i <= 0 || i >= copies) {
        return i == j ? 1 : 0;
    }
    double x = (double)i / copies;
    double choose = lgamma(copies + 1.0) - lgamma(j + 1.0) - lgamma(copies - j + 1.0);
    return exp(choose + j * log(x) + (copies - j) * log1p(-x));
}

/* S10 and S12 */
int fisher_run(uint64_t *rng, int copies, int count, long *generations)
{
    if (!rng || copies < 1 || count < 0 || count > copies) {
        return -1;
    }
    long t = 0;
    while (count > 0 && count < copies) {
        count = fisher_next(rng, copies, count);
        t++;
    }
    if (generations != NULL) {
        *generations = t;
    }
    return count > 0;
}

/* S10 */
double fisher_fixation_probability(int copies, int count)
{
    return (double)count / copies;
}

/* S11 */
double fisher_heterozygosity(double h0, int copies, int t)
{
    return h0 * pow(1 - 1.0 / copies, t);
}

/* S12 */
double fisher_fixation_time(int copies, int count)
{
    double x = (double)count / copies;
    return -2.0 * copies * (1 - x) * log1p(-x) / x;
}
