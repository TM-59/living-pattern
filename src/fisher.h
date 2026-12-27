/* Wright-Fisher genetic drift: one neutral locus with two alleles in a population of N diploids,
 * that is 2N gene copies ("copies" below). Theory: docs/theory/04-wright-fisher.md. */
#ifndef FISHER_H
#define FISHER_H

#include <stdint.h>

/* The number of copies of the allele in the next generation, given count now: a binomial draw of
 * `copies` parents, each carrying the allele with probability count / copies. */
int fisher_next(uint64_t *rng, int copies, int count);

/* The probability of going from i copies to j copies in one generation. */
double fisher_transition(int copies, int i, int j);

/* Follow the allele from count copies until it is lost or fixed. Returns 1 when fixed and 0 when
 * lost, or -1 when an argument is out of range; *generations (if not NULL) is the time taken. */
int fisher_run(uint64_t *rng, int copies, int count, long *generations);

/* The probability that a neutral allele starting from count copies is fixed: count / copies. */
double fisher_fixation_probability(int copies, int count);

/* The expected heterozygosity 2 x (1 - x) after t generations, h0 (1 - 1 / copies)^t. */
double fisher_heterozygosity(double h0, int copies, int t);

/* The mean time to fixation, given fixation, in the diffusion limit (generations):
 * -2 copies (1 - x) ln(1 - x) / x at frequency x = count / copies. */
double fisher_fixation_time(int copies, int count);

#endif
