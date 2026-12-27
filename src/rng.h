/* The SplitMix64 random number generator (Steele, Lea and Flood 2014). */
#ifndef RNG_H
#define RNG_H

#include <stdint.h>

/* Uniform on [0, 1); advances the state, which may start at any value. */
double rng_uniform(uint64_t *state);

#endif
