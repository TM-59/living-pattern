# 4. Wright–Fisher genetic drift

A population of $N$ diploid individuals carries $2N$ copies of a gene that comes in two versions (alleles). Neither has an advantage, so its share changes by chance alone. Time is counted in generations. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S10 — The model and the fixation probability

**Statement.** Each of the $2N$ copies of the next generation picks its parent copy at random, so from $i$ copies of the allele the next number is binomial:

$$P_{ij} = \binom{2N}{j} x^j (1 - x)^{2N - j}, \qquad x = \frac{i}{2N} .$$

Sooner or later the allele is lost ($0$ copies) or fixed ($2N$ copies). It is fixed with the probability

$$u(x) = x ,$$

so a new mutation, present in one copy, is fixed with probability $1/(2N)$.

![Allele frequencies under drift](figures/fisher-trajectories.svg)

*Figure: the allele frequency in eight simulated populations with $2N = 100$, all starting at $x = 0.5$. Each ends at 0 or 1.*

![Fixation probability of a new allele](figures/fisher-fixation.svg)

*Figure: share of 400 000 simulated populations in which a single new copy was fixed (dots) against $1/(2N)$ (line), on logarithmic axes.*

**Assumptions and where they break.** No selection, no new mutation, no migration, generations that do not overlap, random mating (including selfing) and a constant population size. A real population drifts like a Wright–Fisher population with a smaller, "effective", size.

**Derivation.** The mean of the binomial is $2N \cdot x$, so the expected frequency never changes. In the end the frequency is 1 with probability $u$ and 0 otherwise, so its expectation is $u$, which must equal the starting frequency $x$ (Ewens 2004, section 1.4; the model is due to Fisher and to Wright 1931).

**Code.** `fisher_next` in `src/fisher.c` draws the next generation copy by copy, `fisher_transition` evaluates $P_{ij}$, `fisher_run` follows one population to loss or fixation and `fisher_fixation_probability` evaluates $u$.

**Tests.** `test_fisher_new_allele_fixes_with_probability_1_over_2n` ($2N = 20, 50, 100$, 400 000 populations each: the share of fixations is within 4 standard errors of $1/(2N)$), `test_fisher_fixation_probability_is_the_frequency` ($2N = 30$, $x = 0.2, 0.5, 0.8$, 20 000 populations: within 4 standard errors of $x$) and `test_fisher_transition_matrix_gives_the_same` (no random numbers: for $2N = 10$, 500 applications of $P$ give $u = i/2N$ within $1 \times 10^{-10}$).

## S11 — Heterozygosity is lost at the rate $1/(2N)$

**Statement.** The expected heterozygosity $H = 2x(1 - x)$, the chance that two random copies differ, falls by the same factor every generation:

$$\mathbb{E}[H_t] = H_0 \left(1 - \frac{1}{2N}\right)^t .$$

![Decay of heterozygosity](figures/fisher-heterozygosity.svg)

*Figure: mean heterozygosity of 50 000 simulated populations (dots) and the formula (lines) for $2N = 20$, $40$ and $100$ from $x = 0.5$.*

**Assumptions and where they break.** As in S10. The statement is about the mean over many populations; in one population $H$ jumps about and is exactly zero after loss or fixation.

**Derivation.** Two copies drawn in generation $t + 1$ have the same parent copy with probability $1/(2N)$ and are then identical; otherwise they differ with the probability $H_t$. Hence $\mathbb{E}[H_{t+1}] = (1 - 1/(2N))\,H_t$ (Ewens 2004, section 1.4).

**Code.** `fisher_heterozygosity` in `src/fisher.c` evaluates the formula; `fisher_next` supplies the simulated generations.

**Tests.** `test_fisher_heterozygosity_decays`: $2N = 40$ from $x = 0.5$, 50 000 populations: at $t = 10, 20, 40, 80$ the mean $H$ is within 4 standard errors of the formula.

## S12 — A fixation takes about $4N$ generations

**Statement.** Among the populations in which the allele is fixed, the mean time to fixation from frequency $x$ is, for large $N$,

$$\bar t_1(x) = -4N\,\frac{(1 - x)\ln(1 - x)}{x} ,$$

which tends to $4N$ generations for a new mutation ($x \to 0$).

![Fixation time of a new allele](figures/fisher-fixation-time.svg)

*Figure: mean fixation time of the single new copies that were fixed in the simulations of S10 (dots) against $\bar t_1$ at $x = 1/(2N)$ (line).*

**Assumptions and where they break.** As in S10, and $N$ large: the formula is that of the diffusion approximation, which treats the frequency as continuous. Its relative error is of order $1/(2N)$.

**Derivation.** For large $N$ the frequency diffuses with variance $x(1 - x)/(2N)$ per generation and no drift. The mean time to absorption at 1, conditioned on it, solves $\frac{x(1 - x)}{4N}\,(u\,\bar t_1)'' = -u$ with $u = x$, bounded at 0 and zero at 1, which gives the formula (Kimura and Ohta 1969).

**Code.** `fisher_fixation_time` in `src/fisher.c` evaluates $\bar t_1$; `fisher_run` counts the generations.

**Tests.** `test_fisher_fixation_takes_4n_generations`: $2N = 100$, one copy, 400 000 populations (about 4000 fixations): the mean time is within 5 % of $\bar t_1(0.01) = 199.0$.

## References

- S. Wright, "Evolution in Mendelian populations", *Genetics* 16 (1931) 97–159.
- M. Kimura and T. Ohta, "The average number of generations until fixation of a mutant gene in a finite population", *Genetics* 61 (1969) 763–771.
- W. J. Ewens, *Mathematical Population Genetics I: Theoretical Introduction*, 2nd ed., Springer, 2004.
