# 3. Logistic growth

A population $N$ grows in a habitat that can support $K$ individuals. Runs use $r = 0.7$ per unit time and $K = 250$. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S08 — The model and its solution

**Statement.** The population obeys

$$\frac{\mathrm{d}N}{\mathrm{d}t} = r N \left(1 - \frac{N}{K}\right) ,$$

with the growth rate $r > 0$ and the carrying capacity $K > 0$. From $N(0) = N_0 > 0$ its solution is

$$N(t) = \frac{K}{1 + \left(\dfrac{K}{N_0} - 1\right) e^{-r t}} .$$

$N = 0$ is an unstable equilibrium (a small population grows as $e^{rt}$) and $N = K$ a stable one (a small deviation decays as $e^{-rt}$), so every positive population tends to $K$.

![Population against time](figures/logistic-curves.svg)

*Figure: integrated populations (dots) and the analytic solution (lines) from $N_0 = 0.004K$, $0.2K$ and $1.5K$.*

![Error of the integration against the step](figures/logistic-convergence.svg)

*Figure: $\log_{10}$ of the relative error at $t = 5$ against $\log_{10}\Delta t$ (dots) and a line of slope 4 through the smallest step.*

**Assumptions and where they break.** The growth rate per head falls linearly with the present population, without delay; there is no age structure, no chance and no migration. With a delay between crowding and its effect the population can overshoot $K$ and oscillate, and in discrete generations it can be chaotic; neither happens here.

**Derivation.** With $u = K/N - 1$ the equation becomes $\dot u = -(K/N^2)\dot N = -r u$, so $u = u_0 e^{-rt}$, which gives $N(t)$. The derivative of the right-hand side is $r(1 - 2N/K)$: $+r$ at $N = 0$ and $-r$ at $N = K$. The equation is due to Verhulst (1838); see Murray (2002), section 1.1.

**Code.** `logistic_rate` in `src/logistic.c` evaluates the right-hand side, `logistic_step` takes one Runge–Kutta step (`ode_rk4`) and `logistic_solution` evaluates the solution.

**Tests.** `test_logistic_curve_matches_the_solution` (from $N_0/K = 0.004, 0.2, 0.9, 3$, at each of 2000 steps the integrated $N$ is within a relative $1 \times 10^{-8}$ of the solution, written in the test in its tanh form), `test_logistic_error_falls_as_dt_to_the_fourth` (observed order within 5 % of 4) and `test_logistic_equilibria` (the rate is exactly zero at $0$ and $K$; next to them the deviation grows and decays at the rates $r$ and $-r$ within a relative $1 \times 10^{-5}$).

## S09 — The fastest growth

**Statement.** A population that starts below $K/2$ grows fastest when it passes $K/2$, at the rate $rK/4$, at the time

$$t^* = \frac{1}{r} \ln\left(\frac{K}{N_0} - 1\right) .$$

![Growth rate against population](figures/logistic-rate.svg)

*Figure: $\mathrm{d}N/\mathrm{d}t$ along the integrated growth from $N_0 = 0.004K$ against $N$ (line) and the predicted maximum $(K/2, rK/4)$ (dot).*

**Assumptions and where they break.** As in S08. This is the basis of the "maximum sustainable yield": harvesting at most $rK/4$ leaves an equilibrium. A growth law that is not symmetric about $K/2$ moves the maximum.

**Derivation.** $rN(1 - N/K)$ is a downward parabola in $N$ with its vertex at $N = K/2$ and the value $rK/4$ there. $N(t^*) = K/2$ requires $(K/N_0 - 1)e^{-rt^*} = 1$.

**Code.** `logistic_inflection_time` in `src/logistic.c` evaluates $t^*$; `logistic_inflection` integrates the growth and finds the largest $\mathrm{d}N/\mathrm{d}t$, placed between the samples by a parabola.

**Tests.** `test_logistic_inflection`: from $N_0/K = 0.004$ and $0.2$ the measured time, population and rate are within a relative $1 \times 10^{-5}$ of $t^*$, $K/2$ and $rK/4$.

## References

- P. F. Verhulst, "Notice sur la loi que la population suit dans son accroissement", *Correspondance mathématique et physique* 10 (1838) 113–121.
- J. D. Murray, *Mathematical Biology I: An Introduction*, 3rd ed., Springer, 2002, section 1.1.
