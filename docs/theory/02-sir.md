# 2. The SIR epidemic

A closed, well-mixed population is split into the fractions $s$ (susceptible), $i$ (infectious) and $r$ (removed: recovered and immune, or dead). Time is measured in units of the mean infectious period, so $\gamma = 1$ in every run. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S05 — The model and its first integral

**Statement.** The fractions obey

$$\frac{\mathrm{d}s}{\mathrm{d}t} = -\beta s i, \qquad \frac{\mathrm{d}i}{\mathrm{d}t} = \beta s i - \gamma i, \qquad \frac{\mathrm{d}r}{\mathrm{d}t} = \gamma i ,$$

with the transmission rate $\beta$ and the removal rate $\gamma$. Both $s + i + r$ and, with $R_0 = \beta/\gamma$,

$$C = s + i - \frac{\ln s}{R_0}$$

are constant along every solution.

![Susceptible, infectious and removed fractions](figures/sir-timeseries.svg)

*Figure: an epidemic with $R_0 = 3$ started by one infectious person in a million. It ends with a susceptible fraction left over: the infection dies out for lack of susceptibles to infect, not because there are none.*

**Assumptions and where they break.** Everyone meets everyone at the same rate, there are no births, deaths or loss of immunity, and the infectious period is exponentially distributed. The population is large enough for fractions to be continuous: with a handful of cases, chance decides whether an outbreak starts, and the equations do not describe that.

**Derivation.** The three right-hand sides add to zero. Dividing the second equation by the first gives $\mathrm{d}i/\mathrm{d}s = -1 + 1/(R_0 s)$, which integrates to $i = -s + \ln(s)/R_0 + C$ (Kermack and McKendrick 1927, constant rates; Hethcote 2000, section 2.2).

**Code.** `sir_derivative` in `src/sir.c` evaluates the right-hand side, `sir_step` takes one Runge–Kutta step (`ode_rk4`), `sir_invariant` evaluates $C$ and `sir_run` follows an epidemic and records the largest change of both constants.

**Tests.** `test_sir_first_integral_is_constant`: for $R_0 = 3$, from the first case to the last, $s + i + r$ changes by at most $1 \times 10^{-12}$ (rounding) and $C$ by at most $1 \times 10^{-9}$ (integration error).

## S06 — The threshold $R_0 = 1$ and the peak

**Statement.** The infectious fraction grows at the start if and only if $R_0 s_0 > 1$; in a fully susceptible population the threshold is $R_0 = 1$. Above it $i$ rises to

$$i_{\max} = s_0 + i_0 - \frac{1 + \ln(R_0 s_0)}{R_0} ,$$

reached when $s = 1/R_0$, and then falls to zero; below it $i$ only falls.

![Orbits in the s, i plane](figures/sir-phase.svg)

*Figure: orbits in the $(s, i)$ plane for $R_0 = 0.8$, $1.5$, $3$ and $5$ from $s = 0.95$, $i = 0.05$ (lines, time runs to the left) and the predicted peaks at $s = 1/R_0$ (dots).*

**Assumptions and where they break.** As in S05. The threshold concerns the average course; $R_0 > 1$ does not guarantee a large outbreak from a single case.

**Derivation.** $\mathrm{d}i/\mathrm{d}t = \gamma i\,(R_0 s - 1)$ has the sign of $R_0 s - 1$, and $s$ never increases. The maximum is where $s = 1/R_0$; putting that into the constant $C$ of S05 gives $i_{\max}$.

**Code.** `sir_r0` and `sir_peak` in `src/sir.c`; `sir_run` records the largest $i$.

**Tests.** `test_sir_threshold_is_at_r0_one` (bisecting on whether the simulated $i$ has grown after one infectious period, from $s_0 = 1 - 10^{-6}$ and $s_0 = 0.4$, finds $R_0 s_0 = 1$ within $1 \times 10^{-5}$) and `test_sir_peak` (below the threshold the largest $i$ is $i_0$ exactly; at $R_0 = 1.5, 3, 8$ the simulated peak equals $i_{\max}$ within a relative $1 \times 10^{-5}$).

## S07 — The final size

**Statement.** The susceptible fraction left at the end, $s_\infty$, is the root below $1/R_0$ of

$$\ln \frac{s_0}{s_\infty} = R_0\,(s_0 + i_0 - s_\infty) .$$

For $s_0 \to 1$, $i_0 \to 0$ the infected fraction $z = 1 - s_\infty$ solves $z = 1 - e^{-R_0 z}$, which has a positive root only for $R_0 > 1$.

![Final size against R0](figures/sir-final-size.svg)

*Figure: the fraction ever infected at the end of the simulated epidemic (dots) and the solution of the final-size equation (line). It leaves zero at $R_0 = 1$ and approaches, but never reaches, one.*

**Assumptions and where they break.** As in S05. The equation itself holds for any distribution of the infectious period, but not for a population that mixes unevenly.

**Derivation.** $C$ has the same value at the start and at the end, where $i = 0$: $s_0 + i_0 - \ln(s_0)/R_0 = s_\infty - \ln(s_\infty)/R_0$. As a function of $s_\infty$ the difference of the two sides has one root on each side of $s = 1/R_0$; since $i$ can only die out while $R_0 s < 1$, the lower root is the one reached.

**Code.** `sir_final_susceptible` in `src/sir.c` solves the equation by bisection; `sir_run` integrates until $i$ is below a cutoff and returns the $s$ left.

**Tests.** `test_sir_final_size`: for $R_0 = 0.8, 0.95, 1.05, 1.5, 2, 3, 5$ the simulated $s_\infty$ equals the root found independently by fixed-point iteration within a relative $1 \times 10^{-8}$.

## References

- W. O. Kermack and A. G. McKendrick, "A contribution to the mathematical theory of epidemics", *Proceedings of the Royal Society A* 115 (1927) 700–721.
- H. W. Hethcote, "The mathematics of infectious diseases", *SIAM Review* 42 (2000) 599–653.
