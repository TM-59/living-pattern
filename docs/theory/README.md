# Theory handbook

Why the program is correct, from the repository alone: every law, theorem and numerical rule the code relies on, each stated in Markdown **with a figure**, the place in the code that implements it, and the test that checks it against theory within a stated tolerance.

- Units: populations and time are pure numbers unless a page says otherwise (a population is a density in arbitrary units or a fraction, time is in arbitrary units such as years); rates are per unit time.
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Lotka–Volterra predator–prey](01-lotka-volterra.md) — the model, its equilibria and the integrator, the conserved quantity, the small-oscillation period, the time averages
2. [The SIR epidemic](02-sir.md) — the model and its first integral, the threshold $R_0 = 1$ and the peak, the final size
3. [Logistic growth](03-logistic.md) — the model and its solution, the fastest growth
4. [Wright–Fisher genetic drift](04-wright-fisher.md) — the fixation probability, the loss of heterozygosity, the fixation time
5. [The Hodgkin–Huxley neuron](05-hodgkin-huxley.md) — the membrane equations and the state of rest, the action potential and its threshold, the refractory period
6. [The FitzHugh–Nagumo excitable medium](06-fitzhugh-nagumo.md) — the nullclines and the rest state, the excitability threshold, fronts and spirals

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 model, equilibria, Runge-Kutta integration"] --> S02["S02 conserved quantity V(x, y)"]
    S01 --> S03["S03 small-oscillation period 2 pi / sqrt(alpha gamma)"]
    S02 --> S03
    S02 --> S04["S04 time averages equal the equilibrium"]
    S05["S05 SIR model, first integral"] --> S06["S06 threshold R0 = 1, peak"]
    S05 --> S07["S07 final size"]
    S06 --> S07
    S08["S08 logistic growth and its solution"] --> S09["S09 fastest growth at K / 2"]
    S10["S10 Wright-Fisher drift, fixation probability"] --> S11["S11 loss of heterozygosity"]
    S10 --> S12["S12 fixation takes about 4N generations"]
    S13["S13 Hodgkin-Huxley membrane, rest"] --> S14["S14 action potential, threshold"]
    S14 --> S15["S15 refractory period"]
    S13 -. "two-variable reduction" .-> S16["S16 FitzHugh-Nagumo nullclines, rest"]
    S16 --> S17["S17 excitability threshold"]
    S17 --> S18["S18 front speed, spiral waves"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | $\dot x = \alpha x - \beta x y$, $\dot y = \delta x y - \gamma y$ has the equilibria $(0, 0)$ and $(\gamma/\delta, \alpha/\beta)$; the classical Runge–Kutta method integrates it with global error $O(\Delta t^4)$ | [1](01-lotka-volterra.md) | `figures/phase.svg`, `figures/convergence.svg` | `src/lotka.c#lotka_derivative`, `src/lotka.c#lotka_step`, `src/lotka.c#lotka_equilibrium` | `tests/test_lotka.c#test_equilibrium_is_a_fixed_point`, `tests/test_lotka.c#test_rk4_error_falls_as_dt_to_the_fourth` |
| S02 | $V = \delta x - \gamma \ln x + \beta y - \alpha \ln y$ is constant along every orbit, so the orbits are closed | [1](01-lotka-volterra.md) | `figures/invariant.svg` | `src/lotka.c#lotka_invariant`, `src/lotka.c#lotka_measure` | `tests/test_lotka.c#test_invariant_is_conserved` |
| S03 | Small oscillations about the coexistence equilibrium have the period $T_0 = 2\pi/\sqrt{\alpha\gamma}$; the period grows with the amplitude, by an amount proportional to its square for small amplitudes | [1](01-lotka-volterra.md) | `figures/period.svg` | `src/lotka.c#lotka_small_period`, `src/lotka.c#lotka_measure` | `tests/test_lotka.c#test_small_oscillation_period`, `tests/test_lotka.c#test_period_grows_with_amplitude` |
| S04 | Over one period the mean prey and predator populations equal the equilibrium values $\gamma/\delta$ and $\alpha/\beta$, whatever the amplitude | [1](01-lotka-volterra.md) | `figures/timeseries.svg` | `src/lotka.c#lotka_measure` | `tests/test_lotka.c#test_time_averages_equal_equilibrium` |
| S05 | $\dot s = -\beta s i$, $\dot i = \beta s i - \gamma i$, $\dot r = \gamma i$ keeps $s + i + r$ and $s + i - \ln(s)/R_0$ constant | [2](02-sir.md) | `figures/sir-timeseries.svg` | `src/sir.c#sir_derivative`, `src/sir.c#sir_step`, `src/sir.c#sir_invariant`, `src/sir.c#sir_run` | `tests/test_sir.c#test_sir_first_integral_is_constant` |
| S06 | An epidemic grows if and only if $R_0 s_0 > 1$ ($R_0 = \beta/\gamma$); its peak is $s_0 + i_0 - (1 + \ln R_0 s_0)/R_0$ | [2](02-sir.md) | `figures/sir-phase.svg` | `src/sir.c#sir_r0`, `src/sir.c#sir_peak`, `src/sir.c#sir_run` | `tests/test_sir.c#test_sir_threshold_is_at_r0_one`, `tests/test_sir.c#test_sir_peak` |
| S07 | The susceptible fraction left at the end solves $\ln(s_0/s_\infty) = R_0 (s_0 + i_0 - s_\infty)$ | [2](02-sir.md) | `figures/sir-final-size.svg` | `src/sir.c#sir_final_susceptible`, `src/sir.c#sir_run` | `tests/test_sir.c#test_sir_final_size` |
| S08 | $\dot N = rN(1 - N/K)$ has the solution $K/(1 + (K/N_0 - 1)e^{-rt})$; $0$ is unstable and $K$ stable | [3](03-logistic.md) | `figures/logistic-curves.svg`, `figures/logistic-convergence.svg` | `src/logistic.c#logistic_rate`, `src/logistic.c#logistic_step`, `src/logistic.c#logistic_solution` | `tests/test_logistic.c#test_logistic_curve_matches_the_solution`, `tests/test_logistic.c#test_logistic_error_falls_as_dt_to_the_fourth`, `tests/test_logistic.c#test_logistic_equilibria` |
| S09 | Growth is fastest at $N = K/2$, at the rate $rK/4$, at $t^* = \ln(K/N_0 - 1)/r$ | [3](03-logistic.md) | `figures/logistic-rate.svg` | `src/logistic.c#logistic_inflection_time`, `src/logistic.c#logistic_inflection` | `tests/test_logistic.c#test_logistic_inflection` |
| S10 | A neutral allele at frequency $x$ is fixed with probability $x$; a new one with probability $1/(2N)$ | [4](04-wright-fisher.md) | `figures/fisher-trajectories.svg`, `figures/fisher-fixation.svg` | `src/fisher.c#fisher_next`, `src/fisher.c#fisher_transition`, `src/fisher.c#fisher_run`, `src/fisher.c#fisher_fixation_probability` | `tests/test_fisher.c#test_fisher_new_allele_fixes_with_probability_1_over_2n`, `tests/test_fisher.c#test_fisher_fixation_probability_is_the_frequency`, `tests/test_fisher.c#test_fisher_transition_matrix_gives_the_same` |
| S11 | The expected heterozygosity falls by the factor $1 - 1/(2N)$ per generation | [4](04-wright-fisher.md) | `figures/fisher-heterozygosity.svg` | `src/fisher.c#fisher_heterozygosity`, `src/fisher.c#fisher_next` | `tests/test_fisher.c#test_fisher_heterozygosity_decays` |
| S12 | The fixation of a new neutral allele takes about $4N$ generations | [4](04-wright-fisher.md) | `figures/fisher-fixation-time.svg` | `src/fisher.c#fisher_fixation_time`, `src/fisher.c#fisher_run` | `tests/test_fisher.c#test_fisher_fixation_takes_4n_generations` |
| S13 | The Hodgkin–Huxley membrane equations, at rest at $u = 0$ with each gate at $\alpha/(\alpha + \beta)$ | [5](05-hodgkin-huxley.md) | `figures/hh-gates.svg` | `src/hodgkin.c#hh_rates`, `src/hodgkin.c#hh_rest`, `src/hodgkin.c#hh_ionic_current`, `src/hodgkin.c#hh_derivative`, `src/hodgkin.c#hh_step` | `tests/test_hodgkin.c#test_hh_rest`, `tests/test_hodgkin.c#test_hh_error_falls_as_dt_to_the_fourth` |
| S14 | A sudden depolarisation of 6 mV dies away, one of 7 mV fires an all-or-none action potential with the heights and durations of the 1952 paper | [5](05-hodgkin-huxley.md) | `figures/hh-threshold.svg`, `figures/hh-all-or-none.svg` | `src/hodgkin.c#hh_action_potential`, `src/hodgkin.c#hh_threshold` | `tests/test_hodgkin.c#test_hh_threshold_is_between_6_and_7_mv`, `tests/test_hodgkin.c#test_hh_spike_matches_table_4` |
| S15 | 5 ms after a spike's stimulus a 90 mV shock does not fire (absolute refractory period); at 6 and 8 ms it gives smaller spikes (relative) | [5](05-hodgkin-huxley.md) | `figures/hh-refractory.svg`, `figures/hh-recovery.svg` | `src/hodgkin.c#hh_second_response` | `tests/test_hodgkin.c#test_hh_refractory_period` |
| S16 | The nullclines $w = v - v^3/3 + I$ and $w = (v + a)/b$ cross once for $0 < b < 1$, at the rest state given by Cardano's formula | [6](06-fitzhugh-nagumo.md) | `figures/fhn-phase.svg` | `src/nagumo.c#fhn_derivative`, `src/nagumo.c#fhn_step`, `src/nagumo.c#fhn_rest` | `tests/test_nagumo.c#test_fhn_rest_is_the_nullcline_crossing` |
| S17 | The excitability threshold is the middle branch $v_2$ of the cubic for $\varepsilon \to 0$, plus $\varepsilon(v_2 - v^*)/(1 - v_2^2)^2$ | [6](06-fitzhugh-nagumo.md) | `figures/fhn-threshold.svg`, `figures/fhn-excursion.svg` | `src/nagumo.c#fhn_branches`, `src/nagumo.c#fhn_excursion`, `src/nagumo.c#fhn_threshold` | `tests/test_nagumo.c#test_fhn_is_excitable`, `tests/test_nagumo.c#test_fhn_threshold_tends_to_the_middle_branch` |
| S18 | A front enters the resting medium at $\sqrt{D/6}\,(v^* - 2v_2 + v_3)$; a wave with a free end becomes a lasting spiral when the medium is excitable enough | [6](06-fitzhugh-nagumo.md) | `figures/fhn-front.svg`, `figures/fhn-spiral.svg` | `src/nagumo.c#fhn_front_speed`, `src/nagumo.c#fhn_medium_step`, `src/nagumo.c#fhn_medium_wave`, `src/nagumo.c#fhn_medium_excited` | `tests/test_nagumo.c#test_fhn_front_speed`, `tests/test_nagumo.c#test_fhn_broken_wave_becomes_a_lasting_spiral` |

## Checks and tolerances

### Lotka–Volterra

All runs use $\alpha = 2/3$, $\beta = 4/3$, $\gamma = 1$, $\delta = 1$ (equilibrium $(1, 0.5)$, $T_0 = 7.695299$) and the step $\Delta t = 0.002$ unless stated. An orbit of amplitude $\varepsilon$ starts at $x = x^* e^{\varepsilon}$, $y = y^*$.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_equilibrium_is_a_fixed_point` | start at $(\gamma/\delta, \alpha/\beta)$, 10 000 steps of $\Delta t = 0.01$: largest relative move; the derivative there | $1 \times 10^{-12}$; exactly 0 |
| `test_rk4_error_falls_as_dt_to_the_fourth` | start at $(2, 0.5)$: observed order $\log_2(\varepsilon_{\Delta t}/\varepsilon_{\Delta t/2})$ of the error at $t = 10$ for $\Delta t = 0.1, 0.05$ against a run with $\Delta t = 0.001$ | within 2.5 % of 4 |
| `test_invariant_is_conserved` | $\varepsilon = \ln 2$ (start at $(2, 0.5)$), 20 periods: largest $\lvert V(t) - V(0) \rvert$ divided by $V(0) - V^*$, with $V^*$ the value at the equilibrium | $1 \times 10^{-6}$ |
| `test_small_oscillation_period` | $\varepsilon = 0.001$, 5 periods: measured period against $T_0$ | $1 \times 10^{-5}$ (relative) |
| `test_period_grows_with_amplitude` | ratio $(T(2\varepsilon) - T_0)/(T(\varepsilon) - T_0)$ for $\varepsilon = 0.01$; $T$ at $\varepsilon = 0.25, 0.5, 1, 1.5$ | within 2 % of 4; strictly increasing |
| `test_time_averages_equal_equilibrium` | $\varepsilon = \ln 3$ (start at $(3, 0.5)$), 3 periods: mean $x$ and mean $y$ against $\gamma/\delta$ and $\alpha/\beta$ | $1 \times 10^{-8}$ (relative) |

### SIR epidemic

All runs use $\gamma = 1$, $\Delta t = 0.002$, $i_0 = 10^{-6}$ and stop when $i < 10^{-14}$.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_sir_first_integral_is_constant` | $R_0 = 3$: largest change of $s + i + r$ and of $C$ | $1 \times 10^{-12}$; $1 \times 10^{-9}$ | rounding over some 20 000 steps; the Runge–Kutta error, about $\Delta t^4 \approx 10^{-11}$ times a constant |
| `test_sir_threshold_is_at_r0_one` | the $R_0 s_0$ at which the simulated $i$ starts to grow, for $s_0 = 1 - 10^{-6}$ and $0.4$, against 1 | $1 \times 10^{-5}$ | growth is judged after one infectious period, in which $s$ falls by about $i_0 = 10^{-6}$ |
| `test_sir_peak` | $R_0 = 0.9$: largest $i$ against $i_0$; $R_0 = 1.5, 3, 8$: against $i_{\max}$ | exact; $1 \times 10^{-5}$ (relative) | the peak is placed inside a step to $O(\Delta t^3)$ |
| `test_sir_final_size` | $R_0 = 0.8, 0.95, 1.05, 1.5, 2, 3, 5$: simulated $s_\infty$ against the root of the final-size equation; the model's own root | $1 \times 10^{-8}$; $1 \times 10^{-12}$ (relative) | integration error plus the infections after the cutoff, at most $10^{-14} R_0/(1 - R_0 s_\infty)$; rounding |

### Logistic growth

All runs use $r = 0.7$, $K = 250$ and $\Delta t = 0.01$ unless stated.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_logistic_curve_matches_the_solution` | $N_0/K = 0.004, 0.2, 0.9, 3$, $0 < t \le 20$: largest relative difference between the integrated $N$ and the solution; between the two forms of the solution | $1 \times 10^{-8}$; $1 \times 10^{-12}$ | the Runge–Kutta error is about $(r\Delta t)^4 \approx 2 \times 10^{-9}$ times a constant below one; rounding |
| `test_logistic_error_falls_as_dt_to_the_fourth` | $N_0 = 0.1K$: $\log_2$ of the ratio of the errors at $t = 5$ for $\Delta t = 0.2$ and $0.1$, against 4 | 5 % | the next term of the error is smaller by about $r\Delta t/2 = 0.07$, or 0.1 in the order |
| `test_logistic_equilibria` | the rate at $0$ and $K$; growth and decay rates $10^{-6}K$ away from them against $\pm r$ | exact; $1 \times 10^{-5}$ (relative) | the quadratic term is $10^{-6}$ of the linear one |
| `test_logistic_inflection` | $N_0/K = 0.004, 0.2$: time, population and rate of the fastest growth against $t^*$, $K/2$, $rK/4$ | $1 \times 10^{-5}$ (relative) | the parabola misplaces the maximum by $O(r^2\Delta t^3)$ |

### Wright–Fisher drift

Every run has a fixed seed, so a check gives the same result each time. Four standard errors were chosen before the first run: a correct program misses such a bound about once in 16 000 checks.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_fisher_new_allele_fixes_with_probability_1_over_2n` | $2N = 20, 50, 100$, one copy, 400 000 populations: share of fixations against $1/(2N)$ | 4 standard errors, $\sqrt{u(1 - u)/400\,000}$ each (0.7 %, 1.1 %, 1.6 % of $u$) | counting statistics of the fixations |
| `test_fisher_fixation_probability_is_the_frequency` | $2N = 30$, 6, 15 and 24 copies, 20 000 populations: share of fixations against $x$ | 4 standard errors | counting statistics |
| `test_fisher_transition_matrix_gives_the_same` | $2N = 10$: rows of $P$ add to 1; 500 applications of $P$ against $i/2N$ | $1 \times 10^{-12}$; $1 \times 10^{-10}$ | rounding; $0.9^{500} \approx 10^{-23}$ of the start is left |
| `test_fisher_heterozygosity_decays` | $2N = 40$, $x = 0.5$, 50 000 populations: mean $2x(1 - x)$ at $t = 10, 20, 40, 80$ | 4 standard errors (from the sample variance) | sampling error of the mean |
| `test_fisher_fixation_takes_4n_generations` | $2N = 100$, one copy, 400 000 populations: mean time of the fixations against $\bar t_1(1/2N)$ | 5 % | some 4000 fixations whose times scatter by about 54 % give 4 standard errors = 3.4 %, and the diffusion limit is off by $O(1/2N) = 1$ % |

### Hodgkin–Huxley neuron

All runs use the constants of the 1952 paper at 6.3 °C and $\Delta t = 0.005$ ms unless stated.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_hh_rest` | gates at rest against $\alpha/(\alpha + \beta)$; $\lvert u \rvert$ after 200 ms without stimulus | $1 \times 10^{-12}$ (relative); 0.05 mV | rounding; the paper's leak potential is rounded, and the rest shifts by the residual current over a resting conductance of some 0.7 mS/cm² |
| `test_hh_error_falls_as_dt_to_the_fourth` | $u$ 5 ms after a 15 mV shock: observed order for $\Delta t = 0.005, 0.0025$ against a run with $\Delta t = 0.0003125$ | within 5 % of 4 | the fastest rate is some 40 per ms, so the next term is about a tenth of the first |
| `test_hh_threshold_is_between_6_and_7_mv` | responses to 6 and 7 mV; the bisected threshold; the height just above it against that from 15 mV | no spike and a spike; between 6 and 7 mV; at least 90 % | Fig. 12 of the paper shows these two solutions |
| `test_hh_spike_matches_table_4` | heights after 7, 15, 90, 100 mV; undershoot, rise and fall after 15 mV | 2 %; 5 % | the table is a hand calculation given to three or four digits; durations depend on the choice of step more than heights do |
| `test_hh_refractory_period` | second shock of 90 mV at 5, 6, 8 ms: upstroke or not; peaks against 74 and 98 mV | exact; 5 mV | the heights are read off a printed figure with divisions of 10 mV |

### FitzHugh–Nagumo medium

All runs use $a = 0.7$, $b = 0.8$, $\varepsilon = 0.08$, $I = 0$ unless stated.

| Test | What is compared | Tolerance | Why this tolerance |
|---|---|---|---|
| `test_fhn_rest_is_the_nullcline_crossing` | $I = 0, 0.2, -0.3$: crossing against Cardano's formula; the state at $t = 1000$ from $(0.5, 0)$ | $1 \times 10^{-12}$; $1 \times 10^{-9}$ (relative) | rounding; the slowest decay is some 0.03 per unit time, so $e^{-30}$ is left |
| `test_fhn_is_excitable` | $v_2$ and $v_3$; starts at $v_2 - 0.01$ and $v_2 + 0.5$ | $1 \times 10^{-12}$ (relative); never above the start and above 1.5 | rounding; $\dot v < 0$ below $v_2$ and stays so as $w$ relaxes |
| `test_fhn_threshold_tends_to_the_middle_branch` | $\varepsilon = 0.001$: threshold against $v_2$; its slope from $v_2$, and between $\varepsilon = 0.001$ and $0.002$, against $(v_2 - v^*)/(1 - v_2^2)^2$ | 1 %; 5 % | the first-order term is 0.4 % of $v_2$; the next term is $O(\varepsilon)$ relative with a coefficient of order ten |
| `test_fhn_front_speed` | $\varepsilon = 0$, $D = 1$, $h = 0.1$, $\Delta t = 0.002$: speed between $t = 20$ and $40$ against $c$ | 1 % | the front is some 2 units wide, so the $O(h^2)$ and $O(\Delta t)$ errors are a few tenths of a percent |
| `test_fhn_broken_wave_becomes_a_lasting_spiral` | 200 × 200 cells, $h = 0.5$, $\Delta t = 0.05$: share of cells with $v > 0$ at $t = 400$ after a whole and a broken wave at $b = 0.5$, and a broken one at $b = 0.8$ | exactly 0; more than 5 %; exactly 0 | a whole wave needs under 200 time units to leave; a spiral fills the sheet with waves |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/ode.c#ode_rk4` | one classical Runge–Kutta step of any system $y' = f(y)$, shared by the models after the first |
| `src/nagumo.c#fhn_medium_init`, `src/nagumo.c#fhn_medium_free` | allocate a sheet at rest and release it |
| `src/rng.c#rng_uniform` | the SplitMix64 random number generator, uniform on $[0, 1)$ |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
