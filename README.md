# living-pattern

Biology in C11: predators and prey, epidemics, neurons and Turing patterns, each checked against theory.

Plain C11 with only `libm`. Every model is checked against theory: each law or equation the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it.

## Models

### Lotka–Volterra predator–prey

Prey $x$ and predators $y$ with $\dot x = \alpha x - \beta x y$ and $\dot y = \delta x y - \gamma y$, integrated with the classical Runge–Kutta method and compared with the conserved quantity, the small-oscillation period and the time averages ([src/lotka.c](src/lotka.c), theory in [docs/theory/01-lotka-volterra.md](docs/theory/01-lotka-volterra.md)).

![Closed orbits in the phase plane](docs/theory/figures/phase.svg)

![Period against amplitude](docs/theory/figures/period.svg)

What `make test` compares with theory (measured on the current code, $\alpha = 2/3$, $\beta = 4/3$, $\gamma = \delta = 1$, $\Delta t = 0.002$):

| Check | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Conserved quantity $V = \delta x - \gamma \ln x + \beta y - \alpha \ln y$, start $(2, 0.5)$, 20 periods | largest drift $1.6 \times 10^{-12}$ of $V(0) - V^*$ | constant | — | $1 \times 10^{-6}$ |
| Period at amplitude 0.001 | 7.695299783 | $T_0 = 2\pi/\sqrt{\alpha\gamma} = 7.695298981$ | $1.0 \times 10^{-7}$ | $1 \times 10^{-5}$ |
| $(T(0.02) - T_0)/(T(0.01) - T_0)$ | 4.0134 | 4 (amplitude squared) | 0.34 % | 2 % |
| Mean prey and predator over 3 periods, start $(3, 0.5)$ | 1.000000000000 / 0.500000000000 | $\gamma/\delta = 1$, $\alpha/\beta = 0.5$ | $2.6 \times 10^{-13}$ | $1 \times 10^{-8}$ |
| Observed order of the Runge–Kutta error | 4.006 | 4 | 0.14 % | 2.5 % |

The orbits are closed because $V$ is conserved; small orbits oscillate with the period $T_0$, and larger ones take longer because they linger near the axes where the populations are small.

### SIR epidemic

Susceptible, infectious and removed fractions with $\dot s = -\beta s i$, $\dot i = \beta s i - \gamma i$, $\dot r = \gamma i$, followed from one case in a million to the end of the epidemic and compared with the threshold $R_0 = \beta/\gamma = 1$, the peak and the final-size equation ([src/sir.c](src/sir.c), theory in [docs/theory/02-sir.md](docs/theory/02-sir.md)).

![Fraction ever infected against R0](docs/theory/figures/sir-final-size.svg)

| Check ($\gamma = 1$, $\Delta t = 0.002$, $i_0 = 10^{-6}$) | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| $R_0 s_0$ at which $i$ starts to grow, $s_0 = 1 - 10^{-6}$ / $0.4$ | 1.00000050 / 1.00000125 | 1 | $\le 1.3 \times 10^{-6}$ | $1 \times 10^{-5}$ |
| Peak of $i$, $R_0 = 3$ | 0.300462904 | $1 - (1 + \ln R_0 s_0)/R_0 = 0.300462904$ | $1.5 \times 10^{-10}$ | $1 \times 10^{-5}$ |
| Fraction ever infected, $R_0 = 2$ | 0.796812472 | final-size equation 0.796812472 | $4.2 \times 10^{-14}$ in $s_\infty$ | $1 \times 10^{-8}$ |
| Change of $s + i - \ln(s)/R_0$ over an epidemic, $R_0 = 3$ | $3.9 \times 10^{-14}$ | constant | — | $1 \times 10^{-9}$ |

### Logistic growth

One population with $\dot N = rN(1 - N/K)$, integrated and compared with the analytic solution and with the fastest growth at $N = K/2$ ([src/logistic.c](src/logistic.c), theory in [docs/theory/03-logistic.md](docs/theory/03-logistic.md)).

![Integrated populations on the analytic curves](docs/theory/figures/logistic-curves.svg)

| Check ($r = 0.7$, $K = 250$, $\Delta t = 0.01$) | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Curve for $0 < t \le 20$, $N_0/K = 0.004, 0.2, 0.9, 3$, largest relative difference | $5.1 \times 10^{-10}$ | $K/(1 + (K/N_0 - 1)e^{-rt})$ | — | $1 \times 10^{-8}$ |
| Time of fastest growth, $N_0 = 0.004K$ | 7.882075552 | $\ln(K/N_0 - 1)/r = 7.882075566$ | $1.8 \times 10^{-9}$ | $1 \times 10^{-5}$ |
| Fastest growth rate, $N_0 = 0.004K$ | 43.749999999 | $rK/4 = 43.75$ | $1.2 \times 10^{-11}$ | $1 \times 10^{-5}$ |

### Wright–Fisher genetic drift

A neutral allele among $2N$ gene copies; every copy of the next generation picks its parent at random. The share of populations in which a new allele takes over is compared with $1/(2N)$ ([src/fisher.c](src/fisher.c), theory in [docs/theory/04-wright-fisher.md](docs/theory/04-wright-fisher.md)).

![Fixation probability of a new allele against 2N](docs/theory/figures/fisher-fixation.svg)

| Check (fixed seeds; s.e. = standard error) | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Share of new alleles fixed, 400 000 populations, $2N = 20$ | 0.050142 | $1/(2N) = 0.05$ | 0.41 s.e. | 4 s.e. |
| $2N = 50$ | 0.019922 | 0.02 | 0.35 s.e. | 4 s.e. |
| $2N = 100$ | 0.009857 | 0.01 | 0.91 s.e. | 4 s.e. |
| The same from the transition matrix, $2N = 10$, no random numbers | largest difference $3.0 \times 10^{-15}$ | $i/2N$ | — | $1 \times 10^{-10}$ |
| Mean heterozygosity after 40 generations, $2N = 40$, 50 000 populations | 0.183093 | $H_0(1 - 1/2N)^{40} = 0.181616$ | 1.65 s.e. | 4 s.e. |
| Mean time of the fixations, $2N = 100$ | 195.2 generations | diffusion limit, about $4N$: 199.0 | 1.9 % | 5 % |

### Hodgkin–Huxley neuron

The four-variable membrane of the squid giant axon with the constants of the 1952 paper, compared with the solutions Hodgkin and Huxley computed by hand calculator ([src/hodgkin.c](src/hodgkin.c), theory in [docs/theory/05-hodgkin-huxley.md](docs/theory/05-hodgkin-huxley.md)).

![Responses to 6, 7, 15 and 90 mV](docs/theory/figures/hh-threshold.svg)

![A second shock during recovery](docs/theory/figures/hh-refractory.svg)

| Check (6.3 °C, $\Delta t = 0.005$ ms) | Measured | 1952 paper | Difference | Tolerance |
|---|---|---|---|---|
| Threshold for a sudden depolarisation | 6.502 mV | 6 mV fails, 7 mV fires (Fig. 12) | — | between the two |
| Spike height after 7 / 15 / 90 / 100 mV | 102.13 / 105.41 / 108.54 / 108.75 mV | 102.1 / 105.4 / 108.5 / 108.8 mV (Table 4) | $\le 0.05$ % | 2 % |
| Undershoot; rise from 20 mV; fall to rest, after 15 mV | 11.18 mV; 0.593 ms; 2.207 ms | 11.2 mV; 0.59 ms; 2.21 ms (Table 4) | $\le 0.5$ % | 5 % |
| 90 mV shock 5 ms after the first | no second spike | none (Fig. 20) | — | — |
| Its height at 6 / 8 ms | 77.0 / 97.9 mV | 74 / 98 mV (read off Fig. 20) | 3.0 / 0.1 mV | 5 mV |

### FitzHugh–Nagumo excitable medium

A two-variable reduction of the neuron, $\dot v = v - v^3/3 - w + I$ and $\dot w = \varepsilon(v + a - bw)$, alone and in a sheet where $v$ diffuses. Compared with the crossing of the nullclines, the excitability threshold for slow recovery and the exact front speed ([src/nagumo.c](src/nagumo.c), theory in [docs/theory/06-fitzhugh-nagumo.md](docs/theory/06-fitzhugh-nagumo.md)).

![A broken wave curls into a spiral](docs/theory/figures/fhn-spiral.svg)

| Check ($a = 0.7$, $b = 0.8$, $I = 0$) | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Rest state $v^*$ after 1000 time units | −1.199408035 | Cardano's formula −1.199408035 | $1.8 \times 10^{-14}$ | $1 \times 10^{-9}$ |
| Threshold in $v$, $\varepsilon = 0.001$ | −0.783533 | middle branch −0.786321 | 0.35 % | 1 % |
| Its slope in $\varepsilon$ from there / between $\varepsilon = 0.001$ and $0.002$ | 2.788 / 2.702 | $(v_2 - v^*)/(1 - v_2^2)^2 = 2.835$ | 1.7 % / 4.7 % | 5 % |
| Front speed, $D = 1$ | 0.96234 | $\sqrt{D/6}\,(v^* - 2v_2 + v_3) = 0.96304$ | 0.07 % | 1 % |
| Excited share at $t = 400$, $b = 0.5$: whole / broken wave | 0 / 0.264 | the wave leaves / a spiral lasts | — | 0 / above 0.05 |

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (about 6 s)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Biology: Gray–Scott patterns, flocking and enzyme kinetics.

## License

MIT, see [LICENSE](LICENSE).
