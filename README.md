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

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (under a second)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Biology: the SIR epidemic, logistic growth, the Hodgkin–Huxley neuron, FitzHugh–Nagumo waves, Gray–Scott patterns, genetic drift, flocking and enzyme kinetics.

## License

MIT, see [LICENSE](LICENSE).
