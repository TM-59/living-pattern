# 1. Lotka–Volterra predator–prey

A prey population $x$ and a predator population $y$ (densities, pure numbers) interact in a well-mixed habitat. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — The model, its equilibria and the integrator

**Statement.** The populations obey

$$\frac{\mathrm{d}x}{\mathrm{d}t} = \alpha x - \beta x y, \qquad \frac{\mathrm{d}y}{\mathrm{d}t} = \delta x y - \gamma y ,$$

with $\alpha$ the prey birth rate, $\beta$ the predation rate, $\delta$ the rate at which predation turns into predator births and $\gamma$ the predator death rate (all positive). The right-hand side vanishes at the extinction point $(0, 0)$ and at the coexistence equilibrium

$$x^* = \frac{\gamma}{\delta}, \qquad y^* = \frac{\alpha}{\beta} .$$

Linearised about $(x^*, y^*)$ the system has the eigenvalues $\pm i\sqrt{\alpha\gamma}$ (a centre); about $(0, 0)$ it has $\alpha$ and $-\gamma$ (a saddle). The program integrates the equations with the classical fourth-order Runge–Kutta method, whose global error at a fixed time falls as $\Delta t^4$.

![Orbits in the phase plane](figures/phase.svg)

*Figure: orbits of amplitude $\varepsilon = 0.25, 0.5, 1$ and $\ln 3$ (starting at $x = x^* e^{\varepsilon}$, $y = y^*$) around the coexistence equilibrium (dot) for $\alpha = 2/3$, $\beta = 4/3$, $\gamma = \delta = 1$. Every orbit closes on itself (S02).*

![Error of the integration against the step](figures/convergence.svg)

*Figure: $\log_{10}$ of the error at $t = 10$ against $\log_{10}\Delta t$ (dots) and a line of slope 4 through the smallest step.*

**Assumptions and where they break.** Prey grow exponentially without predators and predators die exponentially without prey; predation is proportional to encounters ($xy$); no age structure, no delay, no space, no noise. Real populations saturate (logistic prey growth, predator satiation), which turns the centre into a spiral or a limit cycle, and small populations go extinct by chance, which the continuous model cannot show.

**Derivation.** Setting both right-hand sides to zero gives $x(\alpha - \beta y) = 0$ and $y(\delta x - \gamma) = 0$, hence the two equilibria. The Jacobian at $(x^*, y^*)$ is $\begin{pmatrix} 0 & -\beta x^* \\ \delta y^* & 0 \end{pmatrix}$ with eigenvalues $\lambda^2 = -\beta\delta x^* y^* = -\alpha\gamma$. Linearisation alone cannot tell a centre from a weak spiral; S02 settles it. The Runge–Kutta method matches the Taylor series of the solution through the $\Delta t^4$ term, so the error per step is $O(\Delta t^5)$ and the error at a fixed time is $O(\Delta t^4)$: halving the step divides it by 16.

**Code.** `lotka_derivative` in `src/lotka.c` evaluates the right-hand side; `lotka_step` takes one Runge–Kutta step; `lotka_equilibrium` returns $(x^*, y^*)$.

**Tests.** `test_equilibrium_is_a_fixed_point` (the derivative vanishes at $(x^*, y^*)$ and 10 000 steps leave the state within a relative $1 \times 10^{-12}$) and `test_rk4_error_falls_as_dt_to_the_fourth` (the observed order at $t = 10$ for $\Delta t = 0.1$ and $0.05$ is within 2.5 % of 4).

## S02 — The conserved quantity

**Statement.** The function

$$V(x, y) = \delta x - \gamma \ln x + \beta y - \alpha \ln y$$

is constant along every solution with $x, y > 0$. It has its minimum $V^*$ at $(x^*, y^*)$ and grows without bound towards the axes, so its level sets are closed curves around the equilibrium: every orbit is periodic.

![Drift of the conserved quantity](figures/invariant.svg)

*Figure: $(V(t) - V(0))/(V(0) - V^*)$ along the orbit starting at $(2, 0.5)$ for 20 periods, for $\Delta t = 0.002$ and $\Delta t = 0.004$. The drift is the integration error; it is well below the tolerance $1 \times 10^{-6}$ and falls by about 16 when the step is halved.*

**Assumptions and where they break.** As in S01. Any change to the model (saturation, logistic growth, noise) destroys the conserved quantity; the numerical method does not conserve it exactly either, so it drifts slowly, by an amount set by $\Delta t^4$ and the length of the run.

**Derivation.** $\dfrac{\mathrm{d}V}{\mathrm{d}t} = \Big(\delta - \dfrac{\gamma}{x}\Big)\dot x + \Big(\beta - \dfrac{\alpha}{y}\Big)\dot y = (\delta x - \gamma)(\alpha - \beta y) + (\beta y - \alpha)(\delta x - \gamma) = 0 .$ Along each axis direction $V$ is a sum of convex functions $c\,s - c' \ln s$ with minima at $x^*$ and $y^*$.

**Code.** `lotka_invariant` in `src/lotka.c` evaluates $V$; `lotka_measure` integrates an orbit and records the largest $\lvert V(t) - V(0) \rvert$.

**Tests.** `test_invariant_is_conserved`: along the orbit starting at $(2, 0.5)$, for 20 periods, $\lvert V(t) - V(0) \rvert \le 1 \times 10^{-6}\,(V(0) - V^*)$.

## S03 — The small-oscillation period

**Statement.** Close to the equilibrium the populations oscillate with the period

$$T_0 = \frac{2\pi}{\sqrt{\alpha\gamma}} ,$$

which does not depend on $\beta$ or $\delta$. For an orbit of amplitude $\varepsilon$ (starting at $x = x^* e^{\varepsilon}$, $y = y^*$) the period is $T(\varepsilon) = T_0\,(1 + c\,\varepsilon^2 + O(\varepsilon^3))$ with $c > 0$, and it grows monotonically with the amplitude.

![Period against amplitude](figures/period.svg)

*Figure: period measured on the numerical orbits (dots) against the amplitude $\varepsilon$, and the small-oscillation period $T_0$ (line). The measured period approaches $T_0$ quadratically as $\varepsilon \to 0$.*

**Assumptions and where they break.** As in S01. $T_0$ is the limit of small orbits; large orbits spend a long time near the axes (populations close to zero) and their period grows without bound.

**Derivation.** With $u = \ln(x/x^*)$ and $v = \ln(y/y^*)$ the equations become $\dot u = \alpha(1 - e^v)$, $\dot v = \gamma(e^u - 1)$, a Hamiltonian system with $H = \gamma(e^u - 1 - u) + \alpha(e^v - 1 - v) = V - V^*$. To first order $\dot u = -\alpha v$, $\dot v = \gamma u$, so $\ddot u = -\alpha\gamma u$: harmonic motion with angular frequency $\sqrt{\alpha\gamma}$. The period of a Hamiltonian centre is an analytic function of the energy, $T = T_0(1 + a H + \dots)$, and $H = \gamma(\varepsilon^2/2 + \varepsilon^3/6 + \dots)$ at the starting point, so $T - T_0 \propto \varepsilon^2$ to leading order and the ratio $(T(2\varepsilon) - T_0)/(T(\varepsilon) - T_0)$ tends to 4 (within about $\varepsilon/3$). That the Lotka–Volterra period increases monotonically with the energy is a theorem of Waldvogel (1986).

**Code.** `lotka_small_period` in `src/lotka.c` evaluates $T_0$; `lotka_measure` finds the times at which $x$ crosses $x^*$ upwards, placing each crossing inside its step by cubic Hermite interpolation (it uses $x$ and $\dot x$ at both ends of the step, so its error is $O(\Delta t^4)$ like the integration), and averages the full periods between them.

**Tests.** `test_small_oscillation_period` (at $\varepsilon = 0.001$ the measured period equals $T_0$ within a relative $1 \times 10^{-5}$) and `test_period_grows_with_amplitude` (the ratio at $\varepsilon = 0.01$ is within 2 % of 4, and $T(0.25) < T(0.5) < T(1) < T(1.5)$).

## S04 — The time averages equal the equilibrium

**Statement.** Over one full period $T$ of any orbit,

$$\frac{1}{T}\int_0^T x\,\mathrm{d}t = \frac{\gamma}{\delta} = x^*, \qquad \frac{1}{T}\int_0^T y\,\mathrm{d}t = \frac{\alpha}{\beta} = y^* .$$

![Populations against time](figures/timeseries.svg)

*Figure: $x(t)$ and $y(t)$ on the orbit starting at $(3, 0.5)$ (lines) with their equilibrium values (light horizontal lines). The predator peak lags the prey peak by about a quarter of a period; over each period the means equal $x^*$ and $y^*$ although the populations swing far from them.*

**Assumptions and where they break.** As in S01. This is Volterra's principle in its simplest form: harvesting both species at a rate $h$ changes the averages to $(\gamma + h)/\delta$ and $(\alpha - h)/\beta$, raising the mean prey and lowering the mean predator.

**Derivation.** Divide the second equation by $y$: $\mathrm{d}(\ln y)/\mathrm{d}t = \delta x - \gamma$. Integrate over one period; $\ln y$ returns to its starting value, so $0 = \delta \int_0^T x\,\mathrm{d}t - \gamma T$. The same with the first equation divided by $x$ gives the mean of $y$.

**Code.** `lotka_measure` in `src/lotka.c` integrates $\int x\,\mathrm{d}t$ and $\int y\,\mathrm{d}t$ together with the populations (as two more Runge–Kutta components) and reads them off at the crossing times by Hermite interpolation.

**Tests.** `test_time_averages_equal_equilibrium`: on the orbit starting at $(3, 0.5)$, over 3 periods, the mean $x$ and mean $y$ equal $\gamma/\delta$ and $\alpha/\beta$ within a relative $1 \times 10^{-8}$.
