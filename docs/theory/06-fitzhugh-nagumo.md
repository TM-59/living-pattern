# 6. The FitzHugh–Nagumo excitable medium

Two variables keep what matters of a nerve membrane: a fast one $v$ (the voltage) and a slow recovery $w$ (the gates that end the spike). All quantities are pure numbers. Runs use $a = 0.7$, $b = 0.8$, $\varepsilon = 0.08$ and no stimulus unless stated. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S16 — The nullclines and the rest state

**Statement.** The system

$$\frac{\mathrm{d}v}{\mathrm{d}t} = v - \frac{v^3}{3} - w + I, \qquad \frac{\mathrm{d}w}{\mathrm{d}t} = \varepsilon\,(v + a - b w)$$

is at rest where its two nullclines, the cubic $w = v - v^3/3 + I$ and the line $w = (v + a)/b$, cross. For $0 < b < 1$ they cross once, at

$$v^* = \sqrt[3]{s - r} - \sqrt[3]{s + r}, \qquad q = \frac{1}{b} - 1, \quad r = \frac{3}{2}\left(\frac{a}{b} - I\right), \quad s = \sqrt{q^3 + r^2} .$$

![Phase plane with nullclines and three orbits](figures/fhn-phase.svg)

*Figure: the nullclines (grey) with their crossing (black dot) and orbits after $v$ is moved from rest to $-0.85$, $-0.6$ and $-0.4$.*

**Assumptions and where they break.** The recovery is linear and one variable stands for several gates, so times and voltages cannot be compared with those of a real membrane. The rest state is stable only while $1 - v^{*2} < \varepsilon b$; a stimulus that lifts $v^*$ beyond that makes the system fire repeatedly.

**Derivation.** Setting both right-hand sides to zero and eliminating $w$ gives $v^3 + 3 q v + 2 r = 0$. For $q > 0$ the left side increases with $v$, so there is one real root, given by Cardano's formula. The system is FitzHugh's (1961) reduction of the Hodgkin–Huxley equations, in the scaling of Izhikevich and FitzHugh (2006), whose parameter values are used here.

**Code.** `fhn_derivative` in `src/nagumo.c` evaluates the right-hand side, `fhn_step` takes one Runge–Kutta step (`ode_rk4`) and `fhn_rest` finds the crossing by bisection.

**Tests.** `test_fhn_rest_is_the_nullcline_crossing`: for $I = 0, 0.2, -0.3$ the crossing equals Cardano's formula within a relative $1 \times 10^{-12}$, and a run from $(0.5, 0)$ settles there within $1 \times 10^{-9}$.

## S17 — The excitability threshold

**Statement.** At the resting $w^*$ the cubic has two more roots, $v_2 < v_3$,

$$v_{2,3} = \tfrac{1}{2}\left(-v^* \mp \sqrt{12 - 3 v^{*2}}\right) .$$

Move $v$ suddenly from $v^*$ to $v_0$. If $v_0 < v_2$ it falls back at once. For $\varepsilon \to 0$ every $v_0 > v_2$ starts a large excursion past the excited branch $v_3$, so $v_2$ is the threshold; for small $\varepsilon$ the threshold is

$$v_{\text{th}} = v_2 + \varepsilon\,\frac{v_2 - v^*}{(1 - v_2^2)^2} + O(\varepsilon^2) .$$

![Threshold against the speed of recovery](figures/fhn-threshold.svg)

*Figure: the $v_0$ above which $v$ passes 1, found by bisection (dots), and the first-order formula (line), which starts at $v_2$ for $\varepsilon = 0$.*

![Largest v after a displacement](figures/fhn-excursion.svg)

*Figure: the largest $v$ reached against $v_0$ for $\varepsilon = 0.08$ and $0.02$. The rise is steeper for the slower recovery.*

**Assumptions and where they break.** The recovery is much slower than $v$. At a finite $\varepsilon$ there is no strict threshold but a steep, continuous rise, as FitzHugh stressed; at $\varepsilon = 0.08$ the formula is already well above the measured value.

**Derivation.** With $w$ fixed, $\dot v = -\tfrac{1}{3}(v - v^*)(v - v_2)(v - v_3)$, which is positive only between $v_2$ and $v_3$ (and below $v^*$); dividing the cubic by $v - v^*$ leaves $v^2 + v^* v + v^{*2} - 3 = 0$. For small $\varepsilon$ put $v = v_2 + x$, $w = w^* + y$, $\lambda = 1 - v_2^2$: near $v_2$, $\dot x = \lambda x - y$ and $\dot y = \varepsilon (v_2 - v^*)$. The solution that neither falls back nor escapes is $x = (y + \varepsilon(v_2 - v^*)/\lambda)/\lambda$, which at $y = 0$ is the correction above.

**Code.** `fhn_branches` in `src/nagumo.c` evaluates $v_2$ and $v_3$, `fhn_excursion` follows one displacement and `fhn_threshold` bisects.

**Tests.** `test_fhn_is_excitable` (the branches; at $\varepsilon = 0.08$ a start just below $v_2$ never rises, one 0.5 above it passes 1.5) and `test_fhn_threshold_tends_to_the_middle_branch` (at $\varepsilon = 0.001$ the threshold is within 1 % of $v_2$, and its slope in $\varepsilon$ within 5 % of the formula).

## S18 — Fronts and spirals in the medium

**Statement.** Let $v$ also diffuse, $\partial_t v = v - v^3/3 - w + D \nabla^2 v$. While $w$ keeps its resting value, a front from the excited to the resting state moves into the resting region with the speed

$$c = \sqrt{\frac{D}{6}}\,(v^* - 2 v_2 + v_3) .$$

Behind it $w$ rises and ends the excitation, so the front is followed by a back and a refractory zone. A wave that spans the medium runs out of it and leaves it at rest; a wave with a free end can curl around that end into a spiral that excites the medium again and again. It does so at $b = 0.5$; at $b = 0.8$ the medium is less excitable, the free end draws back and the wave is lost.

![Travelling front](figures/fhn-front.svg)

*Figure: the front in a row of 600 cells at four times (lines) with $w$ frozen; the dots are the predicted positions, counted from the first.*

![Spiral wave](figures/fhn-spiral.svg)

*Figure: a sheet of 200 × 200 cells of side 0.5 with $b = 0.5$ at three times after a wave was started in one half only (dark: $v > 0$; grey: refractory, $w > 0.4$).*

**Assumptions and where they break.** The medium is uniform and isotropic and $w$ does not diffuse. The speed formula holds for the front alone, $\varepsilon \to 0$; at $\varepsilon = 0.08$ waves are slower, and slower still when they follow one another closely. That a front can travel does not guarantee a spiral: there is no simple formula for the excitability below which free ends retract, and the two values of $b$ are only examples from each side.

**Derivation.** Seek $v(x - ct)$ with $v' = -k(v - v^*)(v_3 - v)$, which joins the two states. Putting it into $D v'' + c v' - \tfrac{1}{3}(v - v^*)(v - v_2)(v - v_3) = 0$ and comparing powers of $v$ gives $k = 1/\sqrt{6D}$ and the speed above (Murray 2002, chapter 13).

**Code.** `fhn_front_speed` in `src/nagumo.c` evaluates $c$; `fhn_medium_step` advances the sheet (five-point Laplacian, explicit Euler), `fhn_medium_wave` starts a whole or broken wave and `fhn_medium_excited` measures the excited share.

**Tests.** `test_fhn_front_speed` (speed over 20 time units within 1 % of $c$) and `test_fhn_broken_wave_becomes_a_lasting_spiral` (at $t = 400$ and $b = 0.5$ the sheet is at rest after a whole wave and more than 5 % excited after a broken one; at $b = 0.8$ it is at rest after a broken one).

## References

- R. FitzHugh, "Impulses and physiological states in theoretical models of nerve membrane", *Biophysical Journal* 1 (1961) 445–466.
- J. Nagumo, S. Arimoto and S. Yoshizawa, "An active pulse transmission line simulating nerve axon", *Proceedings of the IRE* 50 (1962) 2061–2070.
- E. M. Izhikevich and R. FitzHugh, "FitzHugh–Nagumo model", *Scholarpedia* 1(9) (2006) 1349.
- J. D. Murray, *Mathematical Biology I: An Introduction*, 3rd ed., Springer, 2002.
