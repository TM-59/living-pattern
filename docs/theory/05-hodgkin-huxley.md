# 5. The Hodgkin–Huxley neuron

A patch of the squid giant axon's membrane at 6.3 °C, with the equations and constants of Hodgkin and Huxley (1952). $u$ is the depolarisation from rest in mV (the paper's $-V$), time is in ms, current in µA/cm², conductance in mS/cm². Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S13 — The membrane equations and the state of rest

**Statement.** The membrane is a capacitor $C = 1$ µF/cm² in parallel with sodium, potassium and leak conductances:

$$C \frac{\mathrm{d}u}{\mathrm{d}t} = I - 120\,m^3 h\,(u - 115) - 36\,n^4 (u + 12) - 0.3\,(u - 10.613) ,$$

and each gate $x = m, h, n$ obeys $\dot x = \alpha_x(u)(1 - x) - \beta_x(u)\,x$ with (per ms)

$$\alpha_m = \frac{0.1(25 - u)}{e^{(25 - u)/10} - 1}, \quad \beta_m = 4 e^{-u/18}, \quad \alpha_h = 0.07 e^{-u/20}, \quad \beta_h = \frac{1}{e^{(30 - u)/10} + 1},$$

$$\alpha_n = \frac{0.01(10 - u)}{e^{(10 - u)/10} - 1}, \quad \beta_n = 0.125 e^{-u/80} .$$

With $I = 0$ the membrane rests at $u = 0$ with every gate at $x_\infty = \alpha_x/(\alpha_x + \beta_x)$: $m = 0.053$, $h = 0.596$, $n = 0.318$.

![Steady gate values against voltage](figures/hh-gates.svg)

*Figure: the steady values $m_\infty$, $h_\infty$, $n_\infty$ against the depolarisation. Depolarising opens $m$ and $n$ and closes $h$.*

**Assumptions and where they break.** The voltage is the same over the whole patch (no propagation along the axon), the gates are independent and there are so many channels that their open fractions are smooth. At another temperature the rates are to be multiplied by $3^{(T - 6.3)/10}$; the program keeps 6.3 °C.

**Derivation.** Each term is Ohm's law for an ion whose driving force is the distance to its equilibrium potential; the powers and the rate functions are fits to voltage-clamp records (paper, equations 7, 12, 13, 15, 16, 20, 21, 23, 24 and 26 and Table 3). The leak potential 10.613 mV was chosen by the authors to make the current zero at rest; in exact arithmetic a residue of about 0.004 µA/cm² is left, which moves the rest by less than 0.05 mV.

**Code.** `hh_rates`, `hh_rest`, `hh_ionic_current` and `hh_derivative` in `src/hodgkin.c`; `hh_step` takes one Runge–Kutta step (`ode_rk4`).

**Tests.** `test_hh_rest` (the gates at rest within $1 \times 10^{-12}$ of the formulas; after 200 ms without stimulus $\lvert u \rvert \le 0.05$ mV) and `test_hh_error_falls_as_dt_to_the_fourth` (observed order within 5 % of 4).

## S14 — The action potential and its threshold

**Statement.** A sudden depolarisation of the resting membrane by 6 mV dies away; one of 7 mV fires an action potential (paper, Fig. 12, "about 6 mV" in the text). The response is all or none: above the threshold its height hardly depends on the stimulus. The paper's Table 4 gives, for 6.3 °C, spike heights of 102.1, 105.4, 108.5 and 108.8 mV after 7, 15, 90 and 100 mV, and for 15 mV an undershoot of 11.2 mV, 0.59 ms from 20 mV to the peak and 2.21 ms from the peak to $u = 0$.

![Responses to four shocks](figures/hh-threshold.svg)

*Figure: response to initial depolarisations of 6, 7, 15 and 90 mV, the set of the paper's Fig. 12.*

![Peak against the size of the shock](figures/hh-all-or-none.svg)

*Figure: the largest depolarisation reached once $u$ rises by itself after the shock (near zero when it only falls back) against the size of the shock. It jumps at the threshold (dashed line).*

**Assumptions and where they break.** As in S13. The threshold holds for an instantaneous shock from rest; a slow stimulus needs more, or never fires. The equations are smooth, so the jump is in truth an extremely steep rise.

**Derivation.** There is no closed formula. A small depolarisation opens a few sodium channels; if the sodium current then outweighs the potassium and leak currents, $u$ rises further and opens more. The reference values are the authors' own numerical solutions, computed by hand calculator.

**Code.** `hh_action_potential` in `src/hodgkin.c` follows one response and reads off its height, undershoot and durations; `hh_threshold` bisects the size of the shock.

**Tests.** `test_hh_threshold_is_between_6_and_7_mv` and `test_hh_spike_matches_table_4` (heights within 2 %, undershoot and durations within 5 % of Table 4).

## S15 — The refractory period

**Statement.** After a spike the membrane cannot at first be fired again: 5 ms after a shock of 15 mV, a second shock of 90 mV only decays (the absolute refractory period). At 6 and 8 ms the same shock gives spikes that grow with the delay, about 74 and 98 mV high, but stay below that of a rested membrane (the relative refractory period; paper, Fig. 20, curves B, C, D and E).

![Second shocks at 5, 6 and 8 ms](figures/hh-refractory.svg)

*Figure: response to 15 mV at $t = 0$ (grey) and to a further 90 mV at 5, 6 and 8 ms, the set of the paper's Fig. 20.*

![Gates during the spike](figures/hh-recovery.svg)

*Figure: the gates $h$ and $n$ after the 15 mV shock. Until both are back near their resting values (light lines) the sodium current is weakened and the potassium current strengthened.*

**Assumptions and where they break.** As in S13. "Fires" is taken to mean that $u$ turns upwards again after the second shock before it has fallen back to rest.

**Derivation.** The spike closes $h$ and opens $n$; both return over several ms. While $h$ is small the sodium current cannot outweigh the raised potassium current at any voltage, so no stimulus is regenerative. The heights 74 and 98 mV are measured on a scan of the printed figure from its time axis, which is slightly tilted, with 6.4 pixels per mV; the uncertainty allowed is half a scale division (5 mV). A first reading at a quarter of that resolution, which ignored the tilt, had given 72 and 95 mV; the model missed the first of these by 5.007 mV, which led to the second measurement. The tolerance was not changed.

**Code.** `hh_second_response` in `src/hodgkin.c` applies the two shocks and reports whether $u$ rises again, and how high.

**Tests.** `test_hh_refractory_period`: no upstroke at 5 ms; at 6 and 8 ms peaks within 5 mV of 74 and 98 mV, in increasing order and below the peak from rest.

## References

- A. L. Hodgkin and A. F. Huxley, "A quantitative description of membrane current and its application to conduction and excitation in nerve", *Journal of Physiology* 117 (1952) 500–544: equations p. 518–519, Table 3 p. 520, Fig. 12 p. 525, Table 4 p. 527, Fig. 20 p. 534.
