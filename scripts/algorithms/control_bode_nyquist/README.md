# Bode and Nyquist Margins

This script computes the Bode magnitude and phase with straight-line asymptotes, the gain, phase and delay margins, the Nyquist plot and its encirclements of $-1$, the sensitivity functions and the closed-loop step response of a tank level loop with and without a transport delay. A proportional controller drives a pump that fills a tank, the level sensor has a first-order lag, and in the second case the water takes 1 s to travel down the supply pipe.

## Overview

- Evaluates $L(j\omega) = K e^{-j\omega T}/[j\omega(\tau_p j\omega + 1)(\tau_m j\omega + 1)]$ with $K = K_c k_q/A = 0.5$ s⁻¹, $\tau_p = 2$ s, $\tau_m = 0.5$ s and $T = 0$ or 1 s.
- Draws the straight-line magnitude and phase asymptotes of the delay-free loop.
- Finds the gain crossover with `scipy.optimize.brentq` on $\lvert L\rvert = 1$ and the phase crossover on the analytic unwrapped phase, giving the gain margin, phase margin and delay margin.
- Finds, separately, where the Nyquist curve crosses the negative real axis and the unit circle by locating sign changes on a dense frequency grid, as a check on the Bode values.
- Counts the clockwise encirclements of $-1$ along the full Nyquist contour, including the large semicircle and the indentation around the integrator, at the nominal gain and at 1.2 times the gain margin.
- Computes $\lvert S\rvert$ and $\lvert T\rvert$ and simulates the closed-loop level response to a 1 m set-point step with an RK4 integrator and a delay buffer.
- Computes the gain of a feedback amplifier against the gain of the amplifier inside, and the level of the tank after a step in the draw-off with P and PI control.
- Designs a lead and a lag network for the servo $4/[s(s + 2)]$ with $K_c = 10$ and a phase margin of $45^\circ$, and compares the step responses.

## Mathematical Background

The phase of the loop is $-90^\circ - \arctan(\tau_p\omega) - \arctan(\tau_m\omega) - \omega T$ (in degrees, with $\omega T$ converted), and its magnitude does not depend on $T$. The margins are

```math
GM = \frac{1}{\lvert L(j\omega_{pc})\rvert}, \quad \angle L(j\omega_{pc}) = -180^\circ; \qquad PM = 180^\circ + \angle L(j\omega_{gc}), \quad \lvert L(j\omega_{gc})\rvert = 1; \qquad T_{dm} = \frac{PM}{\omega_{gc}}
```

Without delay, $\arctan(2\omega) + \arctan(0.5\omega) = 90^\circ$ gives $\omega_{pc} = 1$ rad/s and $GM = (\tau_p + \tau_m)/(\tau_p\tau_m K) = 5$. The Nyquist criterion $Z = N + P$ with $P = 0$ requires no clockwise encirclement of $-1$; the winding number of $1 + L$ along the contour is computed from its unwrapped phase. The sensitivity functions are $S = 1/(1 + L)$ and $T = L/(1 + L)$.

## Implementation

- `loop_response(omega, delay, k)` and `phase_deg(omega, delay)` evaluate the loop; `magnitude_asymptote_db` and `phase_asymptote_deg` give the straight-line approximations.
- `bode_margins(delay)` returns the crossovers, margins and delay margin.
- `nyquist_real_axis_crossing(delay)` and `nyquist_unit_circle_crossing(delay)` locate the Nyquist crossings independently of `bode_margins`.
- `clockwise_encirclements(delay, k)` builds the Nyquist contour and returns $N$.
- `sensitivities(omega, delay)` returns $\lvert S\rvert$ and $\lvert T\rvert$; `simulate_step(delay)` integrates the level, pump-flow and sensor states with RK4 and a buffer of past pump flows.
- `closed_loop_gain(gain, feedback)` is $A/(1 + AH)$; `simulate_draw_off(ti)` integrates the level loop with a PI controller.
- `lead_design()` and `lag_design()` return the network and the compensated loop; `servo_margin(num, den)` its crossover and phase margin.
- One `plot_` or `make_` function draws each figure. The physical constants are at the top of the file.

## Usage

```bash
python main.py                          # print the margins and show both figures
python main.py --no-show --output .     # save the figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open plot windows |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

| Quantity | No delay | Delay 1 s |
| --- | --- | --- |
| Gain crossover (rad/s) | 0.3878 | 0.3878 |
| Phase margin | $41.22^\circ$ | $19.00^\circ$ |
| Delay margin (s) | 1.855 | 0.855 |
| Phase crossover (rad/s) | 1.0000 | 0.5165 |
| Gain margin | 5.000 (13.98 dB) | 1.534 (3.72 dB) |
| Nyquist crossing $`\mathrm{Re}\,L`$ | $-0.2000$ | $-0.6520$ |
| Encirclements $N$ at nominal gain / 1.2 × GM | 0 / 2 | 0 / 2 |
| Peak sensitivity $M_s$ | 1.854 | 4.129 |
| Step overshoot | 28.8% | 64.8% |

The servo designs give:

|  | Crossover (rad/s) | Phase margin | Overshoot | Settling time (s) |
| --- | --- | --- | --- | --- |
| gain only | 6.17 | $18.0^\circ$ | 60% | 3.66 |
| lead ($\alpha = 0.227$, $T = 0.232$ s) | 9.05 | $51.5^\circ$ | 21% | 0.62 |
| lag ($\beta = 9.13$, $T = 5.96$ s) | 1.68 | $44.8^\circ$ | 27% | 7.08 |

![Two sines sent through the opened loop](frequency_response_sines.png)

A slow wave comes back larger, a fast one smaller and shifted by more than half a period.

![Bode plot and Nyquist plot with the margins](control_bode_nyquist.png)

The delay changes the phase and not the magnitude. The squares and dots on the Nyquist curves mark the phase and gain margins.

![Sensitivity and step response of the level](control_sensitivity.png)

Near the crossover the feedback amplifies disturbances, with the delay up to four times.

![Gain of an amplifier with feedback](amplifier_feedback.png)

With feedback the gain hardly depends on the amplifier as long as it has gain to spare.

![Level and pump flow after a step in the draw-off](tank_draw_off.png)

Proportional control leaves 10 mm of error, integral action none.

![Phase and step responses of the servo with lead and lag networks](lead_lag_design.png)

The lead moves the crossover up and lifts the phase, the lag moves the crossover down.

## Related Notes

- [Frequency Response](../../../notes/applied_mechanics/control_systems/frequency_response.md)
- [Feedback Control](../../../notes/applied_mechanics/control_systems/feedback_control.md)
- [PID Controllers](../../../notes/applied_mechanics/control_systems/pid_controllers.md)
