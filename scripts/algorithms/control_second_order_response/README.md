# Second-Order Step Response

This script simulates the step response of the standard second-order system for a range of damping ratios, measures rise time, peak time, overshoot and settling time, and compares them with the closed-form formulas. A last figure compares a draining tank with its linearized model.

## Overview

- Simulates $G(s) = \omega_n^2/(s^2 + 2\zeta\omega_n s + \omega_n^2)$ with $\omega_n = 2$ rad/s and $\zeta = 0.1, 0.3, 0.5, 0.7, 1.0, 2.0$ using `scipy.signal.step` on a 1 ms grid over 20 s.
- Measures from each response the 10–90% rise time, the peak time, the percentage overshoot and the 2% settling time, using linear interpolation for the 10% and 90% crossings.
- Compares the measured overshoot and peak time with $M_p = e^{-\pi\zeta/\sqrt{1-\zeta^2}}$ and $t_p = \pi/\omega_d$, and the settling time with $`4/\lvert\mathrm{Re}\,p\rvert`$ of the slowest pole.
- Draws the poles of four responses in the $s$-plane, and the settling time against $\zeta$ on a fine grid.
- Solves the tank $A\dot{h} = q - k_v\sqrt{h}$ after a change of the inflow by $`+10\%`$ and $`-50\%`$, exactly and linearized.

## Mathematical Background

For $0 < \zeta < 1$ the poles are $s = -\zeta\omega_n \pm j\omega_d$ with $\omega_d = \omega_n\sqrt{1 - \zeta^2}$, and the unit step response is

```math
y(t) = 1 - \frac{e^{-\zeta\omega_n t}}{\sqrt{1-\zeta^2}}\sin\left(\omega_d t + \arccos\zeta\right)
```

Its first maximum is at $t_p = \pi/\omega_d$, where $y = 1 + M_p$ with $M_p = e^{-\pi\zeta/\sqrt{1-\zeta^2}}$. The envelope reaches 2% after about $4/(\zeta\omega_n)$. For $\zeta > 1$ the poles are real, $-\omega_n(\zeta \pm \sqrt{\zeta^2 - 1})$, and the slower one sets the settling time $4/[\omega_n(\zeta - \sqrt{\zeta^2 - 1})]$. The damping ratio of a pole $p$ is $`-\mathrm{Re}\,p/\lvert p\rvert`$, constant along a ray from the origin, and $\omega_n = \lvert p\rvert$, constant on a circle.

## Implementation

- `second_order_system(zeta, omega_n)` builds the `scipy.signal.lti` object and `step_response(zeta)` simulates it on `N_TIME` points up to `T_END`.
- `step_metrics(t, y)` returns the rise time, peak time, overshoot fraction and settling time (band `SETTLING_BAND`); `_crossing_time` interpolates the 10% and 90% crossings.
- `overshoot_formula`, `peak_time_formula`, `settling_time_estimate` and `poles` give the analytic values; `zeta_from_overshoot(mp)` inverts the overshoot formula.
- `tank_step(flow_change, t)` returns the exact and the linear level; `tank_resistance()` the linear gain.
- A specification that is not reached within the simulated time is returned as NaN.
- `make_figure`, `plot_specifications` and `plot_tank` draw the figures.

## Usage

```bash
python main.py                          # print the table and show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNG files |

## Output

The script prints, for $\omega_n = 2$ rad/s:

| $\zeta$ | $t_r$ (s) | $t_p$ (s) | $M_p$ (%) | $M_p$ formula (%) | $t_s$ (s) | $`4/\lvert\mathrm{Re}\,p\rvert`$ (s) |
| --- | --- | --- | --- | --- | --- | --- |
| 0.1 | 0.552 | 1.579 | 72.92 | 72.92 | 19.19 | 20.00 |
| 0.3 | 0.661 | 1.647 | 37.23 | 37.23 | 5.62 | 6.67 |
| 0.5 | 0.819 | 1.814 | 16.30 | 16.30 | 4.04 | 4.00 |
| 0.7 | 1.063 | 2.200 | 4.60 | 4.60 | 2.99 | 2.86 |
| 1.0 | 1.679 |  | 0 | 0 | 2.92 | 2.00 |
| 2.0 | 4.115 |  | 0 | 0 | 7.44 | 7.46 |

The tank gains 200 s/m² of linear resistance at 1 m. With 10% more inflow it ends at 1.21 m (linear model 1.20 m), with half of the inflow at 0.25 m (linear model 0 m).

![Four step responses and the positions of their poles](control_second_order_response.png)

The angle of a pole to the negative real axis fixes the overshoot, and its real part the decay.

![Rise time, overshoot and settling time on a response, and settling time against damping ratio](step_specifications.png)

The settling time is a staircase, because it jumps when one more swing fits into the 2% band. It is shortest at $\zeta = 0.78$.

![Outflow of the tank with its tangent, and the level after two changes of the inflow](tank_linearization.png)

For the small change the two models agree, for the large one the linear tank runs empty and the real one does not.

## Related Notes

- [Introduction to Control Systems](../../../notes/applied_mechanics/control_systems/intro.md)
- [System Modeling](../../../notes/applied_mechanics/control_systems/system_modeling.md)
- [Stability Analysis](../../../notes/applied_mechanics/control_systems/stability_analysis.md)
- [Frequency Response](../../../notes/applied_mechanics/control_systems/frequency_response.md)
