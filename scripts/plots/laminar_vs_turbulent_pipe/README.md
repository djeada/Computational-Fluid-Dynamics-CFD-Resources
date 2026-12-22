# Laminar vs Turbulent Pipe Flow

This script plots laminar and turbulent velocity profiles of pipe flow at the same flow rate to show how much flatter the turbulent profile is, and the share of the flow that each carries inside a given radius. The laminar profile is the Hagen–Poiseuille parabola and the turbulent profile is the empirical 1/7 power law.

## Overview

- Evaluates both profiles across the pipe, scaled so that they have the same mean velocity.
- Marks the mean velocity, which the laminar profile crosses at $r = 0.707R$ and the turbulent one at $r = 0.758R$.
- Plots the fraction of the flow rate carried inside radius $r$ for both.

## Mathematical Background

### Laminar Profile (Hagen–Poiseuille)

For $Re \lesssim 2300$ the fully developed axial velocity is

$$
u(r) = u_{\max}\left[1 - \left(\frac{r}{R}\right)^2\right]
$$

and the mean velocity is half the centreline value, $\bar{u} = u_{\max}/2$.

### Turbulent Profile (1/7 Power Law)

For turbulent flow ($Re \gtrsim 4000$) the time-averaged profile is approximated by

$$
u(r) = u_{\max}\left(1 - \frac{r}{R}\right)^{1/7}
$$

Averaging over the cross-section gives

```math
\frac{\bar{u}}{u_{\max}} = \frac{2}{u_{\max} R^2}\int_0^R u(r)\, r\,
dr = \frac{2n^2}{(n+1)(2n+1)} = \frac{49}{60} \approx 0.817 \quad (n = 7)
```

so the turbulent profile is much fuller than the parabola. The power law has an infinite slope at the wall, so it does not describe the viscous sublayer.

### Reynolds Number

```math
Re = \frac{\rho\, \bar{u}\, D}{\mu},
\qquad D = 2R
```

Transition from laminar to turbulent pipe flow typically occurs in the range $2300 < Re < 4000$. The script does not compute $Re$; it just draws one profile of each type.

## Implementation

- `laminar_profile(r, pipe_radius, max_velocity)` and `turbulent_profile(r, pipe_radius, max_velocity)` evaluate the two formulas for either sign of $r$.
- `MEAN_TO_MAX` holds the exact ratios $1/2$ and $49/60$ used to match the flow rates.
- `flow_share(s, regime)` is the exact integral of $`u\,r`$ from the axis to $r = sR$, divided by the total.
- `plot_laminar_vs_turbulent(pipe_radius, mean_velocity)` draws both panels.

## Usage

```bash
python main.py                          # open the figure window
python main.py --no-show --output out   # save laminar_vs_turbulent_pipe.png into out/
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figure as a PNG |

## Output

On the axis the laminar flow runs at twice the mean velocity, the turbulent flow at 1.22 times. The inner half of the radius carries 44% of the laminar and 29% of the turbulent flow.

![Laminar and turbulent pipe profiles at equal flow rate](laminar_vs_turbulent_pipe.png)

## Related Notes

- [Pipe Flow](../../../notes/fluid_mechanics/internal_flow/pipes.md)
- [Turbulence Modeling](../../../notes/numerical/cfd/turbulence_modeling.md)
- [Reynolds Number](../../../notes/applied_mechanics/transportation/airplanes/reynolds_number.md)
