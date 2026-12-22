# Flow Rate Through a Circular Pipe

This script computes the volumetric flow rate $Q = \pi r^2 v$ of a circular pipe and draws the slug of fluid that passes a section in a quarter of a second. The volume of that slug, divided by the time, is the flow rate.

## Overview

- Takes the pipe radius $r$ (0.1 m), the mean velocity $v$ (2 m/s) and a time $\Delta t$ (0.25 s) as function arguments.
- Computes the area $A = \pi r^2$ and the flow rate $Q = Av$.
- Draws the pipe to scale with the cylinder of length $`v\,\Delta t`$ that crosses the section in that time.
- Writes the velocity, the length of the slug, $A$ and $Q$ on the figure.

## Mathematical Background

### Cross-Sectional Area

$$
A = \pi r^2
$$

### Volumetric Flow Rate

```math
Q = A\, v = \pi r^2 v \quad [\text{m}^3/ \text{s}]
```

For the defaults, $A = \pi (0.1)^2 = 0.0314\ \text{m}^2$ and $Q = 0.0628\ \text{m}^3/\text{s}$.

### Uniform Velocity Assumption

The drawing treats $v$ as the same across the whole section:

$$
u(r') = v \quad \text{for } 0 \le r' \le r
$$

For a real, non-uniform profile the same formula holds if $v$ is the area-averaged velocity $`\bar{u} = \frac{1}{A}\int_A u\, dA`$. A laminar Hagen–Poiseuille profile, for example, has $\bar{u} = u_{\max}/2$. If the density $\rho$ is known, the mass flow rate is $\dot{m} = \rho Q$; the script does not compute it.

## Implementation

- `flow_rate(pipe_radius, velocity)` returns `(area, Q)` and rejects a radius that is not positive.
- `plot_flow_rate(pipe_radius, velocity, duration)` draws the pipe and the slug from rectangles and ellipses and returns the figure.
- `PIPE_RADIUS`, `VELOCITY` and `SLUG_TIME` are the defaults.

## Usage

```bash
python main.py                          # open the figure window
python main.py --no-show --output out   # save flow_rate_pipe.png into out/
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figure as a PNG |

## Output

The blue cylinder is 0.5 m long and has a volume of 0.0157 m³. It passes in 0.25 s, so $Q = 0.0628\ \text{m}^3/\text{s}$.

![The cylinder of fluid that passes a pipe section](flow_rate_pipe.png)

## Related Notes

- [Pipe Flow](../../../notes/fluid_mechanics/internal_flow/pipes.md)
- [Continuity Equation](../../../notes/fluid_mechanics/governing_equations/continuity.md)
