# Moody Chart and Pipe Sizing

Computes the friction factor of pipes from the Colebrook equation, draws the Moody chart, and shows how pressure loss and pumping power depend on speed and pipe diameter.

## Overview

- Solves the Colebrook equation with Newton's method for arrays of Reynolds numbers.
- Draws the friction factor for laminar flow and for four relative roughnesses, leaving the transition range blank.
- Plots the pressure loss of water in a 20 mm steel pipe and the power needed to pump 15.7 L/s through 100 m of steel pipe of different diameters.

## Mathematical Background

The Darcy friction factor is $f = 64/Re$ for $Re \le 2300$ and for $Re \ge 4000$ the solution of

$$
\frac{1}{\sqrt f} = -2\log_{10}\left(\frac{\epsilon/D}{3.7} +
\frac{2.51}{Re\sqrt f}\right)
$$

The pressure loss per metre is $f\rho V^2/(2D)$ and the hydraulic power $`Q\,\Delta p`$.

## Implementation

- `colebrook(re, relative_roughness)` iterates on $1/\sqrt f$; `haaland` is the explicit approximation.
- `friction_factor` combines both regimes and returns NaN between them.
- `pressure_gradient` and `pumping_power` apply it to water.
- `ROUGHNESS` is 0.045 mm, commercial steel.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Moody chart](moody_chart.png)

![Pressure loss and pumping power](moody_pipe_sizing.png)

At 2 m/s in a 100 mm pipe the factor is 0.0157 for a smooth and 0.0186 for a steel pipe.

## Related Notes

- [Pipe Flow](../../../notes/fluid_mechanics/internal_flow/pipes.md)
