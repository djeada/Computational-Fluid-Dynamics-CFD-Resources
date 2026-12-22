# Equation Types and Conservation Form

This script compares a shock computed with the conservative and the primitive form of the Burgers equation, and shows which points a disturbance reaches in hyperbolic, parabolic and elliptic equations.

## Overview

- Moves a step from $u = 1.2$ to $0.2$ m/s for 0.8 s with two first-order upwind schemes that differ only in the form of the equation.
- Repeats both on 50 to 800 cells and measures the position of the shock.
- Releases the same small pulse into the wave equation, the diffusion equation and Laplace's equation, and maps the disturbance on a logarithmic colour scale.

## Mathematical Background

The equation $u_t + uu_x = 0$ can be written as $u_t + (u^2/2)_x = 0$. For smooth solutions both are the same. Across a shock only the second makes sense. The balance over a small box around the shock gives its speed,

$$
s = \frac{\frac12u_L^2 - \frac12u_R^2}{u_L - u_R} = \frac{u_L + u_R}{2}
$$

which is $0.7$ m/s here. A scheme that differences the flux $u^2/2$ passes exactly as much from one cell to the next as the next one receives, and so reproduces this balance on any grid.

A pulse follows two rays in the wave equation, spreads to all points with rapidly decaying strength in the diffusion equation, and changes the solution of Laplace's equation everywhere at once.

## Implementation

- `march_burgers(form, n)` advances the step with the `"conservative"` or the `"primitive"` scheme.
- `shock_position(u)` returns the position of a sharp step with the same total amount of $u$.
- `wave_pulse(x, t)` and `diffusion_pulse(x, t)` are exact solutions; `laplace_pulse()` solves Laplace's equation with SOR.
- Constants: `U_LEFT`, `U_RIGHT`, `X_SHOCK`, `T_END`, `COURANT`, `N_CELLS`, `N_REFINE`, `WAVE_SPEED`, `DIFFUSIVITY`, `PULSE_WIDTH`.

## Usage

```bash
python main.py                          # print the results and show the figures
python main.py --no-show --output .     # save the figures without opening a window
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

| Cells | Speed, conservative \[m/s\] | Speed, primitive \[m/s\] |
| --: | --: | --: |
| 50 | 0.7000 | 0.4835 |
| 100 | 0.7000 | 0.4892 |
| 200 | 0.7000 | 0.4920 |
| 400 | 0.7000 | 0.4934 |
| 800 | 0.7000 | 0.4942 |

If the velocity ahead of the shock is zero, the primitive scheme does not move the shock at all.

![A shock computed with both forms, and the error of its position on five grids](conservation_form.png)

The primitive form converges to a wrong speed. Both shocks look equally sharp and plausible.

![Reach of a disturbance in three types of equation](pde_types.png)

The orange line marks 1% of the initial pulse.

## Related Notes

- [Governing Equations for CFD](../../../notes/numerical/cfd/governing_equations.md)
