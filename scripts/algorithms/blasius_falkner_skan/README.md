# Blasius and Falkner–Skan Boundary Layers

Solves the laminar boundary-layer equations by similarity: the flat plate (Blasius) and outer flows with a pressure gradient (Falkner–Skan), up to the point of separation.

## Overview

- Finds the unknown wall shear $f''(0)$ by shooting, with a bracketing root finder.
- Prints the constants of the flat-plate solution: wall shear, 99% thickness, displacement thickness and momentum thickness.
- Draws the velocity field over a half-metre plate in air, the collapse of three profiles onto one curve, the profiles for falling and rising pressure, and a comparison of laminar and turbulent layers.

## Mathematical Background

With $\eta = y\sqrt{U_e/(\nu x)}$ and $u = U_e f'(\eta)$, an outer flow $U_e \propto x^m$ turns the boundary-layer equations into

$$
f''' + \frac{m+1}{2} f f'' + m\left(1 - f'^2\right) = 0,
\qquad f(0) = f'(0) = 0,
\qquad f'(\infty) = 1
$$

The case $m = 0$ is the Blasius equation. The turbulent curves use the empirical formulas $`\delta/x = 0.37\,Re_x^{-1/5}`$ and $`C_f = 0.0592\,Re_x^{-1/5}`$.

## Implementation

- `march(shear, m)` integrates from the wall with a guessed $f''(0)$. For $m \neq 0$ a wrong guess grows without bound, so the integration stops once $|f'| = 2$.
- `solve(m)` finds the guess for which $f'$ reaches one, with `scipy.optimize.brentq`.
- `thicknesses(sol)` computes $\delta_{99}$ and the two integral thicknesses.
- `U_INF`, `NU` and `ETA_MAX` set the air speed, the viscosity and the outer edge of the integration.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Velocity in the boundary layer over a plate](boundary_layer_growth.png)

![Three profiles collapse in similarity units](boundary_layer_similarity.png)

![Profiles for falling, constant and rising pressure](boundary_layer_pressure_gradient.png)

![Laminar and turbulent thickness and friction](boundary_layer_laminar_turbulent.png)

The computed constants are $f''(0) = 0.33206$, $\delta_{99} = 4.910$, $\delta_1 = 1.7208$ and $\theta = 0.6641$, the thicknesses in units of $\sqrt{\nu x/U_\infty}$. They agree with the tabulated Blasius solution.

## Related Notes

- [Boundary Layers](../../../notes/fluid_mechanics/viscous_flow/boundary_layers.md)
- [Drag](../../../notes/fluid_mechanics/viscous_flow/drag.md)
