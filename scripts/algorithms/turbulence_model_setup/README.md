# Turbulence Model Setup

This script computes the numbers needed before a turbulence model is switched on: first-cell height, number of prism layers, inlet values and their decay. The example is a flat surface 4 m long in air at 30 m/s.

## Overview

- Estimates friction, friction velocity and boundary-layer thickness from flat-plate correlations.
- Computes the height of the first cell for $y^+ = 1$ and $y^+ = 50$ at its centre, and the number of layers needed to fill the boundary layer.
- Applies a linear gradient and a logarithmic wall function to a complete velocity profile and compares the reported wall stress with the true one.
- Computes $k$ and $\omega$ at an inlet from intensity and viscosity ratio, and their decay on the way to the body.

## Mathematical Background

The estimates are $`C_f = 0.0576\,Re_x^{-1/5}`$, $u_\tau = U\sqrt{C_f/2}$ and $`\delta = 0.37x\,Re_x^{-1/5}`$. A stack of $n$ layers with growth factor $G$ has the height $h_1(G^n - 1)/(G - 1)$.

The reference profile is Spalding's formula, which covers the viscous, buffer and logarithmic layers:

```math
y^+ = u^+ + e^{-\kappa B}\left[e^{\kappa u^+} - 1 - \kappa u^+ - \frac{(\kappa u^+)^2}{2} - \frac{(\kappa u^+)^3}{6}\right]
```

with $\kappa = 0.41$ and $B = 5$. A linear gradient reports $u^+/y^+$ times the true stress. The wall function solves the logarithmic law for $u_\tau$.

In a uniform stream the $k$–$`\omega`$ model has the solution

```math
\omega = \frac{\omega_0}{g},
\qquad k = k_0\, g^{-\beta^\ast/\beta},
\qquad g = 1 + \frac{\beta\omega_0x}{U}
```

with $\beta = 0.0828$ and $\beta^\ast = 0.09$, the outer constants of the SST model.

## Implementation

- `friction_coefficient(re_x)`, `boundary_layer_thickness(x, re_x)`, `friction_velocity(...)` and `wall_distance(y_plus, ...)` make the flat-plate estimates.
- `layers_to_cover(first_height, thickness, growth)` returns the number of layers.
- `spalding_u_plus(y_plus)` inverts Spalding's formula by bisection; `linear_stress_ratio` and `log_law_stress_ratio` return reported over true stress.
- `inlet_values(speed, intensity, viscosity_ratio)` and `freestream_decay(x, speed, k0, omega0)` treat the inlet.
- Constants: `SPEED`, `LENGTH`, `NU`, `GROWTH`, `INLET_INTENSITY`, `DISTANCE`, `VISCOSITY_RATIOS`, `KAPPA`, `B_LOG`, `BETA`, `BETA_STAR`.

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

$Re = 8.00\times10^6$, $C_f = 0.00240$, $u_\tau = 1.039$ m/s and $\delta = 61.6$ mm. The first cell is $0.0289$ mm high for $y^+ = 1$ (34 layers) and $1.44$ mm for $y^+ = 50$ (13 layers).

| $y^+$ | 1 | 5 | 10 | 30 | 100 | 300 |
| --- | --: | --: | --: | --: | --: | --: |
| Linear gradient, reported / true | 1.000 | 0.973 | 0.829 | 0.421 | 0.161 | 0.063 |
| Logarithmic law, reported / true |  | 0.391 | 0.671 | 0.917 | 0.983 | 0.997 |

![Reported over true wall stress for the two treatments](wall_stress_against_y_plus.png)

Each treatment is right in its own layer, and both are wrong in the buffer layer.

![Height of the stack against the number of layers](layer_stack.png)

Resolving the wall costs 21 more layers.

![Turbulence intensity between inlet and body](inlet_turbulence_decay.png)

An intensity of 1% at the inlet arrives after 10 m as 0.05%, 0.17% or 0.51% for a viscosity ratio of 1, 10 or 100.

## Related Notes

- [Turbulence Modeling in CFD](../../../notes/numerical/cfd/turbulence_modeling.md)
