# Velocity Layers and Viscosity

This script illustrates Newton's law of viscosity with sliding layers, the start-up of flow between two plates, the flow curves of non-Newtonian fluids, and the effect of temperature.

## Overview

- Draws three layers with speeds 0, 5 and 10 (arbitrary units), the velocity gradient at each interface, and the equal and opposite drag the layers exert on each other.
- Computes the exact velocity between two plates 1 mm apart, filled with water, at four times after the upper plate starts to move at 1 m/s.
- Plots stress and apparent viscosity against shear rate for a Newtonian, a shear-thinning, a shear-thickening and a Bingham fluid. The parameters are illustrative, not those of real materials.
- Plots the viscosity of water and air from 0 to 100 °C relative to its value at 20 °C.

## Mathematical Background

Newton's law is $`\tau = \mu\, du/dy`$. The start-up flow obeys $`\partial u/\partial t = \nu\,\partial^2u/\partial y^2`$ with $u(0) = 0$ and $u(h) = U$, and has the exact solution

$$
\frac{u}{U} = \frac{y}{h} + \frac{2}{\pi}\sum_{n=1}^{\infty}
\frac{(-1)^n}{n}\sin\left(\frac{n\pi y}{h}\right)e^{-n^2\pi^2\nu t/h^2}
$$

The flow curves use the Herschel–Bulkley law $`\tau = \tau_0 + K\dot\gamma^{\,n}`$. For water the script uses the fit $\mu = 2.414\times10^{-5}\times10^{247.8/(T-140)}$ Pa s, and for air Sutherland's law $`\mu = 1.716\times10^{-5}(T/273)^{3/2}\,(273+111)/(T+111)`$ Pa s, with $T$ in kelvin.

## Implementation

- `interface_gradients(velocities, boundaries)` returns $\Delta u/\Delta y$ between the centres of adjacent layers.
- `couette_startup(y, t, gap, speed, nu, terms)` sums the series.
- `shear_stress(rate, yield_stress, consistency, exponent)` evaluates the Herschel–Bulkley law for the entries of `FLUIDS`.
- `water_viscosity(temperature)` and `air_viscosity(temperature)` take kelvin.
- `draw_layers`, `plot_startup`, `plot_flow_curves` and `plot_temperature` build the figures.

## Usage

```bash
python main.py                      # open the figure in a window
python main.py --no-show --output . # save the PNGs without opening a window
```

| Flag | Description |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the PNGs in it |

## Output

![Three fluid layers and the drag between them](velocity_layers_viscosity.png)

![Start-up of the flow between two plates](couette_startup.png)

![Flow curves of four kinds of fluid](flow_curves.png)

![Viscosity of water and air against temperature](viscosity_temperature.png)

## Related Notes

- [Viscosity](../../../notes/fluid_mechanics/fluid_properties/viscosity.md)
- [Navier-Stokes Equations](../../../notes/fluid_mechanics/governing_equations/navier_stokes.md)
- [Boundary Layers](../../../notes/fluid_mechanics/viscous_flow/boundary_layers.md)
