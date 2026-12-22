# Pressure Variation with Depth

This script plots the pressure in water and in the atmosphere, the force on a submerged gate, and the density changes that pressure and speed cause.

## Overview

- Plots absolute pressure against depth for a liquid of constant density, by default water down to 20 m, and separates the share of the air from that of the water.
- Draws the pressure on a vertical gate, 2 m wide and reaching from 1 m to 3 m depth, with the resultant force at the centre of pressure.
- Plots pressure against altitude up to 11 km for the standard atmosphere, for a constant temperature and for a constant density.
- Plots the density increase of water with depth, and of air that is brought to rest, against the Mach number.

## Mathematical Background

The balance of pressure and weight, $dp/dz = -\rho g$, gives

- $p = p_0 + \rho g h$ for constant density,
- $p = p_0e^{-gz/(RT)}$ for an ideal gas at constant temperature,
- $p = p_0(1 - \Gamma z/T_0)^{g/(R\Gamma)}$ when the temperature falls at the rate $\Gamma = 6.5$ K/km.

For a vertical gate of width $b$ between depths $h_1$ and $h_2$, the net force and its depth are

```math
F = \rho g b\, \frac{h_2^2 - h_1^2}{2},
\qquad h_{cp} = \frac23\, \frac{h_2^3 - h_1^3}{h_2^2 - h_1^2}
```

A pressure rise $\Delta p$ increases the density by $\Delta\rho/\rho = \Delta p/K$, with $K = 2.2$ GPa for water. A perfect gas brought to rest without losses increases its density by the factor $\left(1 + \frac{\gamma-1}{2}Ma^2\right)^{1/(\gamma-1)}$.

## Implementation

- `hydrostatic_pressure(depth, fluid_density, g, surface_pressure)` returns the absolute pressure in Pa.
- `gate_load(top, bottom, width, fluid_density, g)` returns the force and the depth of the centre of pressure.
- `isothermal_pressure(height, temperature)` and `standard_pressure(height)` return the pressure in the atmosphere. The second is valid up to 11 km.
- `stagnation_density_ratio(mach, gamma)` evaluates the last formula.
- `plot_pressure_variation_with_depth(fluid_density=1000, g=9.81, max_depth=20)`, `plot_gate`, `plot_atmosphere` and `plot_compressibility` build the figures.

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

![Pressure variation with depth](pressure_variation_with_depth.png)

![Pressure and resultant force on a gate](gate_force.png)

![Pressure in the atmosphere](atmosphere_pressure.png)

![Density changes of water and air](compressibility.png)

At a depth of 20 m the pressure is 297.5 kPa. The gate carries 78.5 kN at a depth of 2.17 m.

## Related Notes

- [Hydrostatics](../../../notes/fluid_mechanics/fluid_statics/hydrostatics.md)
- [Pressure and Compressibility](../../../notes/fluid_mechanics/fluid_properties/pressure_and_compressibility.md)
- [Pressure Forces](../../../notes/applied_mechanics/fluid_loading/pressure_forces.md)
