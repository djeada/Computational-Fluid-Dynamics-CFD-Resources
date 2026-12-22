# Drag of a Sphere, Falling Drops and Streamlining

Plots the drag coefficient of a sphere from a published correlation, the falling speed of water drops that follows from it, and the thickness at which a streamlined body has the least drag.

## Overview

- Compares Morrison's correlation with Stokes's law from $Re = 0.1$ to $10^6$, including the drag crisis.
- Finds the terminal velocity of water drops from 0.01 to 2 mm by balancing weight and drag.
- Splits the drag of a streamlined section into friction and pressure with Hoerner's formula.

## Mathematical Background

The correlation (F. A. Morrison, "Data Correlation for Drag Coefficient for Sphere", Michigan Technological University, 2013), recommended by its author for $Re \le 10^6$, is

```math
C_d = \frac{24}{Re} + \frac{2.6\,(Re/5)}{1 + (Re/5)^{1.52}} +
\frac{0.411\,(Re/263000)^{-7.94}}{1 + (Re/263000)^{-8}} + \frac{Re^{0.8}}{461000}
```

For a section of thickness $t$ and length $c$ with plate friction $C_f$, on the frontal area,

$$
C_d = 2C_f\left[\frac{c}{t} + 2 + 60\left(\frac{t}{c}\right)^3\right]
$$

## Implementation

- `sphere_drag_coefficient(re)` is the correlation.
- `terminal_velocity(diameter, ...)` solves the force balance with `brentq`; `stokes_velocity` is the closed form for creeping flow. Drops are treated as rigid spheres.
- `section_drag(thickness, friction)` returns the friction and the pressure part.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Drag coefficient of a sphere](drag_sphere.png)

![Falling speed of water drops](drag_falling_drops.png)

![Drag of a streamlined section](drag_streamlining.png)

A 1 mm drop falls at 3.96 m/s, and the best relative thickness is 0.27.

## Related Notes

- [Understanding Drag](../../../notes/fluid_mechanics/viscous_flow/drag.md)
