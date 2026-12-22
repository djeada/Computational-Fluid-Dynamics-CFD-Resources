# Pressure Difference Across a Spherical Droplet

This script draws the force balance behind the Young-Laplace pressure jump and computes the exact shapes of water drops resting on a surface.

## Overview

- Draws a water droplet of 1 mm radius with its pressure jump, and one half of it with the pull along the rim and the pressure on the cut face (schematic).
- Plots the pressure jump against radius for a water drop and for a soap bubble, which has two surfaces.
- Computes the profiles of water drops of 1, 10, 100 and 1000 µL on a surface with a contact angle of 100°, and draws them to scale with the thickness of a wide puddle.

## Mathematical Background

The forces on half a droplet balance, $`\Delta p\,\pi R^2 = \sigma\,2\pi R`$, so $\Delta p = 2\sigma/R$.

In a resting drop the pressure also grows with the distance $z$ below its top. With the arc length $s$, the slope angle $\psi$ and the radius of curvature $b$ at the top,

$$
\frac{d\psi}{ds} + \frac{\sin\psi}{r} = \frac{2}{b} + \frac{z}{\ell_c^2},
\qquad \ell_c = \sqrt{\frac{\sigma}{\rho g}}
$$

The profile ends where $\psi$ equals the contact angle $\theta$. A very wide drop approaches the thickness $2\ell_c\sin(\theta/2)$.

## Implementation

- `laplace_pressure_jump(sigma, radius)` returns $2\sigma/R$.
- `_march_drop(apex_radius, theta)` integrates the profile and its volume from the top to the contact line.
- `sessile_drop(volume, theta_deg, sigma, rho)` finds the top curvature that gives the requested volume and returns the profile in metres.
- `draw_droplet`, `plot_laplace_pressure` and `plot_drop_shapes` build the figures.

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

![Pressure difference across a spherical droplet](pressure_difference_across_spherical_droplet.png)

![Pressure jump against radius](laplace_pressure.png)

![Shapes of resting drops](drop_shapes.png)

The drops are 0.84, 1.73, 3.17 and 4.38 mm high. The limit for a wide puddle is 4.18 mm; round drops exceed it slightly before they approach it.

## Related Notes

- [Surface Tension](../../../notes/fluid_mechanics/fluid_properties/surface_tension.md)
- [Pressure and Compressibility](../../../notes/fluid_mechanics/fluid_properties/pressure_and_compressibility.md)
