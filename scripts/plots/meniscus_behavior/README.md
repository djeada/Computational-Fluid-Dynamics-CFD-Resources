# Meniscus Behavior

This script computes the exact meniscus of water and of mercury in a glass tube and compares its height with Jurin's law.

## Overview

- Solves the Young–Laplace equation for the free surface in a round tube of 2 mm radius, for water (contact angle 0°) and mercury (140°), and draws both to scale.
- Marks the capillary rise or depression, measured at the axis of the tube. The surface outside is drawn flat; its small curvature near the outer wall is left out.
- Plots the exact height difference and Jurin's law against tube radius from 0.05 mm to 10 mm.
- Prints both values for the drawn tube.

## Mathematical Background

The pressure in the liquid at a height $z$ above the outside level is $\rho gz$ below atmospheric, and the curvature of the surface has to supply this difference. With the arc length $s$, the distance $r$ from the axis and the slope angle $\psi$ of the surface,

$$
\frac{d\psi}{ds} + \frac{\sin\psi}{r} = \frac{z}{\ell_c^2},
\qquad \ell_c = \sqrt{\frac{\sigma}{\rho g}}
$$

At the wall $\psi = 90^\circ - \theta$, where $\theta$ is the contact angle. For a narrow tube the solution approaches Jurin's law,

$$
h = \frac{2\sigma\cos\theta}{\rho gr}
$$

If $\theta > 90^\circ$ the liquid is pushed down.

## Implementation

- `_march(apex, slope_angle)` integrates outward from the axis with $\psi$ as the independent variable.
- `meniscus(radius, sigma, rho, theta_deg)` finds, by bracketing, the height at the axis for which the surface reaches the wall at the right angle, and returns the profile in metres.
- `jurin_height` and `capillary_length` evaluate the formulas above.
- `LIQUIDS` holds the properties and `TUBE_RADIUS` the drawn radius.

## Usage

```bash
python main.py                      # open the plot window
python main.py --no-show --output . # save the PNGs without opening a window
```

| Flag | Effect |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the PNGs in it |

## Output

![Menisci of water and mercury](meniscus_behavior.png)

![Capillary rise against tube radius](capillary_rise.png)

For the 2 mm tube the exact values are 6.83 mm for water and −2.41 mm for mercury. Jurin's law gives 7.44 mm and −2.80 mm.

## Related Notes

- [Surface Tension](../../../notes/fluid_mechanics/fluid_properties/surface_tension.md): cohesion, adhesion, meniscus shapes and the capillary rise equation.
- [Fluid Properties](../../../notes/fluid_mechanics/fluid_properties/README.md): overview of surface tension alongside the other fluid properties.
