# Bernoulli's Equation at Work: Venturi, Siphon and Pitot Tube

Applies the Bernoulli equation to a Venturi meter, a siphon and a Pitot tube and plots pressure and speed along the way.

## Overview

- Computes the flow through a 100/50 mm Venturi meter from a pressure difference of 20 kPa and plots bore, speed and pressure along the axis.
- Draws a siphon and the absolute pressure along its tube, with the vapour pressure as the limit.
- Plots the error of the incompressible Pitot formula against Mach number.

## Mathematical Background

```math
V_1 = \sqrt{\frac{2\,\Delta p}{\rho\left[(D_1/D_2)^4 - 1\right]}},
\qquad p(z) = p_{atm} - \rho g(z + H)
```

for the meter and for a siphon of constant bore with its outlet $H$ below the surface. With the isentropic stagnation pressure, the Pitot formula reads too high by the factor

$$
\sqrt{\frac{2}{\gamma M^2}\left[\left(1 + \frac{\gamma - 1}{2}M^2\right)^{\gamma/(\gamma-1)} - 1\right]}
$$

## Implementation

- `venturi_speed` and `venturi_diameter` describe the meter.
- `siphon_path(crest, outlet, width)` returns the shape of the tube and `siphon_pressure(z, outlet)` the pressure.
- `pitot_reading(mach, gamma)` returns the indicated over the true speed.
- Friction is left out throughout.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Venturi meter](bernoulli_venturi.png)

![Siphon](bernoulli_siphon.png)

![Pitot error](bernoulli_pitot_error.png)

The meter passes 12.84 L/s, the pressure at the siphon's crest is 52.4 kPa absolute, and the Pitot formula is 1.1% too high at Mach 0.3.

## Related Notes

- [Bernoulli's Equation](../../../notes/fluid_mechanics/inviscid_flow/bernoulli.md)
