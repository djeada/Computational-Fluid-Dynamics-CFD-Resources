# Froude Number and Dynamic Similarity

This script plots the length-based Froude number of ships against speed, the collapse of the drag of four spheres onto one curve, and the size at which each force begins to matter.

## Overview

- Computes $Fr = U/\sqrt{gL}$ for speeds from 0 to 10 m/s and hulls of 5, 10, 15 and 20 m, and marks the speed at which each reaches hull speed.
- Draws reference lines at hull speed, $Fr = 1/\sqrt{2\pi} \approx 0.40$, and at $Fr = 1$, a rough threshold for planing.
- Computes the drag of four spheres in air, water and glycerin from a standard fit to measurements, and plots it in physical and in dimensionless form.
- Plots the Reynolds, Weber and Bond numbers and $Fr^2$ against size for water moving at 1 m/s, and marks where each equals one.

## Mathematical Background

A ship moving at speed $U$ makes deep-water waves of length $\lambda = 2\pi U^2/g$. Setting $\lambda = L$ gives the hull speed $Fr = 1/\sqrt{2\pi}$, equivalent to the rule of thumb $V \approx 1.34\sqrt{L_{\text{ft}}}$ knots. For the plotted lengths it is 2.8, 4.0, 4.8 and 5.6 m/s. These length-based thresholds are indicative only. The change at $U/\sqrt{gh} = 1$ in open channels belongs to the Froude number based on depth, which is not plotted.

The drag coefficient of a smooth sphere depends on $Re = \rho VD/\mu$ only. The script uses the Schiller–Naumann fit,

```math
C_D = \frac{24}{Re}\left(1 + 0.15\, Re^{0.687}\right) \quad (Re < 1000),
\qquad C_D = 0.44 \quad (1000 < Re < 2\times10^5)
```

The force ratios are $Re = \rho VL/\mu$, $We = \rho V^2L/\sigma$, $Fr^2 = V^2/(gL)$ and $Bo = \rho gL^2/\sigma$.

## Implementation

- `froude_number(velocity, g, length)` returns $U/\sqrt{gL}$ for scalars or arrays.
- `sphere_drag_coefficient(re)` and `sphere_drag(speed, diameter, rho, mu)` evaluate the drag; `SPHERES` lists the four cases.
- `force_ratios(length, speed)` returns the four ratios for water.
- `plot_froude_number_vs_velocity`, `plot_similarity` and `plot_size_and_forces` build the figures.

## Usage

```bash
python main.py                          # open the figure window
python main.py --no-show --output out   # save the PNGs into out/
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the PNGs in it |

## Output

![Froude number vs. velocity](froude_number.png)

![Drag of four spheres in physical and dimensionless form](dynamic_similarity.png)

![Ratios of forces against size](size_and_forces.png)

At 1 m/s in water, inertia equals viscosity at 1 µm, surface tension at 73 µm and gravity at 10 cm. Gravity equals surface tension at 2.7 mm.

## Related Notes

- [Dimensionless Numbers](../../../notes/fluid_mechanics/dimensions.md)
- [Navier–Stokes Equations](../../../notes/fluid_mechanics/governing_equations/navier_stokes.md)
- [Wave Loading](../../../notes/applied_mechanics/fluid_loading/wave_loading.md)
