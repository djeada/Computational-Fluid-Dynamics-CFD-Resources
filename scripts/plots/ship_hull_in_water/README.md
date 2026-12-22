# Ship Hull in Water

This script draws a side view of a ship hull and the waves it makes at three Froude numbers $Fr = U/\sqrt{gL}$. The wavelength is tied to the speed by the deep-water dispersion relation, so the figure shows how many waves fit along the hull.

## Overview

- Draws a stylised hull of length $L = 10$ m with the bow at $x = 0$, once for each wavelength of 4, 6 and 10 m.
- Computes the ship speed whose transverse waves have that length, and the Froude number, and writes both above the hull.
- Draws calm water ahead of the bow, a crest at the bow and a train of waves behind it. The height of the waves is illustrative and does not decay as it would in reality.

## Mathematical Background

A deep-water wave of length $\lambda$ travels at $c = \sqrt{g\lambda/2\pi}$. The transverse waves of a ship stay in step with the hull, so $c = U$ and

```math
U = \sqrt{\frac{g\lambda}{2\pi}},
\qquad \frac{\lambda}{L} = 2\pi\, Fr^2
```

When $\lambda = L$, at $Fr = 1/\sqrt{2\pi} \approx 0.40$, the hull sits in the trough between two crests. This is the classical hull speed, beyond which wave-making resistance rises steeply.

## Implementation

- `ship_speed_from_wavelength(wavelength, g)` returns $\sqrt{g\lambda/2\pi}$, and `froude_number(speed, length, g)` returns $U/\sqrt{gL}$.
- `draw_ship_hull_and_waves(hull_length, wavelengths, amplitude)` draws one panel per wavelength.
- Constants: `HULL_LENGTH`, `WAVE_LENGTHS` and `WAVE_AMPLITUDE`, all in metres.

## Usage

```bash
python main.py                      # open the figure in a window
python main.py --no-show --output . # save the PNGs without opening a window
```

| Flag | Description |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figure there as a PNG |

## Output

![Ship hull in water](ship_hull_in_water.png)

The three speeds are 2.5, 3.1 and 4.0 m/s, with Froude numbers of 0.25, 0.31 and 0.40. The hull carries 2.5, 1.7 and 1.0 waves.

## Related Notes

- [Dimensionless Numbers](../../../notes/fluid_mechanics/dimensions.md)
- [Fluid Loading](../../../notes/applied_mechanics/fluid_loading/intro.md)
- [Wave Loading](../../../notes/applied_mechanics/fluid_loading/wave_loading.md)
- [Drag](../../../notes/fluid_mechanics/viscous_flow/drag.md)
