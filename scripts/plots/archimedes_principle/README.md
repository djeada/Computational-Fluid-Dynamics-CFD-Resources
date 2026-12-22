# Archimedes' Principle Visualisation

This script draws a block in a tank of fluid with its weight and buoyant force, and computes the righting arm of a tilted barge.

## Overview

- Takes the object density (default 500 kg/m³), the fluid density (default 1000 kg/m³) and the object volume (default 1 m³) as command-line options. All three must be positive.
- Decides whether the block floats, and draws it at its equilibrium depth if it does or fully submerged if it does not.
- Draws the weight from the centre of gravity and the buoyant force from the centre of the displaced volume, with lengths proportional to the forces. The two arrows are drawn side by side so that both can be seen; in reality they lie on one line.
- Tilts a box-shaped barge (6 m wide, 3 m high, 1.5 m draft) by 15° and draws its centres of gravity and buoyancy and its metacentre.
- Plots the righting arm against the angle of heel for two heights of the centre of gravity. The options do not affect this figure.

## Mathematical Background

The weight is $W = \rho_{\text{obj}}Vg$, and the buoyant force is the weight of the displaced fluid, $`F_b = \rho_{\text{fluid}}V_{\text{sub}}\,g`$. If $\rho_{\text{obj}} \le \rho_{\text{fluid}}$ the object floats with

$$
\frac{V_{\text{sub}}}{V} = \frac{\rho_{\text{obj}}}{\rho_{\text{fluid}}}
$$

A floating box of width $B$ and draft $d$ has the metacentric height $GM = d/2 + B^2/(12d) - KG$. At the angle of heel $\varphi$ the righting arm $GZ$ is the horizontal distance from the centre of gravity to the centre of buoyancy. For small angles $GZ \approx GM\sin\varphi$.

## Implementation

- `buoyancy_state(object_density, fluid_density, object_volume, g)` returns `(weight, buoyant_force, floats, submerged_fraction)`.
- `heeled_barge(angle, beam, height, draft, kg)` turns the cross-section, finds the water level that keeps the displaced area unchanged, and returns the hull, both centres and the righting arm.
- `clip_below(polygon, level)` and `area_and_centroid(polygon)` find the submerged part of the hull exactly.
- `metacentric_height(beam, draft, kg)` evaluates $GM$.
- `plot_archimedes_principle` and `plot_stability` build the figures.

## Usage

```bash
python main.py                                  # 500 kg/m^3 block in water: floats
python main.py --object-density 2700            # aluminium block: sinks
python main.py --fluid-density 1025 --object-volume 0.5
python main.py --no-show --output .             # save the PNGs in the current directory
```

## Output

![Floating block with weight and buoyant force arrows](archimedes_principle.png)

With the defaults the block is half submerged, and both forces are 4,905 N. With `--object-density 2700` it sinks: its weight is 26,487 N and the buoyant force 9,810 N.

![A heeled barge and its righting arm](floating_stability.png)

With its centre of gravity 2 m above the keel, the barge rights itself up to 68°. At 2.9 m it cannot float upright.

## Related Notes

- [Hydrostatics](../../../notes/fluid_mechanics/fluid_statics/hydrostatics.md)
