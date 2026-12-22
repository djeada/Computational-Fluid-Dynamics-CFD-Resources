# Flow Separation in a Boundary Layer

This script draws a schematic of boundary-layer separation: an attached layer that thickens downstream, a separation point, and a recirculation region under the separated shear layer. The velocity profiles are Pohlhausen quartics, and the streamlines follow from them by integration.

## Overview

- Takes a Pohlhausen velocity profile at every station, with a shape factor $\Lambda$ that falls from 0 at the leading edge to $-12$ at the separation point and below that afterwards.
- Integrates the profiles to a stream function, so that the streamlines conserve mass exactly.
- Draws the profile at five stations, the edge of the layer, the separation point and the recirculation region under the dividing streamline.
- The thickness, the outer speed and $\Lambda(x)$ are assumed, not computed. The figure is a schematic.

## Mathematical Background

### Laminar Boundary-Layer Growth

On a flat plate with zero pressure gradient the Blasius solution gives

```math
\delta(x) \approx \frac{5\,x}{\sqrt{Re_x}} = 5 \sqrt{\frac{\nu x}{U_\infty}},
\qquad Re_x = \frac{U_\infty x}{\nu}
```

so $\delta \propto \sqrt{x}$. The schematic uses this shape up to separation and lets the layer grow faster behind it.

### Velocity Profiles

With $\eta = y/\delta$ the Pohlhausen family is

```math
\frac{u}{U_e} = 2\eta - 2\eta^3 + \eta^4 + \frac{\Lambda}{6}\,\eta(1 - \eta)^3
```

Its slope at the wall is $2 + \Lambda/6$, which vanishes at $\Lambda = -12$. In Pohlhausen's method $\Lambda = \frac{\delta^2}{\nu}\frac{dU_e}{dx}$; here it is prescribed.

### Adverse Pressure Gradient

In the boundary layer the wall-normal pressure variation is negligible, and the outer flow sets $-\frac{1}{\rho}\frac{dp}{dx} = U_e \frac{dU_e}{dx}$. A decelerating outer flow ($dU_e/dx < 0$) therefore means an adverse pressure gradient:

$$
\frac{\partial p}{\partial x} > 0
$$

This removes momentum from the slow fluid near the wall.

### Separation Criterion

Separation of a steady 2D boundary layer occurs where the wall shear stress vanishes:

$$
\tau_w = \mu \left. \frac{\partial u}{\partial y}\right|_{y=0} = 0
$$

### Recirculation

Downstream of separation the wall shear stress changes sign and the flow next to the wall runs upstream:

$$
u(x, y) < 0 \quad \text{near the wall}
$$

The recirculation region is bounded above by the dividing streamline, drawn here as the separated shear layer.

## Implementation

- `shape_factor(x)`, `outer_speed(x)` and `boundary_layer_edge(x)` are the assumed inputs.
- `velocity(eta, factor)` is the Pohlhausen profile and `wall_slope(factor)` its slope at the wall.
- `stream_function(x, y)` is the exact integral of the profile, continued with the outer speed above the layer.
- `dividing_streamline(x)` finds the height below which the net flow is zero.
- `make_figure()` draws the picture.

## Usage

```bash
python main.py                          # open the figure window
python main.py --no-show --output out   # save flow_separation_boundary_layer.png into out/
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figure as a PNG |

## Output

Follow the profiles from left to right. The slope at the wall falls to zero at the red dot. Beyond it the fluid at the wall runs backward, and the outer flow is lifted over the recirculation region.

![Flow separation in a boundary layer](flow_separation_boundary_layer.png)

## Related Notes

- [Boundary Layers](../../../notes/fluid_mechanics/viscous_flow/boundary_layers.md)
- [Understanding Drag](../../../notes/fluid_mechanics/viscous_flow/drag.md)
