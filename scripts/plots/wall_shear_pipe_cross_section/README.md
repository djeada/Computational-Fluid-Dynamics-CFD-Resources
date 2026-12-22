# Wall Shear in Pipe Cross-Section

This script plots fully developed laminar (Hagen-Poiseuille) flow in a circular pipe, with velocity arrows that follow the parabolic profile $u(r) = u_{max}(1 - (r/R)^2)$ next to the shear stress, which grows linearly from the axis to the wall. The view is a lengthwise cut through the pipe.

## Overview

- Draws velocity arrows across a pipe of 20 mm diameter carrying an oil of 0.1 Pa s at 1 m/s on the axis.
- Plots the magnitude of the shear stress $\mu|du/dr|$ over the same diameter and marks its value at the wall, 20 Pa.

## Mathematical Background

### Hagen-Poiseuille Velocity Profile

For fully developed, incompressible laminar flow driven by a pressure drop $\Delta p$ over a length $L$, the axial velocity at radius $r$ is

$$
u(r) = \frac{\Delta p}{4\mu L}(R^2 - r^2)
$$

where $\mu$ is the dynamic viscosity and $R$ the pipe radius.

### Maximum Velocity

The velocity is largest on the centreline ($r = 0$):

```math
u_{max} = \frac{\Delta p\, R^2}{4\mu L}
```

so the profile can be written as $u(r) = u_{max}\left(1 - (r/R)^2\right)$, which is the form the script uses.

### Wall Shear Stress

The velocity gradient $du/dr = -2u_{max}r/R^2$ is zero on the centreline and steepest at the wall, so the shear stress is largest there:

```math
\tau_w = -\mu
\frac{du}{dr}\bigg|_{r=R} = \frac{2\mu u_{max}}{R} = \frac{\Delta p\, R}{2L}
```

### No-Slip Condition

$$
u(R) = 0
$$

## Implementation

- `poiseuille_velocity(r, pipe_radius, max_velocity)` returns $u(r)$.
- `shear_stress(r, pipe_radius, max_velocity, viscosity)` returns $2\mu u_{max}|r|/R^2$.
- `plot_wall_shear(pipe_radius, max_velocity, viscosity, n_radii)` draws both panels; `PIPE_RADIUS`, `MAX_VELOCITY` and `VISCOSITY` are the defaults.

## Usage

```bash
python main.py                      # open the figure in a window
python main.py --no-show --output . # save wall_shear_pipe_cross_section.png without opening a window
```

| Flag | Description |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figure there as a PNG |

## Output

The velocity is largest on the axis and zero at the wall. The shear stress is zero on the axis, where the profile is flat, and largest at the wall.

![Velocity and shear stress across a pipe](wall_shear_pipe_cross_section.png)

## Related Notes

- [Pipe Flow](../../../notes/fluid_mechanics/internal_flow/pipes.md)
- [Viscosity](../../../notes/fluid_mechanics/fluid_properties/viscosity.md)
- [Navier-Stokes Equations](../../../notes/fluid_mechanics/governing_equations/navier_stokes.md)
