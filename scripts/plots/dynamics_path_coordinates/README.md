# Path, Polar and Rotating-Frame Coordinates

This script draws the motion of particles in the coordinates that suit them: two braking cars along a line, a road bend and a projectile in normal–tangential components, a bead on a rotating rod in polar components, and a puck seen from a rotating turntable. The vectors are computed from the exact motions, not sketched.

## Overview

- Computes speed against distance for cars that brake from 50 and 60 km/h after a reaction time of 1 s, and the speed of the faster one where the slower one stops.
- Compares the normal acceleration in a bend entered directly and through a clothoid.
- Resolves gravity into $a_t$ along and $a_n$ normal to the path of a drag-free projectile (30 m/s at $50^\circ$) at four points and draws the osculating circle of radius $\rho = v^2/a_n$ at the first.
- Draws the unit vectors $`\mathbf{e}_r`$, $`\mathbf{e}_\theta`$ and the acceleration of a bead on a frictionless rod rotating at 3 rad/s, $r = r_0\cosh\omega t$, whose radial acceleration is zero.
- Transforms a puck sliding at constant velocity into a frame rotating at 0.6 rad/s and draws the Coriolis and centrifugal accelerations that bend its apparent path.
- Checks numerically that the relative acceleration in the rotating frame equals $-2\boldsymbol{\Omega} \times \mathbf{v}_{\mathrm{rel}} - \boldsymbol{\Omega} \times (\boldsymbol{\Omega} \times \mathbf{r})$.

## Mathematical Background

Along a line, constant deceleration $a$ gives $v^2 = v_0^2 - 2as$. Along a path, $`\mathbf{a} = \dot{v}\,\mathbf{e}_t + (v^2/\rho)\,\mathbf{e}_n`$. For the projectile $\mathbf{a} = -g\mathbf{j}$, so $`a_n = g\,|v_x|/v`$ and $\rho = v^3/(g|v_x|)$; at the apex $\rho = v_x^2/g$.

In polar coordinates,

```math
\mathbf{a} = (\ddot{r} - r\dot{\theta}^2)\,\mathbf{e}_r + (r\ddot{\theta} + 2\dot{r}\dot{\theta})\,\mathbf{e}_\theta
```

For the bead, $\dot{\theta} = \omega$ and $r = r_0\cosh\omega t$ give $\ddot{r} = r\omega^2$, so $a_r = 0$ and $a_\theta = 2\dot{r}\omega$: the rod pushes the bead sideways and nothing pushes it outward.

For a frame rotating at constant $\boldsymbol{\Omega}$ about a fixed origin, the absolute acceleration is $`\mathbf{a} = \mathbf{a}_{\mathrm{rel}} + 2\boldsymbol{\Omega} \times \mathbf{v}_{\mathrm{rel}} + \boldsymbol{\Omega} \times (\boldsymbol{\Omega} \times \mathbf{r})`$. The puck has $\mathbf{a} = \mathbf{0}$, so in the plane $`\mathbf{a}_{\mathrm{rel}} = -2\boldsymbol{\Omega} \times \mathbf{v}_{\mathrm{rel}} + \Omega^2\mathbf{r}`$.

## Implementation

- `braking_speed(x, v0)` and `stopping_distance(v0)` apply $v^2 = v_0^2 - 2as$ after the reaction distance; `road_curvature(s, transition)` gives the curvature of the bend.
- `projectile_state(t)` and `normal_tangential(v, a)` give the path components, unit vectors and radius of curvature; on a straight path the radius is infinite.
- `bead_state(t)` and `polar_acceleration(...)` give the polar coordinates, their rates and $a_r$, $a_\theta$.
- `puck_in_rotating_frame(t)` rotates the inertial straight-line path by $-\Omega t$; `rotating_frame_accelerations(r, v)` returns the Coriolis and centrifugal terms.
- `rotating_frame_check(n)` differentiates the rotating-frame path twice with `np.gradient` and returns the largest mismatch.
- `plot_stopping`, `make_figure`, `plot_road_curve` and `plot_rotating_frame` draw the figures.

## Usage

```bash
python main.py                          # print the results and show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

From 50 km/h the car stops after 25.95 m, where the one from 60 km/h still does 40.9 km/h. In the bend of 300 m radius at 80 km/h the normal acceleration is 1.65 m/s²; on a clothoid of 70 m it builds up at 0.52 m/s³. The projectile's radius of curvature is 142.7 m at launch and 37.9 m at the apex. At $t = 0.5$ s the bead is at $r = 0.235$ m with $a_r = 0$ and $a_\theta = 3.83$ m/s². The finite-difference relative acceleration of the puck matches the Coriolis and centrifugal terms to $2\times10^{-8}$ m/s².

![Speed against distance for two braking cars](stopping_distance.png)

![Projectile in normal-tangential and bead in polar components](dynamics_path_coordinates.png)

The component $a_t$ opposes the velocity on the way up, vanishes at the apex and aids it on the way down, while $a_n$ always points into the curve. The acceleration of the bead lies along $\mathbf{e}_\theta$ although the bead moves outward ever faster.

![Bend with and without a transition curve](road_curve.png)

![Puck seen from the ground and from the turntable](rotating_frame.png)

The straight inertial path appears curved to the right in the counterclockwise-rotating frame, bent by the Coriolis term.

## Related Notes

- [Kinematics of Particles](../../../notes/applied_mechanics/dynamics/kinematics_particles.md)
- [Kinetics of Particles](../../../notes/applied_mechanics/dynamics/kinetics_particles.md)
- [Rigid Body Kinematics](../../../notes/applied_mechanics/dynamics/rigid_body_kinematics.md)
