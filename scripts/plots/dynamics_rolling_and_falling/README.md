# Rolling and Falling Bodies

This script solves five small problems of rigid-body motion with closed formulas: the velocities in a rolling wheel, round bodies on a slope, a bowling ball that slides before it rolls, a body in a vertical loop and a rod that swings down about its end.

## Overview

- Draws the velocities of a rolling wheel about its instantaneous centre and the paths of three of its points.
- Computes the acceleration of a hoop, a cylinder and a ball against the slope, including slipping, for a friction coefficient of 0.3.
- Follows a bowling ball released without spin until it rolls.
- Finds where a frictionless body leaves the track of a loop, its flight afterwards and the push of the track.
- Computes the acceleration along a hinged rod at release and the force in the hinge as it falls.

## Mathematical Background

A round body with $I_G = \kappa mR^2$ on a slope $\theta$ rolls with $a = g\sin\theta/(1 + \kappa)$ as long as $\tan\theta \le \mu(1 + \kappa)/\kappa$, and slips with $a = g(\sin\theta - \mu\cos\theta)$ beyond. A ball released sliding at $v_0$ rolls once $v = v_0/(1 + \kappa)$.

For a body released at the height $h$, the push of the loop at the angle $\varphi$ from the bottom is

$$
\frac{N}{mg} = \frac{2h}{R} - 2 + 3\cos\varphi
$$

A rod hinged at its end and released level has, after turning by $\varphi$, $\alpha = 3g\cos\varphi/(2L)$ and $\omega^2 = 3g\sin\varphi/L$. The force in the hinge is $\tfrac52mg\sin\varphi$ along the rod and $\tfrac14mg\cos\varphi$ across it.

## Implementation

- `wheel_velocity(x, y)` gives the velocity at a position relative to the point of contact.
- `slope_motion(angle_deg, kappa, mu)` and `slip_angle(kappa, mu)` cover rolling and slipping; `SHAPES` holds $\kappa$ for the three bodies.
- `bowling_ball(t)` and `rolling_start()` give the speeds and the time at which rolling begins.
- `loop_force`, `loop_end` and `flight_after_leaving` describe the loop; heights are in units of $R$.
- `falling_rod(angle_deg)` returns $\omega$, $\alpha$ and the two components of the force in the hinge.
- `plot_wheel`, `plot_friction`, `plot_loop` and `plot_rod` draw the figures.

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

On $25^\circ$ the hoop, cylinder and ball accelerate at 2.07, 2.76 and 2.96 m/s²; they slip beyond $31.0^\circ$, $42.0^\circ$ and $46.4^\circ$. The bowling ball rolls after 2.91 s and 20.0 m at 5.71 m/s. Released from $2.2R$, the body leaves the loop at $143.1^\circ$; from $2.5R$ it just gets round. The hinge of the rod carries 7.36 N at release and 73.58 N at the bottom.

![Velocities and paths in a rolling wheel](rolling_wheel.png)

![Rolling and slipping on a slope, and the bowling ball](rolling_friction.png)

![Paths and track force in a vertical loop](loop.png)

![Acceleration along a falling rod and the force in its hinge](falling_rod.png)

## Related Notes

- [Rigid Body Kinetics](../../../notes/applied_mechanics/dynamics/rigid_body_kinetics.md)
- [Rigid Body Kinematics](../../../notes/applied_mechanics/dynamics/rigid_body_kinematics.md)
- [Work and Energy Methods](../../../notes/applied_mechanics/dynamics/work_energy.md)
