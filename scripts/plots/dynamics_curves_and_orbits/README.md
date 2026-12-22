# Curves and Orbits

This script applies Newton's second law to two motions on curved paths: a car in a banked bend and a body launched horizontally from an altitude of 400 km. It computes the range of speeds at which the car does not slide, and integrates the fall, circle, ellipse and escape of the launched body.

## Overview

- Draws the forces on a 1500 kg car to scale at the highest safe speed in a bend of 150 m radius banked at $20^\circ$, with a friction coefficient of 0.3.
- Computes the lowest, the friction-free and the highest speed against the bank angle.
- Integrates the motion under the gravity of the Earth for four launch speeds, stopping at the ground.
- Prints eccentricity, semi-major axis and the smallest and largest distance reached.

## Mathematical Background

On the point of sliding, the force of the road leans from its normal by the angle of friction $\phi = \tan^{-1}\mu$, so

$$
v_{\min}^2 = Rg\tan(\beta - \phi),
\qquad v_{\max}^2 = Rg\tan(\beta + \phi)
$$

A body under gravity obeys $`\ddot{\mathbf{r}} = -GM\,\mathbf{r}/r^3`$. After a horizontal launch at $r$ with speed $v$ and $q = v^2r/GM$, the eccentricity is $|q - 1|$ and the semi-major axis $r/(2 - q)$. The period is $2\pi\sqrt{a^3/GM}$.

## Implementation

- `bend_speeds(bank_deg, mu)` returns both limits; the lower is zero where the car can stand still, the upper infinite where $\beta + \phi \ge 90^\circ$.
- `bend_forces(speed)` returns the normal force and the friction needed at any speed.
- `circular_speed`, `orbit_elements` and `orbit_period` evaluate the closed forms.
- `fly_orbit(v, duration)` integrates with `solve_ivp` (DOP853) and a terminal event at the surface.
- `plot_banked_bend` and `plot_orbits` draw the figures.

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

On the $20^\circ$ bank the car is safe between 9.2 and 33.1 m/s and needs no friction at 23.1 m/s; on the flat the limit is 21.0 m/s. At 400 km altitude the circular speed is 7673 m/s with a period of 5545 s. At 6000 m/s the body hits the ground after 486 s; at 9000 m/s it reaches 14 929 km from the centre.

![Forces on a car in a banked bend and the range of safe speeds](banked_bend.png)

![Four horizontal launches from the same point](orbits.png)

## Related Notes

- [Kinetics of Particles](../../../notes/applied_mechanics/dynamics/kinetics_particles.md)
- [Kinematics of Particles](../../../notes/applied_mechanics/dynamics/kinematics_particles.md)
