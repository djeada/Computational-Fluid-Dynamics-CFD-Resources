# Sound Waves and the Mach Number

Draws the wavefronts of a source moving at different Mach numbers, the geometry of a sonic boom, and the errors made by treating air as incompressible.

## Overview

- Places six circular wavefronts of a source at rest, at $M = 0.6$, at $M = 1$ and at $M = 2$, with the tangent lines of the Mach cone.
- Draws the boom of an aircraft at $M = 1.5$ and 3 km altitude to scale, with the path of the sound that is heard first.
- Plots the density rise at a stagnation point, its estimate $M^2/2$, and the pressure rise that Bernoulli's equation misses.
- Prints the delay of the boom and the errors at four Mach numbers.

## Mathematical Background

A pulse of age $t$ has the radius $at$, and the source has moved on by $Mat$. For $M > 1$ the circles share tangents at the Mach angle $\sin\mu = 1/M$. In level flight at height $h$ the cone reaches the observer when the aircraft is $h\sqrt{M^2 - 1}$ past them. The speed of sound is taken as uniform.

The errors of incompressible theory follow from the isentropic relations:

$$
\frac{\rho_0}{\rho} = \left(1 + \frac{\gamma - 1}{2}M^2\right)^{1/(\gamma - 1)},
\qquad
\frac{p_0 - p}{\frac12\rho V^2} = \frac{2}{\gamma M^2}\left[\left(1 +
\frac{\gamma - 1}{2}M^2\right)^{\gamma/(\gamma - 1)} - 1\right]
$$

## Implementation

- `mach_angle(mach)` and `boom(mach, height, sound_speed)` give the cone and the delay.
- `density_rise(mach)` and `pressure_factor(mach)` are the two relations above.
- `plot_wavefronts`, `plot_boom` and `plot_compressibility` draw the figures.

## Usage

```bash
python main.py                      # show the figures
python main.py --no-show --output . # save them in the current directory
```

## Output

![Wavefronts of a moving source](sound_wavefronts.png)

![Geometry of a sonic boom](sonic_boom.png)

The boom is heard $6.58\ \mathrm{s}$ after the aircraft has passed overhead, when it is $3354\ \mathrm{m}$ away.

![Errors of incompressible theory](compressibility_error.png)

## Related Notes

- [Speed of Sound and Mach Number](../../../notes/fluid_mechanics/compressible_flow/speed_of_sound.md)
- [Thermodynamics of Compressible Flow](../../../notes/fluid_mechanics/compressible_flow/thermodynamics.md)
