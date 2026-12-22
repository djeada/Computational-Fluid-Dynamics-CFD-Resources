# Shock Waves and Expansion Fans

Computes normal shocks, oblique shocks and Prandtl–Meyer expansion fans in air from their exact relations, together with the steepening of a smooth pressure pulse into a shock.

## Overview

- Follows a one-metre pressure pulse, 20% above atmospheric at its crest, until its front becomes vertical.
- Plots the jumps in pressure, temperature and density across a normal shock, the total pressure that is left, and the Mach number behind it.
- Draws the $\theta$–$`\beta`$–$`M`$ diagram with weak and strong branches for four Mach numbers and the line of maximum deflection.
- Maps the pressure and draws streamlines for Mach 2 flow over a 10° wedge and around a 10° corner.

## Mathematical Background

Across a normal shock

$$
\frac{\rho_2}{\rho_1} = \frac{(\gamma + 1) M_1^2}{(\gamma - 1) M_1^2 + 2},
\qquad \frac{p_2}{p_1} = 1 + \frac{2\gamma}{\gamma + 1}\left(M_1^2 - 1\right)
$$

An oblique shock at the wave angle $\beta$ is a normal shock at $M_1\sin\beta$ and turns the flow by

$$
\tan\theta = 2\cot\beta \frac{M_1^2 \sin^2\beta - 1}{M_1^2 (\gamma + \cos 2\beta) + 2}
$$

An expansion by the angle $\theta$ satisfies $\nu(M_2) = \nu(M_1) + \theta$ with the Prandtl–Meyer function

$$
\nu(M) = \sqrt{\frac{\gamma + 1}{\gamma - 1}} \arctan
\sqrt{\frac{\gamma - 1}{\gamma + 1}\left(M^2 - 1\right)} - \arctan \sqrt{M^2 - 1}
$$

In a wave running into still air, a point with gas speed $u$ travels at $a + u = a_0 + \frac{\gamma + 1}{2}u$. The front becomes vertical after the time $1/\max\left(-\partial(a + u)/\partial x\right)$.

## Implementation

- `normal_shock(mach)` returns the jumps as a dictionary; `rayleigh_pitot(mach)` the reading of a pitot tube.
- `turning_angle`, `maximum_turning` and `wave_angle(theta, mach, strong)` handle the $\theta$–$`\beta`$–$`M`$ relation. `wave_angle` raises a `ValueError` for a detached shock. `oblique_shock` combines them with the jumps.
- `prandtl_meyer(mach)` and `mach_after_expansion(mach, theta)` describe the fan, and `fan_mach(angle, mach, turn)` gives the Mach number at any polar angle around the corner.
- `pulse_speed`, `pulse` and `breaking_time` describe the steepening wave. The solution is exact up to the breaking time and is not drawn beyond it.

## Usage

```bash
python main.py                      # show the figures
python main.py --no-show --output . # save them in the current directory
```

## Output

![A pulse steepening into a shock](shock_steepening.png)

The front is vertical after $5.9\ \mathrm{ms}$ and $2.0\ \mathrm{m}$ of travel.

![Jumps across a normal shock](normal_shock_jumps.png)

![Wave angle against deflection](theta_beta_mach.png)

At $M = 2$ a deflection of 10° is possible with a shock at 39.3° (weak) or 83.7° (strong), and the largest deflection is 22.97°.

![Mach 2 flow over a wedge and around a corner](wedge_and_corner.png)

## Related Notes

- [Shock Waves and Expansion Fans](../../../notes/fluid_mechanics/compressible_flow/shock_waves.md)
