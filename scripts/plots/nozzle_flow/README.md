# Converging-Diverging Nozzle Flow

This script computes quasi-one-dimensional flow through a converging-diverging (de Laval) nozzle whose exit area is twice the throat area, from the subsonic regime through a normal shock in the diverging part to the shock-free design condition.

## Overview

- Inverts the isentropic area–Mach relation on its subsonic and supersonic branches.
- Finds the three critical back pressures of the nozzle and the position of the normal shock between the first two.
- Draws the Mach number and streamlines at the design condition, the speed, density and mass flux against Mach number, the Mach number and pressure along the nozzle for four back pressures, and the mass flow against back pressure for a converging and a converging-diverging nozzle.
- Prints the exit Mach numbers, the critical pressures and one shock position.

## Mathematical Background

The upper wall is the parabola $h(x) = h_t\left[1 + (x - 1)^2\right]$ with $h_t = 0.4$, and the lower wall is flat. With unit depth the area is $h$. In isentropic flow of a perfect gas

$$
\frac{A}{A^*} = \frac{1}{M}\left[\frac{2}{\gamma+1}\left(1 +
\frac{\gamma-1}{2}M^2\right)\right]^{\frac{\gamma+1}{2(\gamma-1)}}
$$

A normal shock at $M_1$ lowers the total pressure from $p_{01}$ to $p_{02}$ and enlarges the sonic area so that $`p_{01}A_1^* = p_{02}A_2^*`$. For a given back pressure the script searches for the $`M_1`$ at which the subsonic flow behind the shock reaches the exit with $`p_e = p_b`$. If the back pressure is too high for a sonic throat, $`A^*`$ follows from the exit state instead.

The streamlines are lines of constant $y/h$. In the quasi-one-dimensional model the Mach number is uniform over each cross-section.

## Implementation

- `nozzle_height(x)` gives the wall; `X_THROAT`, `H_THROAT` and `AREA_RATIO` set its shape.
- `area_ratio(mach)` and `mach_from_area_ratio(ratio, supersonic)` are the area–Mach relation and its inverse by bisection, element by element. Ratios below one raise a `ValueError`.
- `shock_mach`, `shock_pressure` and `shock_total_pressure` are the normal-shock relations.
- `critical_pressures(exit_ratio)`, `shock_position(back, exit_ratio)`, `nozzle_state(x, back)` and `mass_flow(back, exit_ratio)` describe the nozzle at any back pressure, given as a fraction of $p_0$.

## Usage

```bash
python main.py                      # show the figures
python main.py --no-show --output . # save them in the current directory
```

## Output

![Mach number and streamlines at the design condition](nozzle_flow.png)

The gas enters at $M = 0.31$, is sonic in the throat and leaves at $M = 2.20$.

![Mass flux and area ratio against Mach number](nozzle_area_mach.png)

![Mach number and pressure for four back pressures](nozzle_regimes.png)

The critical back pressures are $0.937$, $0.513$ and $0.094$ of $p_0$. At $0.80$ a shock stands where $M = 1.66$ and $A/A_t = 1.30$.

![Mass flow against back pressure](nozzle_mass_flow.png)

## Related Notes

- [Isentropic Flow](../../../notes/fluid_mechanics/compressible_flow/isentropic_flow.md)
- [Speed of Sound and Mach Number](../../../notes/fluid_mechanics/compressible_flow/speed_of_sound.md)
- [Continuity Equation](../../../notes/fluid_mechanics/governing_equations/continuity.md)
