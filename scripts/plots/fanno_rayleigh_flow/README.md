# Fanno and Rayleigh Flow

Computes duct flow with friction (Fanno) and with heat addition (Rayleigh), shows both on a temperature–entropy diagram, and solves a compressed-air pipe and a combustor up to the point of choking.

## Overview

- Evaluates the property ratios of both flows relative to the sonic state and inverts them on the subsonic or supersonic branch.
- Draws both lines on a temperature–entropy diagram, and the two lines through one Mach 2 state with the normal shock between their crossing points.
- Plots Mach number and pressure along pipes of 8, 13.25 and 20 m fed from the same reservoir.
- Plots temperatures, Mach number and total pressure of a combustor stream as heat is added until it chokes.

## Mathematical Background

Fanno flow keeps $\rho V$ and the total temperature:

```math
\frac{f_D L^*}{D} = \frac{1 - M^2}{\gamma M^2} + \frac{\gamma + 1}{2\gamma}
\ln\left[\frac{(\gamma + 1) M^2}{2 + (\gamma - 1) M^2}\right],
\qquad \frac{T}{T^*} = \frac{\gamma + 1}{2 + (\gamma - 1) M^2}
```

Rayleigh flow keeps $\rho V$ and $p + \rho V^2$:

```math
\frac{p}{p^*} = \frac{1 + \gamma}{1 + \gamma M^2},
\qquad \frac{T}{T^*} = M^2 \left(\frac{1 + \gamma}{1 + \gamma M^2}\right)^2
```

The heat added follows from the total temperature, $q = c_p(T_{02} - T_{01})$, and the entropy from $`(s - s^*)/R = \frac{\gamma}{\gamma - 1}\ln(T/T^*) - \ln(p/p^*)`$.

## Implementation

- `fanno(mach)` and `rayleigh(mach)` return dictionaries of ratios to the sonic state.
- `invert(relation, key, value, supersonic)` finds the Mach number for a given ratio with `scipy.optimize.brentq`.
- `pipe_profile(inlet_mach, length)` gives position, Mach number and pressure along the pipe, and raises a `ValueError` for a pipe longer than its choking length.
- `heated_mach(mach, heat, total_temperature)` and `maximum_heat(mach, total_temperature)` describe the combustor.
- `FRICTION` is $f_D/D$, and `T0` and `P0` are the reservoir of the pipe.

## Usage

```bash
python main.py                      # show the figures
python main.py --no-show --output . # save them in the current directory
```

## Output

![Fanno and Rayleigh lines](fanno_rayleigh_ts.png)

![A normal shock joins the two crossing points of the lines](shock_on_both_lines.png)

![Mach number and pressure along three pipes](fanno_pipe.png)

Air entering at $M = 0.3$ chokes after $13.25\ \mathrm{m}$. A pipe of $20\ \mathrm{m}$ lowers the entry Mach number to $0.256$.

![A combustor heated until it chokes](rayleigh_heating.png)

## Related Notes

- [Fanno and Rayleigh Flow](../../../notes/fluid_mechanics/compressible_flow/rayleigh_fanno.md)
- [Shock Waves and Expansion Fans](../../../notes/fluid_mechanics/compressible_flow/shock_waves.md)
