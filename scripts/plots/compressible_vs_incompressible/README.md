# Compressible vs. Incompressible Duct Flow

This script follows air through a 13 m pipe with wall friction, once with its true density changes (Fanno flow) and once with constant density, to show how the compressible stream accelerates while its pressure falls ever faster.

## Overview

- Starts both models from the same inlet state, $M = 0.3$, $300\ \mathrm{K}$ and $200\ \mathrm{kPa}$, in a pipe of $5\ \mathrm{cm}$ diameter with Darcy friction factor $0.02$.
- Solves the Fanno relation for the Mach number at 600 stations. The pipe is just shorter than its choking length of $13.25\ \mathrm{m}$.
- Maps the speed in the pipe for both models on one colour scale and plots the mean speed and the pressure.
- Prints speed, pressure and density at both ends.

The mean speeds and pressures are solutions of the equations below. The shape of the velocity profile across the pipe is not computed: it is an assumed one-seventh power law, scaled to the mean speed.

## Mathematical Background

In adiabatic flow with friction, the distance to the point where $M = 1$ is

$$
\frac{f_D L^*}{D} = \frac{1 - M^2}{\gamma M^2} + \frac{\gamma + 1}{2\gamma}
\ln\left[\frac{(\gamma + 1) M^2}{2 + (\gamma - 1) M^2}\right]
$$

At the distance $x$ from the inlet the remaining length is $f_D L_1^*/D - f_D x/D$, which gives $M(x)$. The total temperature is constant, so $T = T_0/(1 + \frac{\gamma - 1}{2}M^2)$ and $V = M\sqrt{\gamma R T}$. Continuity gives $\rho = \rho_1 V_1/V$, and the gas law the pressure.

At constant density the speed is constant and the pressure falls linearly (Darcy–Weisbach): $p = p_1 - f_D \frac{x}{D} \frac12\rho V^2$.

The power-law profile $u \propto (1 - r/R)^{1/7}$ has a peak of $60/49 = 1.22$ times its mean.

## Implementation

- `fanno_length(mach)` is the relation above and `fanno_mach(friction_length)` its subsonic inverse by bisection. It raises a `ValueError` if the pipe is longer than its choking length.
- `compressible_flow(x)` and `incompressible_flow(x)` return speed, pressure and density.
- `profile(r)` is the assumed velocity profile and `make_figure()` draws the panels.
- The constants at the top of `main.py` set the pipe and the inlet state.

## Usage

```bash
python main.py                      # show the figure
python main.py --no-show --output . # save it in the current directory
```

## Output

![Speed and pressure along the pipe for both models](compressible_vs_incompressible.png)

The constant-density stream keeps its $104\ \mathrm{m/s}$ and loses $66\ \mathrm{kPa}$. The compressible stream reaches $256\ \mathrm{m/s}$ and loses $126\ \mathrm{kPa}$.

## Related Notes

- [Fanno and Rayleigh Flow](../../../notes/fluid_mechanics/compressible_flow/rayleigh_fanno.md)
- [Speed of Sound and Mach Number](../../../notes/fluid_mechanics/compressible_flow/speed_of_sound.md)
- [Pressure and Compressibility](../../../notes/fluid_mechanics/fluid_properties/pressure_and_compressibility.md)
- [Continuity Equation](../../../notes/fluid_mechanics/governing_equations/continuity.md)
