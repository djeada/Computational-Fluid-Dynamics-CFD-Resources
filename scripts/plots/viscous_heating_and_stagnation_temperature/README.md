# Viscous Heating, Stagnation Temperature and the Péclet Number

Plots three exact results of the energy equation: the heating of an oil film by friction, the warming of a stream brought to rest, and the thin layer that forms when convection opposes conduction.

## Overview

- Computes the temperature in plane Couette flow of an oil for three speeds, and for three Brinkman numbers with walls at different temperatures.
- Plots $V^2/2c_p$ for air and water over three decades of speed.
- Plots the steady temperature between two fixed values in a stream, for Péclet numbers from 0 to 50.

## Mathematical Background

The dissipation in Couette flow is $\Phi = \mu(U/h)^2$. With walls at equal temperature, and with the upper wall hotter by $\Delta T$ and $Br = \mu U^2/(k\Delta T)$,

```math
T - T_w = \frac{\Phi}{2k}\, y(h - y),
\qquad \frac{T - T_{cold}}{\Delta T} = \frac{y}{h} + \frac{Br}{2}
\frac{y}{h}\left(1 - \frac{y}{h}\right)
```

The stagnation temperature rise is $V^2/(2c_p)$. Steady convection and conduction in one dimension give $`(e^{Pe\,x/L} - 1)/(e^{Pe} - 1)`$ with $Pe = UL/\alpha$.

## Implementation

- `dissipation`, `heating` and `couette_temperature` cover the oil film.
- `stagnation_rise(speed, cp)` and `convection_conduction(s, peclet)` are the other two formulas. The latter is written with negative exponents so that large Péclet numbers do not overflow.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Temperature in an oil film](energy_viscous_heating.png)

![Stagnation temperature rise](energy_stagnation_temperature.png)

![Convection against conduction](energy_peclet_number.png)

For the default oil film the dissipation is 4.64 MW/m³ and the highest temperature rise 1.0 K.

## Related Notes

- [Energy Equation](../../../notes/fluid_mechanics/governing_equations/energy.md)
