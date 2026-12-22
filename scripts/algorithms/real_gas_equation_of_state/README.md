# Ideal and Real Gases

Compares the ideal gas law with the van der Waals and Peng–Robinson equations and computes the density of the standard atmosphere.

## Overview

- Draws van der Waals isotherms of carbon dioxide above, at and below the critical temperature, with the liquid–vapour plateau from Maxwell's equal-area rule.
- Plots the compressibility factor of nitrogen, methane and carbon dioxide at 320 K from the Peng–Robinson equation.
- Plots temperature, density and pressure of a dry atmosphere with a constant lapse rate up to 11 km.

## Mathematical Background

With the molar volume $v$, the van der Waals equation and its constants are

$$
p = \frac{R_uT}{v - b} - \frac{a}{v^2},
\qquad a = \frac{27R_u^2T_c^2}{64p_c},
\qquad b = \frac{R_uT_c}{8p_c}
$$

Below $T_c$ the saturation pressure $p_s$ satisfies $`\int_{v_l}^{v_g}p\,dv = p_s(v_g - v_l)`$. The Peng–Robinson equation is solved as a cubic for $Z = pv/(R_uT)$, taking the largest root. In the atmosphere $p = p_0(1 - \Lambda z/T_0)^{g/(R\Lambda)}$.

## Implementation

- `GASES` holds critical temperature, critical pressure and acentric factor.
- `vdw_constants`, `vdw_pressure` and `vdw_volumes` implement the van der Waals gas; `vdw_saturation(t, a, b)` finds the plateau with `scipy.optimize.brentq`.
- `peng_robinson_z(p, t, gas)` returns the compressibility factor of the gas phase.
- `atmosphere(z)` returns temperature, pressure and density.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Isotherms of carbon dioxide](state_isotherms.png)

![Compressibility factor](state_compressibility.png)

![Standard atmosphere](state_atmosphere.png)

The curves are results of the equations of state, not measurements. Van der Waals gives 5.26 MPa for the vapour pressure of carbon dioxide at 280 K, about a quarter too high.

## Related Notes

- [Equation of State](../../../notes/fluid_mechanics/governing_equations/equation_of_state.md)
