# Thermodynamics of a Flowing Gas

Computes how the total enthalpy of an air stream divides into thermal and kinetic energy, compares an ideal with a real compressor, and shows where the assumption of constant specific heats fails.

## Overview

- Plots the thermal and kinetic share of the total enthalpy up to Mach 5.
- Draws a compression from 101 to 1013 kPa on a temperature–entropy diagram, once isentropic and once with a given exit temperature of 600 K. The path of the real process is unknown and drawn as a dashed line.
- Plots $c_p$ and $\gamma$ of air from 150 to 2000 K, with molecular vibration included.
- Prints the ideal exit temperature with constant and with variable $c_p$.

## Mathematical Background

The thermal share of the total enthalpy is $T/T_0 = \left(1 + \frac{\gamma - 1}{2}M^2\right)^{-1}$. The entropy relative to the compressor inlet is

$$
s - s_1 = c_p \ln \frac{T}{T_1} - R \ln \frac{p}{p_1}
$$

The specific heat of a diatomic gas is $\frac72 R$ plus the contribution of a harmonic oscillator with the characteristic temperature $\Theta$:

$$
\frac{c_p}{R} = \frac72 + \sum_i x_i \left(\frac{\Theta_i}{T}\right)^2
\frac{e^{-\Theta_i/T}}{\left(1 - e^{-\Theta_i/T}\right)^2}
$$

Air is taken as 79% nitrogen ($\Theta = 3371\ \mathrm{K}$) and 21% oxygen ($\Theta = 2256\ \mathrm{K}$). Dissociation is not included.

## Implementation

- `vibrational_cv(temperature, theta)`, `cp_over_r(temperature, composition)` and `gamma_of(temperature, composition)` give the specific heats.
- `isentropic_temperature(start, pressure_ratio, constant)` uses the closed formula for constant $c_p$, and otherwise solves $`\int c_p\,dT/(RT) = \ln(p_2/p_1)`$ numerically.
- `entropy(temperature, pressure_ratio)` is measured from the compressor inlet.

## Usage

```bash
python main.py                      # show the figures
python main.py --no-show --output . # save them in the current directory
```

## Output

![Energy budget against Mach number](energy_split.png)

![Ideal and real compressor](compressor_ts.png)

The ideal compressor delivers air at $556.3\ \mathrm{K}$ with constant $c_p$ and at $551.6\ \mathrm{K}$ with vibration included.

![Specific heat and gamma of air](specific_heats.png)

## Related Notes

- [Thermodynamics of Compressible Flow](../../../notes/fluid_mechanics/compressible_flow/thermodynamics.md)
