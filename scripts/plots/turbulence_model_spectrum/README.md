# Model Spectrum of Turbulence

Evaluates Pope's model energy spectrum of isotropic turbulence and derives from it which eddies dissipate the energy, how many grid points a direct numerical simulation needs, and how fine the filter of a large-eddy simulation must be.

## Overview

- Determines the two free constants of the spectrum from the kinetic energy and the dissipation rate, at each Reynolds number.
- Draws the spectrum in Kolmogorov units and the distribution of energy and dissipation over the scales.
- Estimates the grid, the number of time steps and the run time of a direct simulation in a periodic box.
- Draws the share of the energy resolved by a sharp filter, and the growth of the grid for a boundary layer after Choi and Moin (2012).

## Mathematical Background

With $L = k^{3/2}/\varepsilon$, $\eta = (\nu^3/\varepsilon)^{1/4}$ and $C = 1.5$,

```math
E(\kappa) = C\,\varepsilon^{2/3}\kappa^{-5/3}
\left(\frac{\kappa L}{\sqrt{(\kappa L)^2 + c_L}}\right)^{11/3}
\exp\left(-5.2\left[\left((\kappa\eta)^4 + c_\eta^4\right)^{1/4} - c_\eta\right]\right)
```

The constants follow from $`\int E\,d\kappa = k`$ and $`2\nu\int\kappa^2E\,d\kappa = \varepsilon`$. The Reynolds numbers are $Re_L = k^2/(\varepsilon\nu)$ and $R_\lambda = \sqrt{20Re_L/3}$, and the integral scale is $`L_{11} = \frac{3\pi}{4k}\int E/\kappa\,d\kappa`$.

The simulation cost assumes a box of side $8L_{11}$, a largest wavenumber of $1.5/\eta$, a duration of $4k/\varepsilon$ and a time step for which $`\sqrt{k}\,\Delta t/\Delta x = 1/20`$. The run times further assume 1000 operations per point and step on a machine doing $10^{15}$ operations per second.

Source: S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000, chapters 6 and 9.

## Implementation

- `ModelSpectrum(r_lambda)` solves for $c_L$ and $c_\eta$ in units where $k = \varepsilon = 1$ and tabulates $E$ on a logarithmic grid.
- `energy_share()` and `dissipation_share()` give cumulative shares, `integral_scale()` gives $L_{11}$, `cutoff_for_energy(share)` the wavenumber that resolves a given share, and `compensated_width(tolerance)` the length of the inertial range.
- `dns_cost(spectrum)` returns the points per side and the number of time steps.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Model spectra, and energy and dissipation over the scales](model_spectrum.png)

![Grid points and run time of a direct simulation](dns_cost.png)

![Resolved shares of an LES and growth of the grid](les_cutoff.png)

At high Reynolds number the constants approach $c_L = 6.78$ and $c_\eta = 0.40$, the values given by Pope, and the grid approaches $`4.4\,Re_L^{9/4}`$ points.

## Related Notes

- [Energy Cascade](../../../notes/fluid_mechanics/turbulence/energy_cascade.md)
- [Turbulence Modeling](../../../notes/fluid_mechanics/turbulence/modeling.md)
