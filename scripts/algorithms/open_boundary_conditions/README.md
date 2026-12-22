# Open Boundary Conditions

This script sends a sound pulse into fixed-pressure, relaxed and non-reflecting outlets, and shows what a prescribed value does at the outflow of an advection-diffusion problem.

## Overview

- Follows a pressure pulse of 100 Pa through a duct 1 m long, filled with air at rest, until it has met the outlet.
- Compares three outlets: pressure held fixed, pressure relaxed towards its target, and no incoming wave.
- Plots the reflection coefficient of the relaxed outlet against frequency for three relaxation rates.
- Solves steady advection and diffusion at $UL/\Gamma = 50$ with a fixed value and with a zero gradient at the outflow, on 10 and on 100 cells.

## Mathematical Background

Small disturbances in a duct are carried by $w^\pm = p' \pm \rho cu'$, which travel at the speed of sound $c$ to the right and to the left. At the outlet $w^+$ arrives from inside, and the boundary condition has to supply $w^-$:

- fixed pressure, $p' = 0$: $w^- = -w^+$, total reflection with reversed sign;
- non-reflecting: $w^- = 0$;
- relaxed: $dw^-/dt = -Kp'$ with a rate $K$.

For a wave of angular frequency $\omega$ the relaxed outlet reflects

```math
\frac{w^-}{w^+} = -\frac{K/2}{\mathrm{i}\omega + K/2}
```

so slow changes of pressure are held at the target while sound passes.

For advection and diffusion a prescribed outflow value forces a layer of thickness $\Gamma/U$ into the solution. On a grid that cannot resolve it, central differences oscillate.

## Implementation

- `march_duct(outlet, times)` moves $w^+$ and $w^-$ by exactly one node per step, so all differences come from the outlet.
- `reflection_coefficient(omega, rate)` evaluates the formula above.
- `advect_diffuse(n, outlet)` solves the finite-volume equations; `exact_fixed_value(x)` is the exact solution with $\varphi = 0$ at the outflow.
- Constants: `DENSITY`, `SOUND_SPEED`, `LENGTH`, `N_NODES`, `AMPLITUDE`, `PULSE_CENTRE`, `PULSE_WIDTH`, `RELAXATION`, `SPEED`, `PECLET`.

## Usage

```bash
python main.py                          # print the results and show the figures
python main.py --no-show --output .     # save the figures without opening a window
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

The reflected pulse has a peak of $-100$ Pa at the fixed-pressure outlet, $-31.3$ Pa at the relaxed one ($K = 2000\ \text{s}^{-1}$) and 0 at the non-reflecting one. The relaxed outlet reflects 99.8% of a wave at 10 Hz, 84.7% at 100 Hz and 15.7% at 1000 Hz.

![A pressure pulse before and after it reaches three outlets](outlet_pulse_reflection.png)

A fixed pressure returns the whole pulse as a suction pulse.

![Reflection against frequency for three relaxation rates](relaxed_outlet_reflection.png)

A small $K$ lets sound pass at lower frequencies but holds the mean pressure less firmly.

![Outflow with a fixed value and with zero gradient on two grids](outflow_value_or_gradient.png)

On 10 cells the fixed value makes the solution oscillate far into the domain. The zero gradient gives the undisturbed value on both grids.

## Related Notes

- [Boundary Conditions](../../../notes/numerical/cfd/boundary_conditions.md)
