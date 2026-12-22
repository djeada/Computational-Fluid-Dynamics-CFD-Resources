# Turbulent Channel Closures

Solves the mean flow of a fully developed turbulent channel with four eddy-viscosity closures (Prandtl's mixing length, van Driest's damped version, Spalart–Allmaras and the 1988 $k$–$`\omega`$ model) and compares them with the log law and published direct simulations.

## Overview

- Integrates the mean momentum equation once, so that only the eddy viscosity has to be modeled.
- Solves the two mixing-length closures by quadrature and the two transport models by implicit pseudo-time stepping on a stretched grid.
- Prints the bulk velocity $U_b/u_\tau$ of every closure at four Reynolds numbers next to the values of Lee and Moser (2015).
- Draws the split of the shear stress, the law of the wall at three Reynolds numbers, and the four closures side by side.

## Mathematical Background

In wall units (lengths in $\nu/u_\tau$, velocities in $u_\tau$) the mean momentum equation is

```math
(1 + \nu_t^+)\,\frac{du^+}{dy^+} = 1 - \frac{y^+}{Re_\tau}, \qquad u^+(0) = 0
```

The mixing-length closures set $`\nu_t^+ = (\ell^+)^2\,du^+/dy^+`$ with $`\ell^+ = \min(\kappa y^+ D,\ 0.09\,Re_\tau)`$, where $D = 1$ or $`D = 1 - e^{-y^+/26}`$. This makes the momentum equation a quadratic for the gradient. The equations of the two transport models are in [Turbulence Modeling](../../../notes/fluid_mechanics/turbulence/modeling.md). Near the wall $\omega$ is set to its exact limit $`6/(\beta y^{+2})`$ for $y^+ < 2.5$.

The reference points are a sample of the mean velocity, stress and energy profiles of R. D. Moser, J. Kim and N. N. Mansour, *Physics of Fluids* 11, 943–945, 1999 (case $Re_\tau = 590$, actual value 587.19). The bulk values are computed from $Re_\tau$ and $Re_b$ in Table 1 of M. Lee and R. D. Moser, *Journal of Fluid Mechanics* 774, 395–415, 2015.

## Implementation

- `wall_grid(re_tau, n)` clusters the points near the wall.
- `mixing_length(y, re_tau, damped, cap)` solves the quadratic and integrates the gradient.
- `implicit_step(...)` takes one implicit Euler step of a diffusion equation with a source and a sink; `march(update, state)` repeats it until nothing changes. `local_step` gives each point its own time step, since only the steady state matters.
- `spalart_allmaras(y, re_tau)` omits the $f_{t2}$ term. `k_omega(y, re_tau)` also returns $k$.
- `closures(re_tau)` returns all four solutions, `bulk_velocity(y, u)` their mean velocity.
- `DNS_590` and `DNS_BULK` hold the published reference values.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Split of the shear stress and energy transfer](channel_stress_split.png)

![Law of the wall at three Reynolds numbers](channel_law_of_the_wall.png)

![Four closures against the log law and a direct simulation](channel_closure_comparison.png)

Printed bulk velocities in units of $u_\tau$:

| $Re_\tau$ | 182 | 544 | 1000 | 5186 |
| --- | --: | --: | --: | --: |
| Direct simulation | 15.70 | 18.38 | 20.00 | 24.10 |
| Mixing length, undamped | 9.42 | 12.06 | 13.54 | 17.55 |
| Mixing length, van Driest | 15.10 | 18.32 | 19.92 | 24.03 |
| Spalart–Allmaras | 15.90 | 18.40 | 19.85 | 23.85 |
| $k$–$`\omega`$ (1988) | 15.04 | 18.12 | 19.73 | 23.91 |

Doubling the grid from 400 to 800 points changes these numbers by less than 0.01.

## Related Notes

- [RANS Equations](../../../notes/fluid_mechanics/turbulence/rans_equations.md)
- [Turbulence Modeling](../../../notes/fluid_mechanics/turbulence/modeling.md)
