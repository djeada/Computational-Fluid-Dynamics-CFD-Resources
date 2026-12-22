# Grid Convergence Comparison

This script solves the laminar flow through a square duct on successively finer grids and compares velocity and flow rate with the exact series solution. It shows second-order convergence, and what happens to it when the iterative solver is stopped too early.

## Overview

- Solves $\nabla^2w = -1$ with $w = 0$ on the walls of a unit square, the dimensionless velocity of fully developed duct flow, on $N\times N$ intervals for $N = 2$ to $128$.
- Compares the centre velocity and the flow rate with the series solution (centre $0.0736714$, flow rate $0.0351443$).
- Repeats the study with a Gauss–Seidel solver that stops when the largest change per sweep falls below $10^{-3}$, $10^{-4}$ or $10^{-5}$ of the largest velocity.
- Draws the velocity field on three grids, the profile through the centre and the errors.

## Mathematical Background

With velocities in units of $Ga^2/\mu$ (pressure gradient $G$, side $a$, viscosity $\mu$) and lengths in units of $a$, each interior point satisfies

$$
4w_P - w_N - w_S - w_E - w_W = h^2
$$

The truncation error is of order $h^2$, so halving $h$ should reduce the error to a quarter. The exact solution is the parabola of a plane channel minus the effect of the side walls:

```math
w = \frac{y(1 - y)}{2} - \frac{4}{\pi^3}\sum_{n\ \mathrm{odd}}\frac{1}{n^3}\,\frac{\cosh n\pi(x - \frac12)}{\cosh\frac{n\pi}{2}}\,\sin n\pi y
```

An iteration whose changes shrink by the factor $\rho$ per sweep has an error of $\rho/(1 - \rho)$ times the last change. Since $1 - \rho$ is proportional to $h^2$, a fixed stopping tolerance leaves an error that grows as the grid is refined.

## Implementation

- `exact_velocity(x, y)` and `exact_flow_rate()` evaluate the series.
- `solve_duct(n)` solves the linear system directly; `solve_duct_iteratively(n, tolerance)` uses Gauss–Seidel sweeps.
- `flow_rate(w)` integrates the velocity over the section.
- `refinement_study()` and `loose_study()` return the errors on all grids.
- Constants: `N_VALUES`, `N_FIELDS`, `N_STUDY`, `N_LOOSE`, `TOLERANCES`, `SERIES_TERMS`.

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

| $N$ | Centre velocity | Flow rate | Order (flow rate) |
| --: | --: | --: | --: |
| 2 | −15.164% | −55.540% |  |
| 4 | −4.559% | −18.028% | 1.62 |
| 8 | −1.206% | −4.898% | 1.88 |
| 16 | −0.306% | −1.256% | 1.96 |
| 32 | −0.077% | −0.317% | 1.99 |
| 64 | −0.019% | −0.079% | 2.00 |
| 128 | −0.005% | −0.020% | 2.00 |

![Velocity in the duct on three grids](duct_flow_grids.png)

The coarsest grid has nine unknowns and already shows the round contours in the core.

![Profile through the centre, and errors against grid spacing](comparing_grid_convergence.png)

Every grid gives a smooth and plausible profile. Only the comparison on the right shows how far each one is off.

![Error of the flow rate when the iteration is stopped early](loose_tolerance.png)

With a tolerance of $10^{-3}$ the error falls to 3.3% at $N = 16$ and then *grows* to 55% at $N = 128$.

## Related Notes

- [Why CFD](../../../notes/numerical/cfd/intro.md)
- [The Strategy of CFD](../../../notes/numerical/cfd/cfd_process.md)
- [Iterative Convergence](../../../notes/numerical/cfd/iterative_convergence.md)
- [Verification and Validation](../../../notes/numerical/cfd/verification_and_validation.md)
- [Systematic Finite-Difference Discretization](../../../notes/numerical/fdm/discretization.md)
