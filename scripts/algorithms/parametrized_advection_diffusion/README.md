# Parametrized Advection–Diffusion

This script solves a 1D advection–diffusion problem for a range of diffusivities with linear finite elements and shows how the stability constants, the oscillations of a coarse mesh and the mesh error limit a reduced basis model. The exact solution is known, so every bound of the theory can be compared with the true value.

## Overview

- Solves $-\mu u'' + u' = 1$ on $(0, 1)$ with $u(0) = u(1) = 0$ for $0.01 \le \mu \le 1$; the Péclet number is $1/\mu$.
- Computes the coercivity and continuity constants of the discrete problem and compares them with the exact values.
- Compares the Galerkin solution on ten cells at $\mu = 0.01$ with the exact solution and with SUPG stabilization.
- Measures the convergence of the slope error for $\mu = 0.1$ and $0.01$ on 5 to 640 cells.
- Builds reduced bases of 1 to 10 solutions for $0.02 \le \mu \le 1$ on 100 and 800 cells and compares their error to the finite element solution with their error to the exact one.

## Mathematical Background

### Exact Solution

```math
u(x; \mu) = x - \frac{e^{(x-1)/\mu} - e^{-1/\mu}}{1 - e^{-1/\mu}}
```

For small $\mu$ this is a ramp with a boundary layer of thickness $\mu$ at $x = 1$.

### Stability Constants

In the norm $\lVert v' \rVert$ the form $`a(u, v) = \mu\int u'v'\,dx + \int u'v\,dx`$ has

```math
\alpha = \mu, \qquad \gamma = \sqrt{\mu^2 + \frac{1}{4\pi^2}}
```

because the advective term vanishes for $v = u$ and is bounded by $\lVert u - \bar{u} \rVert \le \lVert u' \rVert/(2\pi)$ otherwise.

### Oscillations and SUPG

The Galerkin equations with cell size $h$ are

```math
\frac{\mu}{h}\,(-u_{i-1} + 2u_i - u_{i+1}) + \frac{u_{i+1} - u_{i-1}}{2} = h
```

They oscillate when the cell Péclet number $P = h/(2\mu)$ exceeds 1. SUPG adds the diffusivity $\tau = \frac{h}{2}(\coth P - 1/P)$, which makes the nodal values exact for this problem.

## Implementation

- `exact`, `exact_slope` and `exact_norm` evaluate the exact solution, its slope and the norm of the slope.
- `operators(n_cells)` returns the diffusion and convection matrices and the load; `solve(n_cells, mu, supg)` returns the nodal values.
- `constants(n_cells, mu)` computes $\alpha$ and $\gamma$ of the discrete form from an eigenvalue and a singular value problem.
- `errors(nodal, mu)` integrates the errors of slope and value with Gauss quadrature.
- `reduced_basis_study(n_cells)` returns the worst errors to the finite element and to the exact solution for each basis size.
- `MU_MIN`, `MU_MAX`, `COARSE_CELLS`, `CELL_COUNTS`, `TRUTH_CELLS`, `MU_REDUCED_MIN` and `N_REDUCED` set the experiments.

## Usage

```bash
python main.py                      # print the tables and open the figures
python main.py --no-show --output . # save the three figures as PNGs
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open plot windows |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

![Solutions for three diffusivities and the ratio of the constants](advection_diffusion_family.png)

| $\mu$ | $\gamma/\alpha$ | $\lVert u' \rVert$ | bound $`\lVert f \rVert/\alpha`$ |
| --- | --- | --- | --- |
| 1 | 1.01 | 0.286 | 0.289 |
| 0.1 | 1.88 | 2.00 | 2.89 |
| 0.01 | 15.9 | 7.00 | 28.9 |

The simple estimate $1 + 1/(\pi\mu)$ of the ratio gives 32.8 for $\mu = 0.01$, twice the exact value.

![Oscillating solution on ten cells and convergence](galerkin_oscillations.png)

On ten cells the Galerkin solution at $x = 0.9$ is 1.60 instead of 0.90. Its slope error is 8.24, only 1.30 times that of the interpolant, 6.32: the solution is nearly the best the mesh allows and still useless. The error begins to fall in proportion to $h$ below $h \approx 2\mu$.

![Reduced basis error against the basis size](truth_error_floor.png)

With ten basis functions the error to the finite element solution is $2.4 \times 10^{-4}$ on both meshes. The error to the exact solution stops at 15% on 100 cells and at 1.8% on 800 cells.

## Related Notes

- [Parametrized Variational Problems](../../../notes/numerical/rom/parameterized_variational_problems.md)
- [Truth Discretization](../../../notes/numerical/rom/discretization_techniques.md)
- [Reduced Basis Approximation](../../../notes/numerical/rom/reduced_basis_approximation.md)
