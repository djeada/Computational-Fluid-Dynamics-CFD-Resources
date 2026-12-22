# Method of Manufactured Solutions

This script verifies a second-order finite-difference Poisson solver with the method of manufactured solutions (MMS) and shows how the same test exposes a first-order boundary treatment. A smooth function is chosen as the exact solution, the source term and boundary data that make it exact are derived analytically, and the discrete error is measured on six grids. The correct solver converges at order 2 in the $L_2$ and $L_\infty$ norms; a copy that differs only in its Neumann boundary closure converges at order 1.

## Overview

- Solves $-\nabla^2\phi = f$ on the unit square with the five-point stencil, Dirichlet conditions on $x = 0$, $y = 0$ and $y = 1$, and a Neumann condition $\partial\phi/\partial x = g$ on $x = 1$.
- Manufactures the exact solution $\phi_m = e^{x/2}\sin(\pi y + 0.4) + \tfrac{1}{4}\cos(1.25\pi x)$, which is non-zero on every boundary and has non-vanishing derivatives of all orders.
- Imposes the Neumann condition in two ways: with a ghost node and the five-point equation at the boundary node (second order), and with the one-sided difference $(\phi_{N,j} - \phi_{N-1,j})/h = g_j$ (first order, the deliberate bug).
- Measures the discrete $L_2$ (root-mean-square over all nodes) and $L_\infty$ errors on $N = 8, 16, \dots, 256$ intervals per side and prints the observed order between consecutive grids.
- Plots the manufactured solution, the error field of each solver on the $32 \times 32$ grid, and the error against $h$.

## Mathematical Background

The manufactured source and Neumann data follow by differentiation:

```math
f = -\nabla^2\phi_m = \left(\pi^2 - \tfrac{1}{4}\right)e^{x/2}\sin(\pi y + 0.4) + \tfrac{1}{4}(1.25\pi)^2\cos(1.25\pi x),
\qquad
g = \left.\frac{\partial\phi_m}{\partial x}\right|_{x=1}
```

The interior equation is

$$
\frac{4\phi_{i,j} - \phi_{i-1,j} - \phi_{i+1,j} - \phi_{i,j-1} - \phi_{i,j+1}}{h^2} = f_{i,j}
$$

with truncation error $-\tfrac{h^2}{12}(\partial_x^4\phi + \partial_y^4\phi)$. On $x = 1$ the ghost value $\phi_{N+1,j} = \phi_{N-1,j} + 2hg_j$ comes from the central difference of the Neumann condition, which is also second order. The one-sided difference has truncation error $\tfrac{h}{2}\partial_x^2\phi$, so the global error becomes $O(h)$. The observed order between grids $h$ and $h/2$ is $p = \log_2(e_h/e_{h/2})$.

## Implementation

- `manufactured(x, y)`, `manufactured_dx(x, y)` and `manufactured_source(x, y)` return $\phi_m$, $g$ and $f$; the parameters are the constants `A`, `B`, `C` and `K`.
- `solve_poisson(n, neumann_order)` assembles the sparse system for the unknowns at $i = 1, \dots, N$, $j = 1, \dots, N-1$, moves known Dirichlet values to the right-hand side and solves with `scipy.sparse.linalg.spsolve`. `neumann_order=2` uses the ghost node, `neumann_order=1` the one-sided difference.
- `error_norms(n, neumann_order)` returns the $L_2$ and $L_\infty$ errors, `observed_orders(errors)` the order between consecutive grids, and `convergence_study()` both for both solvers on `N_SEQUENCE`.
- `plot_orders` and `plot_error_maps` draw the figures; `N_FIELD` sets the grid of the error maps.

## Usage

```bash
python main.py                          # print the convergence tables and show the figures
python main.py --no-show --output .     # save both figures
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

The ghost-node solver gives $L_2$ errors from $8.35 \times 10^{-3}$ at $N = 8$ to $8.42 \times 10^{-6}$ at $N = 256$, with observed orders 1.98, 1.99, 1.99, 2.00, 2.00 in $L_2$ and 1.99 to 2.00 in $L_\infty$. The one-sided variant gives $L_2$ errors from $3.57 \times 10^{-2}$ to $6.81 \times 10^{-4}$ with observed orders 1.33, 1.19, 1.11, 1.06, 1.03: on the two coarsest pairs it looks better than first order, and the drop to 1 is unambiguous only after four refinements.

![Errors against grid spacing and observed orders](method_of_manufactured_solutions.png)

Both versions converge. Only the observed order tells them apart.

![The manufactured solution and the two error fields](mms_error_maps.png)

On the $32 \times 32$ grid both errors peak at the Neumann boundary $x = 1$. The one-sided difference gives a maximum error of $1.96\times10^{-2}$ against $1.24\times10^{-3}$, 16 times larger, and it spreads into most of the domain.

## Related Notes

- [Verification and Validation](../../../notes/numerical/cfd/verification_and_validation.md)
- [Boundary Conditions](../../../notes/numerical/cfd/boundary_conditions.md)
