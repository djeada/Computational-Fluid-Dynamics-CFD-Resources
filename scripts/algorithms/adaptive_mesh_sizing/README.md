# Adaptive Mesh Sizing

This script learns a mesh-size field for a one-dimensional convection-diffusion boundary layer from optimally adapted training cases and uses it to mesh Peclet numbers it has not seen. The optimal density is obtained by equidistributing an interpolation-error indicator built from the exact second derivative; a ridge regression on two physically scaled features learns its logarithm; and linear finite-element solutions on uniform, optimally adapted and predicted meshes are compared. The learned mesh is also compared with the classical loop of solving, estimating the curvature and remeshing.

## Overview

- Solves $-\varepsilon u'' + u' = 0$ on $[0, 1]$ with $u(0) = 0$, $u(1) = 1$ and $\varepsilon = 1/\mathrm{Pe}$, whose solution has a layer of width $\varepsilon$ at $x = 1$.
- For the training cases $`\mathrm{Pe} \in \{10, 20, 50, 100, 200, 500, 1000\}`$ computes the optimal normalised mesh density $\hat\rho(x)$ and samples 300 points per case (2100 training samples).
- Fits $\log_{10}\hat\rho$ with ridge regression on all monomials up to degree 4 in $s = \log_{10}\mathrm{Pe}$ and $`\xi = \log_{10}(1 + (1 - x)\,\mathrm{Pe})`$.
- For the test cases $\mathrm{Pe} = 30$, 300 and 3000 (the last outside the training range) builds meshes with $N = 10$ to 320 elements by equidistribution and solves the Galerkin finite-element problem on each.
- Prints the training error and the $L^2$ errors for $N = 20$, 80 and 320, and draws the size fields and the errors.
- Runs the classical adaptation loop for nine solutions with 40 elements at $\mathrm{Pe} = 300$ and 3000, from a uniform and from the learned mesh, and once with the curvature taken from an upwind solution.
- Repeats the regression with the plain position $x$ in place of the scaled wall distance.

## Mathematical Background

### Model problem

The exact solution is

```math
u(x) = \frac{e^{\mathrm{Pe}(x-1)} - e^{-\mathrm{Pe}}}{1 - e^{-\mathrm{Pe}}},
\qquad u''(x) = \frac{\mathrm{Pe}^2\, e^{\mathrm{Pe}(x-1)}}{1 - e^{-\mathrm{Pe}}}
```

With piecewise-linear elements the Galerkin method is stable only when the mesh Peclet number $h/(2\varepsilon)$ is below one inside the layer. A uniform mesh coarser than that produces node-to-node oscillations that pollute the whole domain.

### Optimal density

The piecewise-linear interpolation error on an element of size $h$ is of order $h^2|u''|$, so with a local size $h(x) = 1/(N\rho(x))$ the squared $L^2$ error is approximately

```math
\| u - I_h u\|_{L^2}^2 \approx C\int_0^1 h^4 |u''|^2\, dx = \frac{C}{N^4}\int_0^1
\rho^{-4}|u''|^2\, dx
```

Minimising the right-hand side subject to $`\int_0^1 \rho\,dx = 1`$ (a Lagrange multiplier gives $\rho^{-5}|u''|^2 = \mathrm{const}$) yields $\rho \propto |u''|^{2/5}$. The script uses the regularised form

```math
\rho(x) = \left(1 + \frac{|u''(x)|}{\alpha}\right)^{2/5},
\qquad \alpha = \left(\int_0^1 |u''|^{2/5}\, dx\right)^{5/2}
```

which keeps a minimum resolution outside the layer. With this integral choice of $\alpha$ the share of nodes inside $5\varepsilon$ of the wall stays between 0.43 and 0.50 for $\mathrm{Pe}$ from 30 to 3000. The density is normalised to $`\int_0^1 \hat\rho\,dx = 1`$, so the local mesh size for $N$ elements is $h(x) = 1/(N\hat\rho(x))$.

### Equidistribution

Nodes $x_0 = 0 < x_1 < \dots < x_N = 1$ are placed so that every element carries the same density mass,

```math
\int_{x_{j-1}}^{x_j} \hat\rho(x)\, dx = \frac{1}{N},
\qquad j = 1, \dots, N
```

by inverting the cumulative integral of $\hat\rho$ with linear interpolation.

### Learned size field

The regression input uses the wall distance in layer units, $`(1 - x)\,\mathrm{Pe}`$, which collapses the layers of different thickness onto one coordinate. The model $g(s, \xi) = \boldsymbol\phi(s, \xi)^T\boldsymbol\beta$ has 15 polynomial features, and $\boldsymbol\beta = (\Phi^T\Phi + \lambda I)^{-1}\Phi^T\mathbf{y}$ with $\lambda = 10^{-8}$. At prediction time $10^{g}$ is renormalised to unit integral before equidistribution.

## Implementation

- `exact_solution`, `exact_second_derivative` and `reference_grid` give $u$, $u''$ and a fine grid with 3000 extra points clustered geometrically in the layer.
- `optimal_density(x, pe)` and `equidistribute(x, rho, n_elements)` build adapted meshes.
- `solve_fem(nodes, pe)` assembles the tridiagonal Galerkin system and solves it with `scipy.linalg.solve_banded`; `l2_error` integrates the error on the union of the fine grid and the mesh nodes.
- `features`, `training_set`, `fit_ridge` and `predicted_density` implement the regression.
- `error_curves(pe, coef)` returns the error of the three mesh types for every entry of `NODE_COUNTS`.
- `remesh` performs one cycle of the classical loop, `adaptation_history` repeats it, and `loop_study` compares the starts; `solve_fem(..., upwind=True)` gives the solution without oscillations.
- `input_study` compares the two choices of input.
- `TRAIN_PECLET`, `TEST_PECLET`, `POLY_DEGREE`, `RIDGE` and `DENSITY_EXPONENT` set the experiment.

## Usage

```bash
python main.py                          # show the figure
python main.py --no-show --output .     # save the figure as a PNG in the current directory
```

## Output

`mesh_uniform_and_adapted.png` shows why the mesh matters. With 20 equal elements at $\mathrm{Pe} = 300$ the solution oscillates, with 20 elements placed by curvature it is accurate. The errors are $1.7 \times 10^{-1}$ and $4.9 \times 10^{-4}$.

![Twenty equal and twenty adapted elements](mesh_uniform_and_adapted.png)

`adaptive_mesh_sizing.png` compares the learned size fields (dashed) with the optimal ones. The training RMSE is 0.062 decades. At $\mathrm{Pe} = 300$, inside the training range, the learned meshes are within 30% of the optimal error for $N \geq 14$. At $\mathrm{Pe} = 3000$, outside it, they are up to 8.6 times worse than the optimal ones and still far better than uniform meshes.

![Size fields, and errors against the number of elements inside and outside the training range](adaptive_mesh_sizing.png)

`mesh_adaptation_loop.png` shows the error after each solution. At $\mathrm{Pe} = 300$ the classical loop needs three solutions to reach what the learned mesh gives at once. At $\mathrm{Pe} = 3000$ it fails, because it adapts to the oscillations, unless the curvature comes from the upwind solution.

![Error after each solution of the adaptation loop](mesh_adaptation_loop.png)

With the plain position as input, the training RMSE is 0.268 decades instead of 0.062, and the error at $\mathrm{Pe} = 3000$ with 40 elements is $2.0 \times 10^{-3}$ instead of $1.2 \times 10^{-4}$.

## Related Notes

- [Machine Learning for Mesh Generation and Adaptation](../../../notes/machine_learning/geometry/ml_with_meshes.md)
- [Mesh Quality](../../../practice/mesh_generation/mesh_quality.md)
- [Boundary Layers](../../../practice/mesh_generation/boundary_layers.md)
