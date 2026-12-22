# 1D Poisson Equation With Finite Elements

This script solves the 1D Poisson equation $-u'' = f$ on $(0, 1)$ with homogeneous Dirichlet conditions by the Galerkin finite element method with linear (P1) and quadratic (P2) Lagrange elements, and confirms the a priori error estimates: the $L^2$ error falls as $h^{p+1}$ and the $H^1$ error as $h^p$. It uses the manufactured solution $u(x) = e^x\sin(\pi x)$, so every error is measured against the exact answer.

## Overview

- Builds element stiffness matrices and load vectors on the reference element $[0, 1]$ with six-point Gauss quadrature.
- Assembles them into a sparse global matrix through the element connectivity, eliminates the two Dirichlet nodes and solves with `scipy.sparse.linalg.spsolve`.
- Compares the P1 and P2 solutions on four elements with the exact solution.
- Refines from 2 to 128 elements and plots the $L^2$ norm and $H^1$ seminorm of the error with their observed orders.
- Runs four short experiments with linear elements: a solution with an infinite slope on equal and graded meshes, a wall of two materials, convection–diffusion with and without streamline upwinding (SUPG), and heat conduction with the θ-scheme and a consistent or lumped mass matrix.

## Mathematical Background

The weak form is: find $u \in H^1_0(0, 1)$ with

```math
\int_0^1 u'\,v'\,dx = \int_0^1 f\,v\,dx \quad \text{for all } v \in H^1_0(0, 1),
\qquad f = -u'' = -e^x\left[(1 - \pi^2)\sin\pi x + 2\pi\cos\pi x\right]
```

With $u_h = \sum_j U_j\phi_j$ in the space of continuous piecewise polynomials of degree $p$, the Galerkin equations are $KU = F$ with $`K_{ij} = \int\phi_i'\phi_j'\,dx`$ and $`F_i = \int f\phi_i\,dx`$. On an element of length $h$ mapped from $\xi \in [0, 1]$, the P2 shape functions with nodes at $\xi = 0, 1/2, 1$ are

```math
N_0 = 2(\xi - \tfrac{1}{2})(\xi - 1), \qquad N_{1/2} = 4\xi(1 - \xi), \qquad N_1 = 2\xi(\xi - \tfrac{1}{2})
```

and the element stiffness matrices are

```math
K^e_{P1} = \frac{1}{h}\begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix},
\qquad
K^e_{P2} = \frac{1}{3h}\begin{pmatrix} 7 & -8 & 1 \\ -8 & 16 & -8 \\ 1 & -8 & 7 \end{pmatrix}
```

For smooth $u$ the errors satisfy $`\|u - u_h\|_{L^2} \le C h^{p+1}|u|_{H^{p+1}}`$ and $`|u - u_h|_{H^1} \le C h^p |u|_{H^{p+1}}`$. In 1D the P1 nodal values are exact when the load integrals are exact, because the Green's function of $-d^2/dx^2$ with a source at a node is itself piecewise linear.

### Experiments

- For $u = x^{3/4} - x$ the finite element solution is the chain of chords, so its error in the $H^1$ seminorm is $`\sum_e\left[\int_e u'^2\,dx - (\Delta u)^2/h_e\right]`$ under a root, evaluated exactly.
- In the wall, $`(\kappa u')' = 0`$ with $\kappa = 1$ and $5$. An element that contains the joint uses the mean of $\kappa$, which is the exact integral.
- Convection–diffusion solves $`Pe\,u' = u''`$. SUPG adds the diffusion $`q\coth q - 1`$ with $`q = Pe\,h/2`$, for which the nodal values are exact.
- The θ-scheme solves $`(M + \theta\Delta t K)U^{n+1} = (M - (1 - \theta)\Delta t K)U^n`$.

## Implementation

- `shape_functions(xi, degree)` returns the Lagrange shape functions and their derivatives on the reference element.
- `element_matrices(xa, xb, degree, f)` integrates $K^e$ and $F^e$ with the Gauss rule `GAUSS_XI`, `GAUSS_WI`.
- `mesh(n_elements, degree)` returns vertices, node coordinates and connectivity; P2 midpoints get the odd global numbers.
- `assemble` adds the element contributions into a `lil_matrix`; `solve(n_elements, degree, f, left, right)` eliminates the Dirichlet nodes and solves.
- `evaluate` samples $u_h$ inside each element for plotting, and `errors` integrates the $L^2$ and $H^1$ errors element by element.
- `convergence(degree, n_values)` runs the refinement study over `N_REFINE`.
- `p1_matrices(x, kappa)` returns stiffness and mass matrices in band storage; `singular_h1_error`, `composite_wall`, `convection` and `heat_steps` run the experiments.

## Usage

```bash
python main.py                          # print the error tables and show the figures
python main.py --no-show --output .     # save the five figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open plot windows |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

The script prints the reference stiffness matrices (for $h = 1$ the P2 entries are $7/3$, $-8/3$, $1/3$ and $16/3$) and a maximum P1 nodal error of $8.9 \times 10^{-16}$ on four elements. On 128 elements the P1 errors are $8.53 \times 10^{-5}$ in $L^2$ and $3.45 \times 10^{-2}$ in $H^1$, the P2 errors $1.04 \times 10^{-7}$ and $8.60 \times 10^{-5}$. The observed orders are 2.00 and 1.00 for P1 and 3.00 and 2.00 for P2.

![Hat functions that add up to the solution, and the error](fem_1d_poisson.png)

On the left, three scaled hats add up to the linear finite element solution on four elements. On the right, its error vanishes at the nodes, and the error of quadratic elements is far smaller.

![Convergence for a smooth and a singular solution](fem_convergence.png)

On the left, the slopes are $p + 1$ for $u$ and $p$ for its derivative. On the right, an infinite slope at $x = 0$ reduces the rate to $h^{1/4}$ on equal elements (error 0.089 on 256 elements), and the mesh $x_i = (i/n)^5$ restores first order (0.0032).

![A wall of two materials](fem_composite_wall.png)

With a node at the joint the temperature is exact. With the joint inside an element the error is 0.065 on 5 elements and falls with first order.

![Convection-diffusion with and without upwinding](fem_convection.png)

At $Pe = 50$ on 10 elements the plain method overshoots to 1.43. With SUPG the nodal values are exact.

![Ringing and undershoot in time](fem_heat_steps.png)

Crank–Nicolson leaves a zigzag for $\Delta t = 10h^2/D$. After one backward Euler step of $0.01h^2/D$ the consistent mass matrix gives $-0.24$ next to a wall raised to 1, and the lumped one does not go below zero.

## Related Notes

- [Finite Element Method](../../../notes/numerical/fem/intro.md)
- [Weak Formulation of a Reaction-Diffusion Equation](../../../notes/numerical/fem/weak_formulation_pde.md)
