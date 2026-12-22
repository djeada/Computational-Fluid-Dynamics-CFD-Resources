# Truth Discretization

A reduced-order model learns from solutions computed on a mesh. It never sees the PDE itself. If those solutions are wrong, the reduced model reproduces the wrong answer quickly and, if it comes with an error bound, certifies it. The discrete solution it is compared with is therefore called the *truth*, a name that is half a joke. It is only as true as the mesh is fine.

This note is about that underlying solution: how it is computed, which of its matrices a reduced model needs, how far it can be from the exact solution, and what happens when the mesh is too coarse for some values of the parameter. The family of problems is the one of [Parametrized Variational Problems](parameterized_variational_problems.md).

## Four Cells

Solve $-u'' = 1$ on $(0, 1)$ with $u = 0$ at both ends. The exact solution is the parabola $x(1 - x)/2$. In weak form we seek $u$ with

```math
\int_0^1 u'v'\,dx = \int_0^1 v\,dx \quad \text{for all } v \text{ with } v(0) = v(1) = 0
```

The Galerkin method keeps this statement and shrinks the space. Divide the interval into four cells of size $h = 1/4$ and allow only functions that are straight lines in each cell, for $u$ and for $v$. Such a function is fixed by its values at the three inner points, $u_h = \sum_j u_j\varphi_j$, where the hat function $\varphi_j$ is 1 at point $j$ and 0 at all others. Testing with each hat gives one equation per point:

```math
A_h = \begin{pmatrix} 8 & -4 & 0 \\ -4 & 8 & -4 \\ 0 & -4 & 8 \end{pmatrix}, \qquad \mathbf{f}_h = \begin{pmatrix} 0.25 \\ 0.25 \\ 0.25 \end{pmatrix}, \qquad \mathbf{u}_h = \begin{pmatrix} 0.09375 \\ 0.125 \\ 0.09375 \end{pmatrix}
```

The diagonal entries are $2/h$, the neighbors $-1/h$, and each load is the area $h$ under a hat.

The three values are exact: $0.25 \times 0.75/2 = 0.09375$. Is the error then zero? Only if we look at the points. Between them a straight line replaces a parabola. The slope is where the difference shows: in each cell the exact slope varies linearly and the computed one is constant. Its error is $\lVert u' - u_h' \rVert = h/\sqrt{12} = 0.0722$, against $\lVert u' \rVert = 1/\sqrt{12} = 0.2887$. That is 25%, and in this problem the relative error of the slope is exactly $h$.

So a solution can be perfect in one measure and mediocre in another. Fluxes, wall friction and heat transfer depend on slopes. Always ask in which norm a truth is accurate.

## What a Reduced Model Needs from the Solver

For a general problem the same steps give $`A_h(\mu)\mathbf{u}_h(\mu) = \mathbf{f}_h(\mu)`$ with $`(A_h)_{ij} = a(\varphi_j, \varphi_i; \mu)`$ and $(\mathbf{f}_h)_i = f(\varphi_i; \mu)$. The matrix has $N_h$ rows and is sparse, because a hat overlaps only its neighbors. Three ingredients must be exported once.

The first is the set of affine components. If $`a = \sum_q\theta_q(\mu)a_q`$, the matrix splits the same way, $`A_h(\mu) = \sum_q\theta_q(\mu)A_q`$. The solver's own assembly routine produces each $A_q$ if one sets the material property to 1 in one region and 0 elsewhere.

The second is the matrix $X$ of the inner product, $X_{ij} = (\varphi_j, \varphi_i)_V$. It turns a list of numbers back into a function: $\mathbf{v}^TX\mathbf{v}$ is the squared norm of the function $v_h$. In the four-cell example $X = A_h$, and $\mathbf{u}_h^TX\mathbf{u}_h = 0.0781$ is $`\int u_h'^2\,dx`$. The plain sum of squares $\mathbf{u}_h^T\mathbf{u}_h = 0.0332$ measures nothing physical. On twice as many cells it would be twice as large.

The third is a way to measure residuals. A residual is a load, and loads are measured by the response they cause: $`\lVert \mathbf{r} \rVert_{X'} = \sqrt{\mathbf{r}^TX^{-1}\mathbf{r}}`$. The error bounds of [Reduced Basis Approximation](reduced_basis_approximation.md) are written in this norm.

## How Far from the Best

The Galerkin solution is one of many functions the mesh can represent. How does it compare with the best of them? The exact solution satisfies the weak equation for all $v$, in particular for those on the mesh. Subtracting the two equations gives Galerkin orthogonality:

```math
a(u - u_h, v_h; \mu) = 0 \quad \text{for all } v_h \in V_h
```

The error is invisible to every test function on the mesh. For a symmetric form this means that the error is perpendicular to the mesh functions in the energy product, so $u_h$ is the nearest point, the best approximation. The four-cell numbers confirm it through Pythagoras: $`\lVert u' \rVert^2 - \lVert u_h' \rVert^2 = 0.08333 - 0.07813 = 0.00521 = h^2/12`$, the squared error.

For a form that is not symmetric we get slightly less. Take any other mesh function $v_h$. Coercivity, then orthogonality, then continuity give

```math
\alpha\lVert u - u_h \rVert_V^2 \le a(u - u_h, u - u_h) = a(u - u_h, u - v_h) \le \gamma\lVert u - u_h \rVert_V\lVert u - v_h \rVert_V
```

and dividing by the common factor gives Céa's lemma:

```math
\lVert u - u_h \rVert_V \le \frac{\gamma}{\alpha}\,\min_{v_h \in V_h}\lVert u - v_h \rVert_V
```

The Galerkin solution is at most $\gamma/\alpha$ times worse than the best possible. For symmetric forms the factor improves to $\sqrt{\gamma/\alpha}$.

The proof used only that $V_h$ is a subspace. It holds word for word for the few-dimensional space of a reduced basis inside $V_h$. A reduced model is a Galerkin method with unusual shape functions, and a large $\gamma/\alpha$ weakens the guarantee for both.

Combined with an estimate of the best error, the lemma gives convergence rates. Polynomials of degree $k$ on cells of size $h$ approximate a smooth function with an error of order $h^k$ in the slope, so linear elements halve the error when the cells are halved.

## A Mesh That Is Fine for One Parameter and Not for Another

Now let the parameter vary. The problem $-\mu u'' + u' = 1$ has a boundary layer of thickness $\mu$ at the outlet. The [Parametrized Advection–Diffusion](../../../scripts/algorithms/parametrized_advection_diffusion/) script solves it on ten cells for $\mu = 0.01$. The layer is ten times thinner than a cell.

![Oscillating Galerkin solution on ten cells, and convergence for two diffusivities](../../../scripts/algorithms/parametrized_advection_diffusion/galerkin_oscillations.png)

The red Galerkin solution jumps up and down across the whole domain, although the difficulty sits only at the right end. At $x = 0.9$ it gives 1.60 instead of 0.90. The reason is in the equation for point $i$:

```math
\frac{\mu}{h}\,(-u_{i-1} + 2u_i - u_{i+1}) + \frac{u_{i+1} - u_{i-1}}{2} = h
```

The advective part links $u_{i+1}$ with $u_{i-1}$ and skips $u_i$. If diffusion is weak, even and odd points hardly know of each other. The equation tolerates this once the cell Péclet number $h/(2\mu)$ exceeds 1. Here it is 5.

Does Céa's lemma forbid this? The slope error of the Galerkin solution is 8.24, that of the best approximation on this mesh is 6.32, and their ratio of 1.30 is well below the guaranteed 15.9. The lemma is satisfied and the solution is useless. Both errors are larger than the norm of the solution itself (7.00 for the slope) or close to it, since no function on this mesh can represent the layer. Being nearly as good as the best is worth little when the best is bad.

There are two cures. One is to resolve the layer. On the right, the error starts to fall in proportion to $h$ only for $h$ below about $2\mu$, marked by the dotted lines: 0.2 for $\mu = 0.1$, but 0.02 for $\mu = 0.01$. With 100 cells the smaller $\mu$ still has a slope error of 28%. The other cure is to change the method. The streamline-upwind Petrov–Galerkin method (SUPG) adds a weighted residual along the flow direction. For this problem it is exact at the mesh points (orange squares), even on ten cells. It still cannot show the inside of the layer, which is smaller than a cell.

For a reduced model the lesson concerns the whole parameter set. A mesh check at one convenient $\mu$ proves nothing about the others.

## The Reduced Model Inherits the Mesh Error

The error of a reduced solution $u_N$ has two parts:

```math
\lVert u - u_N \rVert_V \le \underbrace{\lVert u - u_h \rVert_V}_{\text{mesh}} + \underbrace{\lVert u_h - u_N \rVert_V}_{\text{reduction}}
```

Adding basis functions reduces the second. Nothing done to the reduced model affects the first. The script demonstrates it for $\mu$ between 0.02 and 1, with bases of one to ten solutions.

![Worst error of a reduced basis model against its truth and against the exact solution, for 100 and 800 cells](../../../scripts/algorithms/parametrized_advection_diffusion/truth_error_floor.png)

Measured against the truth (dashed), the error falls steadily and reaches $2.4 \times 10^{-4}$ with ten functions, on both meshes. An error estimator would report this number. Measured against the exact solution (solid), the model on 100 cells stops at 15%, and the one on 800 cells at 1.8%. From the fourth basis function on, the coarse model improves only its agreement with a wrong answer.

Two practical rules follow. Do the mesh study at the parameter values where the solution is hardest, at the edges of the range, with the methods of [Verification and Validation](../cfd/verification_and_validation.md). And stop adding basis functions when the reduction error is a fraction of the mesh error. A finer mesh, on the other hand, costs only offline time, because the online cost does not depend on $N_h$.

## Which Truth in Practice

| Discretization | Galerkin in a subspace? | What it means for a reduced model |
| --- | --- | --- |
| Continuous finite elements | yes | all theory of these notes applies |
| Spectral and [high-order](../high_order/intro.md) elements | yes | the same, with fewer unknowns for smooth solutions |
| Discontinuous Galerkin | no, jumps are penalized | the theory holds in a norm that contains the jumps |
| Stabilized elements (SUPG) | modified test functions | affine only if the stabilization parameter is |
| [Finite volumes](../fvm/intro.md) | no | no error theory of this kind; project the discrete equations with cell volumes as weights |

Most CFD codes are finite volume codes. For them the abstract problem is replaced by the algebraic one. The truth is whatever system the code solves, inner products are sums over cells weighted by volume, and the reduced model is obtained by projecting the code's own operators ([POD-Galerkin Projection](pod_galerkin_projection.md#in-a-finite-volume-code)).

A stable pair of velocity and pressure spaces is a separate requirement. Coercivity passes from a space to its subspaces, but the inf-sup condition does not. It has to be proved for each pair of finite element spaces (Elman, Silvester and Wathen 2014) and checked again for each reduced one.

The cost of one truth solve sets the price of the offline stage. A sparse direct solver in 3D needs about $N_h^2$ operations and $N_h^{4/3}$ memory; multigrid, or a Krylov method with a good preconditioner, needs roughly a fixed number of operations per unknown ([Direct and Iterative Solvers](../cfd/direct_and_iterative_solvers.md)). Exercise 1 shows why the honest comparison is with the second.

## Related Scripts

- [Parametrized Advection–Diffusion](../../../scripts/algorithms/parametrized_advection_diffusion/): solves a 1D advection–diffusion problem for a range of diffusivities with linear finite elements and shows how the stability constants, the oscillations of a coarse mesh and the mesh error limit a reduced basis model.
- [Certified Reduced Basis Method for a Thermal Block](../../../scripts/algorithms/reduced_basis_thermal_block/): builds a certified reduced basis model of steady heat conduction in a 2D thermal block with three parametrized conductivities, using a weak greedy algorithm driven by the residual-based error bound $`\lVert r(\mu) \rVert_{X'}/\alpha_{\mathrm{LB}}(\mu)`$.
- [Grid Convergence Index](../../../scripts/algorithms/grid_convergence_index/): estimates discretization error from three meshes with Richardson extrapolation and the grid convergence index (GCI), following the procedure of Celik et al. (2008).
- [2D Schrödinger Equation Simulation](../../../scripts/simulations/schroedinger_equation/): solves the time-dependent Schrödinger equation for a free particle in two dimensions with the split-step Fourier method and animates the probability density of the spreading wavepacket as a 3D surface.

## Exercises

**Exercise 1.** A truth problem has $N_h = 10^6$ unknowns and a reduced model has $N = 20$. Using the dense direct-solver estimates $O(N_h^3)$ and $O(N^3)$, what is the cost ratio? At $10^9$ floating-point operations per second, how long would each solve take? How does the picture change with an $O(N_h)$ multigrid solver needing about 100 operations per unknown?

<details>
<summary>Answer</summary>

$N_h^3 = 10^{18}$ and $N^3 = 8000$, a ratio of $1.25 \times 10^{14}$. At $10^9$ operations per second the dense truth solve would take $10^9$ s (about 32 years), the reduced solve 8 µs. With multigrid the truth solve costs about $10^8$ operations, 0.1 s, still more than $10^4$ times the reduced solve. The dense estimate exaggerates the gain enormously; the realistic speed-up of a linear reduced model is the ratio of an optimal sparse solve to an $N^3$ dense solve.

</details>

**Exercise 2.** Make the four-cell example parametric: $-\mu u'' = 1$ with $\mu \in [0.1, 10]$. Show that $A_h(\mu) = \mu A_1$ and $\mathbf{u}_h(\mu) = \mathbf{u}_h(1)/\mu$. What does this imply for the discrete solution manifold and the smallest exact reduced basis?

<details>
<summary>Answer</summary>

$`a(\varphi_j, \varphi_i; \mu) = \mu\int\varphi_j'\varphi_i' \, dx`$, so $A_h(\mu) = \mu A_1$, while $\mathbf{f}_h$ does not depend on $\mu$. Then $\mathbf{u}_h(\mu) = (\mu A_1)^{-1}\mathbf{f}_h = \mathbf{u}_h(1)/\mu$. Every truth solution is a multiple of one vector, so the solution manifold lies in a one-dimensional subspace and a reduced basis with $N = 1$ is exact for every $\mu$. Most problems are not this simple, but fast singular value decay of the snapshots reflects the same idea.

</details>

**Exercise 3.** For linear elements, interpolation of $u$ on cells of size $h$ gives a slope error of about $h\lVert u'' \rVert/\sqrt{12}$ if the cells are small enough. How many equal cells are needed for a relative slope error of 1% in $-\mu u'' + u' = 1$ at $\mu = 0.01$? How could one do better?

<details>
<summary>Answer</summary>

Near $x = 1$ the solution behaves like $x - e^{(x-1)/\mu}$, so $\lvert u'' \rvert = e^{(x-1)/\mu}/\mu^2$ and

```math
\lVert u'' \rVert = \frac{1}{\mu^2}\sqrt{\frac{\mu}{2}} = 707, \qquad \lVert u' \rVert = 7.00
```

The relative error is $`h \times 707/(\sqrt{12} \times 7.00) = 29.2\,h`$, so 1% needs $h = 3.4 \times 10^{-4}$, about 2900 cells. The formula also predicts 14.6% for 200 cells; the script finds 14.5%. Nearly all of the error comes from the layer. A mesh with small cells only in the last few percent of the interval reaches the same accuracy with a few hundred.

</details>

**Exercise 4.** Repeat the four-cell example with two cells. Give the matrix, the solution, the relative slope error, and check Pythagoras' relation.

<details>
<summary>Answer</summary>

There is one inner point: $A_h = [4]$, $\mathbf{f}_h = [1/2]$, $u_h(1/2) = 0.125$, again exact. $`\lVert u_h' \rVert^2 = 0.125 \times 4 \times 0.125 = 0.0625`$. The squared error is $1/12 - 0.0625 = 0.0208 = h^2/12$ with $h = 1/2$, and the relative slope error is $\sqrt{0.0208/0.0833} = 0.5$.

</details>

## References

- S. C. Brenner and L. R. Scott, *The Mathematical Theory of Finite Element Methods*, 3rd ed., Springer, 2008.
- A. Ern and J.-L. Guermond, *Theory and Practice of Finite Elements*, Applied Mathematical Sciences 159, Springer, 2004.
- A. Quarteroni and A. Valli, *Numerical Approximation of Partial Differential Equations*, Springer, 1994.
- H. C. Elman, D. J. Silvester and A. J. Wathen, *Finite Elements and Fast Iterative Solvers: with Applications in Incompressible Fluid Dynamics*, 2nd ed., Oxford University Press, 2014.
- A. Quarteroni, A. Manzoni and F. Negri, *Reduced Basis Methods for Partial Differential Equations: An Introduction*, Springer, 2016.
- J. S. Hesthaven, G. Rozza and B. Stamm, *Certified Reduced Basis Methods for Parametrized Partial Differential Equations*, SpringerBriefs in Mathematics, Springer, 2016.
