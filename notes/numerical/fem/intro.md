# Finite Element Method

Hang a cable between two posts and load it. It takes the shape that minimizes its energy. Now suppose that the cable may not bend freely but consists of a few straight rods with hinges. It will still find the shape of least energy, only among fewer possibilities.

That is the finite element method in one picture. Finite differences replace *derivatives* by differences. Finite volumes balance *fluxes*. Finite elements restrict the *solution* to simple pieces and then ask for the best one that can be built from them. "Best" has an exact meaning, and this gives the method the most complete theory of the three. The pieces can be triangles or bricks of any size, which made it the standard tool of structural mechanics.

This note builds the method in one dimension, solves a problem by hand, measures the error, and looks at what goes wrong when it meets fluid flow.

## From an Equation to an Average

Take a cable with tension $1$ under a load $f(x)$, or heat conduction with a source $f(x)$. Both lead to the same equation:

$$
-u'' = f \quad \text{for } 0 < x < 1,
\qquad u(0) = 0,
\qquad u'(1) = g
$$

The left end is fixed, and at the right end the slope is given.

A chain of straight pieces cannot satisfy this. Its second derivative is zero inside each piece and infinite at the hinges. So ask for less. Multiply the equation by a *test function* $v(x)$ and demand only that both sides agree on average, $`-\int u''v\,dx = \int fv\,dx`$. Then integrate by parts to move one derivative over to $v$:

```math
\int_0^1u'v'\, dx - \left[u'v\right]_0^1 = \int_0^1fv\, dx
```

Now only first derivatives appear, and a kinked function is a legitimate candidate. The boundary term takes care of itself. At the left end $u$ is known, so nothing needs to be tested there, and we choose $v(0) = 0$. At the right end $u' = g$ is known and can be inserted. The result is the **weak form**: find $u$ with $u(0) = 0$ such that

```math
\int_0^1u'v'\, dx = \int_0^1fv\, dx + g\, v(1)
\qquad \text{for all } v \text{ with } v(0) = 0
```

Note how differently the two boundary conditions enter. The given value is built into the choice of functions and is called *essential*. The given slope appears in the equation and is called *natural*. If you simply forget the boundary term, the program still runs. It has then solved the problem with $u'(1) = 0$. The companion note, [Weak Formulation of a Reaction–Diffusion Equation](weak_formulation_pde.md), looks at this step more closely.

## Hats

Divide the interval into *elements* and use functions that are straight on each of them. Every such function is a sum of **hat functions** $\phi_i$. The hat number $i$ is $1$ at node $i$, falls linearly to $0$ at the two neighbouring nodes, and is zero everywhere else:

```math
u_h(x) = \sum_jU_j\,\phi_j(x)
```

The coefficient $U_j$ is simply the value at node $j$.

![Three scaled hat functions that add up to the finite element solution, and the error of linear and quadratic elements](../../../scripts/algorithms/fem_1d_poisson/fem_1d_poisson.png)

On the left, three shaded hats add up to the orange chain. The exact solution here is $e^x\sin\pi x$. On the right you see the errors. Quadratic elements, which are parabolas with an additional node in the middle, are far better on the same four elements.

There are as many unknowns $U_j$ as hats, so we need equally many equations. **Galerkin's method** takes the hats themselves as test functions. With $v = \phi_i$ the weak form becomes a linear system:

```math
\sum_jK_{ij}U_j = F_i,
\qquad K_{ij} = \int_0^1\phi_i'\phi_j'\, dx,
\qquad F_i = \int_0^1f\phi_i\, dx + g\,\phi_i(1)
```

$K$ is the *stiffness matrix* and $F$ the *load vector*, names from structural mechanics. Hats that do not overlap give zero, so each row of $K$ has only three entries.

## One Element at a Time

Nobody computes these integrals node by node. A program loops over the elements. On an element of length $h$ only two hats are nonzero, with the slopes $-1/h$ and $+1/h$. Their integrals fill a small matrix, and for constant $f$ each of the two nodes receives half of the element's load:

```math
K^e = \frac1h\begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix},
\qquad
F^e = \frac{fh}{2}\begin{pmatrix} 1 \\ 1 \end{pmatrix}
```

*Assembly* adds these small matrices into the large one at the positions given by the node numbers. The loop is the same for triangles, bricks and curved elements. For quadratic elements with the nodes at $0$, $h/2$ and $h$,

```math
K^e = \frac{1}{3h}\begin{pmatrix} 7 & -8 & 1 \\ -8 & 16 & -8 \\ 1 & -8 & 7 \end{pmatrix},
\qquad
F^e = \frac{fh}{6}\begin{pmatrix} 1 \\ 4 \\ 1 \end{pmatrix}
```

If the coefficients vary, the integrals are computed numerically at a few *Gauss points*. A rule with $q$ points is exact for polynomials up to degree $2q - 1$.

### By Hand

Solve $-u'' = 1$ with $u(0) = 0$ and $u'(1) = 0$ on two elements of length $\frac12$. Each element contributes

```math
K^e = \begin{pmatrix} 2 & -2 \\ -2 & 2 \end{pmatrix},
\qquad
F^e = \begin{pmatrix} \frac14 \\ \frac14 \end{pmatrix}
```

The middle node belongs to both, so its entries add up:

```math
\begin{pmatrix} 2 & -2 & 0 \\ -2 & 4 & -2 \\ 0 & -2 & 2 \end{pmatrix}
\begin{pmatrix} U_0 \\ U_1 \\ U_2 \end{pmatrix} =
\begin{pmatrix} \frac14 \\ \frac12 \\ \frac14 \end{pmatrix}
```

$U_0 = 0$ is known. Its row is dropped, and two equations remain:

$$
4U_1 - 2U_2 = \tfrac12,
\qquad - 2U_1 + 2U_2 = \tfrac14
$$

Adding them gives $U_1 = \frac38$, and then $U_2 = \frac12$. The exact solution is $u = x - \frac12x^2$, with $u(\frac12) = \frac38$ and $u(1) = \frac12$. Both values are exact.

This is no accident. For $-u'' = f$ in one dimension, linear elements are exact at the nodes for every load, as long as its integrals are. The script finds $9\times10^{-16}$ on four elements. It is a peculiarity of this equation. It is lost when the conductivity varies within an element, and in two dimensions.

## How Good Is It?

Subtract the discrete equations from the exact ones, both with the same test function $v_h$ from the space of chains:

```math
\int_0^1(u - u_h)'\, v_h'\, dx = 0
\qquad \text{for all } v_h
```

The error is *orthogonal* to everything the method can represent, like the perpendicular dropped from a point onto a plane. And the foot of the perpendicular is the closest point. So $u_h$ is the best approximation of $u$ in the space, if the distance is measured by

```math
\| w\|_a^2 = \int_0^1w'^2\, dx
```

This is the energy from the opening picture. It turns a difficult question about a method into an easy one about functions: how well can a chain of straight pieces follow a given curve? For smooth $u$ and pieces of degree $p$, the answer is that the slope is off by about $h^p$ and the value by about $h^{p+1}$:

```math
\|(u - u_h)'\| \le C\, h^p,
\qquad \| u - u_h\| \le C\, h^{p+1}
```

![Convergence for a smooth solution, and for one with an infinite slope](../../../scripts/algorithms/fem_1d_poisson/fem_convergence.png)

The left panel confirms this. On 128 elements, linear elements have an error of $8.5\times10^{-5}$ and quadratic ones $1.0\times10^{-7}$, with twice as many unknowns.

The constant $C$ contains higher derivatives of $u$, and here lies the limit of the theory. On the right, the solution $x^{3/4} - x$ starts with an infinite slope at $x = 0$, as solutions do at sharp inward corners. On equal elements the error of the slope falls only as $h^{1/4}$. To halve it, one needs 16 times as many elements. Elements of higher degree would not help, for a parabola is no better at following an infinite slope. What helps is the mesh. With nodes at $x_i = (i/n)^5$, crowded towards the corner, the full first order comes back. On 256 elements the error is $0.003$ instead of $0.089$. This is why finite element programs refine adaptively.

## Triangles

In two dimensions the hat becomes a pyramid, $1$ at one node and falling to $0$ along all triangles around it. On a triangle with the corners $(x_k, y_k)$ and the area $A$ its slope is constant:

```math
\nabla\phi_1 = \frac{1}{2A}\begin{pmatrix} y_2 - y_3 \\ x_3 - x_2 \end{pmatrix},
\qquad
K^e_{ij} = A\,\nabla\phi_i\cdot\nabla\phi_j
```

and the same for the other corners in cyclic order. Take the triangle with the corners $(0, 0)$, $(h, 0)$ and $(0, h)$. The three gradients are $(-1, -1)/h$, $(1, 0)/h$ and $(0, 1)/h$, the area is $h^2/2$, and

```math
K^e = \frac12\begin{pmatrix} 2 & -1 & -1 \\ -1 & 1 & 0 \\ -1 & 0 & 1 \end{pmatrix}
```

If all squares of a grid are cut into such triangles, the assembled row of an inner node reads $4, -1, -1, -1, -1$. That is the five-point formula of [finite differences](../fdm/intro.md), multiplied by $h^2$. On regular meshes the methods meet. The difference shows on irregular ones, where the element loop does not change at all.

The shape of the triangles matters. When one angle approaches $180^\circ$, the error of the slope grows without bound. See [Mesh Quality](../../../practice/mesh_generation/mesh_quality.md).

## What Changes in Fluid Flow

The cable has an energy to minimize. A flow in general has not, and two difficulties follow.

### Convection

Add convection: $`Pe\,u' = u''`$, with $u = 1$ at the inlet and $u = 0$ at the outlet. $Pe$ is the Péclet number of the whole duct.

![The plain Galerkin method and streamline upwinding at high Péclet number](../../../scripts/algorithms/fem_1d_poisson/fem_convection.png)

With $Pe = 50$ on ten elements the plain method overshoots to $1.43$. On equal linear elements it gives exactly the equations of central differencing, and it fails under the same condition, when the cell Péclet number $`Pe\,h`$ (here $5$) exceeds $2$. The integral form does not protect against it.

The remedy of Brooks and Hughes (1982) is to tilt the test functions, so that each node listens more to its upstream side. The test function becomes $`v + \tau\,\mathbf{u}\cdot\nabla v`$ with a time $\tau \approx h/(2|\mathbf{u}|)$. This is called *SUPG*, for streamline upwind Petrov–Galerkin. It acts like diffusion along the streamlines only, so there is no smearing across them as in [simple upwinding](../fvm/convection_schemes.md). And because the whole equation is multiplied by the tilted function, not just the convection term, the exact solution still satisfies it, and the accuracy is not lost. In this one-dimensional case, with the optimal $\tau$, the values at the nodes are exact.

### Pressure

In incompressible flow the pressure enforces $\nabla\cdot\mathbf{u} = 0$, one condition for each pressure unknown. If there are too many of them, the velocity has no freedom left, or some pressure patterns go unnoticed, just like the [checkerboard](../fvm/pressure_velocity_coupling.md) of finite volumes. The velocity space must be rich enough for the pressure space. The precise statement is the *inf–sup condition*: for every pressure $q$ there must be a velocity $\mathbf{v}$ whose divergence notices it,

```math
\max_{\mathbf{v}} \frac{\int q\,\nabla\cdot\mathbf{v}\,dV}{\|\nabla\mathbf{v}\|} \ge
\beta\,\| q\|
```

with a constant $\beta > 0$ that does not shrink as the mesh is refined.

| Velocity | Pressure | Stable? | Error of the velocity gradient |
| --- | --- | --- | --- |
| linear | linear | no |  |
| linear | constant | no |  |
| linear plus a bubble in each element (MINI) | linear | yes | $O(h)$ |
| quadratic (Taylor–Hood) | linear | yes | $O(h^2)$ |

The first line is the most convenient to program. It can be used if a stabilizing term is added to the continuity equation (Hughes, Franca and Balestra 1986), which does what Rhie–Chow interpolation does for finite volumes.

## When to Use Finite Elements

They are at their best for solids, heat, slow viscous flow and problems that combine these, on complicated shapes and with an error one can estimate. For flows with strong convection or shocks, finite volumes are more common. They conserve mass and momentum in each cell, while continuous finite elements satisfy a balance only in a weighted sense around each node. The [discontinuous Galerkin method](../high_order/intro.md) combines the two ideas.

## Related Scripts

- [1D Poisson Equation With Finite Elements](../../../scripts/algorithms/fem_1d_poisson/): solves the 1D Poisson equation $-u'' = f$ on $(0, 1)$ with homogeneous Dirichlet conditions by the Galerkin finite element method with linear (P1) and quadratic (P2) Lagrange elements, and confirms the a priori error estimates: the $L^2$ error falls as $h^{p+1}$ and the $H^1$ error as $h^p$.
- [Discontinuous Galerkin Linear Advection](../../../scripts/algorithms/dg_linear_advection/): solves the 1D periodic linear advection equation $`u_t + a\,u_x = 0`$ with the discontinuous Galerkin (DG) method, using Legendre polynomials of degree $p = 0$ to 3 in every element, an upwind numerical flux and the three-stage SSP Runge–Kutta method, and confirms that the error falls as $h^{p+1}$.
- [Axial Bar Finite Elements](../../../scripts/algorithms/materials_axial_bar_fem/): solves statically indeterminate axial bars with two-node finite elements and checks them against the hand solution from equilibrium and compatibility.
- [Plane Truss Solver](../../../scripts/algorithms/statics_truss_solver/): Solves a plane pin-jointed truss by the method of joints and by the direct stiffness method, finds the free motion of a mechanism, and draws the forces.
- [Shear and Moment Diagrams of Beams](../../../scripts/algorithms/beams_shear_moment_diagrams/): solves statically determinate and indeterminate beams with Euler–Bernoulli finite elements and draws the load, shear-force, bending-moment and deflection diagrams with their extreme values.

## Exercises

**Exercise 1.** Solve $-u'' = 1$ with $u(0) = u(1) = 0$ on three equal elements, and compare the nodal values with $u = \frac12x(1 - x)$. What is the largest error between the nodes?

<details>
<summary>Answer</summary>

With $1/h = 3$ and $F_i = \frac13$ at the inner nodes: $6U_1 - 3U_2 = \frac13$ and $-3U_1 + 6U_2 = \frac13$, so $U_1 = U_2 = \frac19$. The exact values are $\frac12 \times \frac13 \times \frac23 = \frac19$.

Between two nodes the exact solution is a parabola with $u'' = -1$ above its chord. The largest distance is $h^2/8 = \frac{1}{72} = 0.0139$. In the middle element, for example, $u(\frac12) = 0.125$ and the chord is at $0.111$.

</details>

**Exercise 2.** The conductivity of a rod is $\kappa(x) = 1 + x$. Compute the stiffness matrix of the linear element from $x = 0.5$ to $x = 1$, with $`K^e_{ij} = \int\kappa\,\phi_i'\phi_j'\,dx`$.

<details>
<summary>Answer</summary>

The slopes are $\pm2$, and $`\int_{0.5}^1(1 + x)\,dx = 0.875`$. All entries are $\pm4 \times 0.875 = \pm3.5$. A linear element sees only the mean conductivity, $1.75$, divided by $h$.

</details>

**Exercise 3.** In the hand example, replace the condition at the right end by $u'(1) = 1$. Which entry changes, and what is the solution?

<details>
<summary>Answer</summary>

Only the last load, by $`g\,\phi_2(1) = 1`$: it becomes $\frac54$. From $4U_1 - 2U_2 = \frac12$ and $-2U_1 + 2U_2 = \frac54$ follow $U_1 = \frac78$ and $U_2 = \frac32$. The exact solution is $u = 2x - \frac12x^2$, with the same values.

</details>

**Exercise 4.** For $u = e^x\sin\pi x$ the errors on 128 elements are $8.531\times10^{-5}$ (linear) and $1.037\times10^{-7}$ (quadratic). How many elements and unknowns does each type need for an error of $10^{-6}$?

<details>
<summary>Answer</summary>

Linear: the error must fall by $85.3$, so $n = 128\sqrt{85.3} = 1183$ elements and $1182$ unknowns.

Quadratic: it may grow by $9.64$, so $n = 128/9.64^{1/3} = 60.1$, rounded up to $61$ elements with $2 \times 61 - 1 = 121$ unknowns. That is a tenth of the unknowns. The script confirms both: $9.99\times10^{-7}$ and $9.58\times10^{-7}$.

</details>

**Exercise 5.** Count unknowns and constraints on a large square grid of $n \times n$ squares, each cut into two triangles, for velocity linear and pressure constant per triangle. Why can this pair not work?

<details>
<summary>Answer</summary>

There are about $n^2$ nodes with two velocity components each: $2n^2$ unknowns. There are $2n^2$ triangles, and each imposes one condition $\nabla\cdot\mathbf{u} = 0$. The constraints use up all the freedom of the velocity, and hardly anything is left to satisfy the momentum equation. The velocity *locks*.

</details>

## References

- S. C. Brenner and L. R. Scott, *The Mathematical Theory of Finite Element Methods*, 3rd ed., Springer, 2008.
- H. C. Elman, D. J. Silvester and A. J. Wathen, *Finite Elements and Fast Iterative Solvers: with Applications in Incompressible Fluid Dynamics*, 2nd ed., Oxford University Press, 2014.
- T. J. R. Hughes, *The Finite Element Method: Linear Static and Dynamic Finite Element Analysis*, Dover, 2000.
- O. C. Zienkiewicz, R. L. Taylor and J. Z. Zhu, *The Finite Element Method: Its Basis and Fundamentals*, 7th ed., Butterworth-Heinemann, 2013.
- G. Strang and G. J. Fix, *An Analysis of the Finite Element Method*, Prentice-Hall, 1973.
- A. N. Brooks and T. J. R. Hughes, "Streamline upwind/Petrov–Galerkin formulations for convection dominated flows with particular emphasis on the incompressible Navier–Stokes equations", *Computer Methods in Applied Mechanics and Engineering*, 32(1–3), 199–259, 1982.
- T. J. R. Hughes, L. P. Franca and M. Balestra, "A new finite element formulation for computational fluid dynamics: V. Circumventing the Babuška–Brezzi condition", *Computer Methods in Applied Mechanics and Engineering*, 59(1), 85–99, 1986.
- C. Taylor and P. Hood, "A numerical solution of the Navier–Stokes equations using the finite element technique", *Computers & Fluids*, 1(1), 73–100, 1973.
