# Direct and Iterative Solvers

The method taught in school for solving linear equations, eliminating one unknown after the other, is exact, reliable and more than two thousand years old. Give it the pressure equation of a flow with ten million cells and it will ask for several terabytes of memory. CFD codes solve this equation many times per time step on ordinary computers, and they do it by guessing.

Guessing and improving sounds inferior to an exact method. This note explains why it wins, why the simplest way of improving a guess becomes hopeless on fine grids, and how one good idea, treating slow errors on a coarse grid, makes the cost proportional to the number of cells. How the nonlinear flow equations turn into linear ones in the first place is the subject of [Dealing with Nonlinearity](./dealing_with_nonlinearity.md).

## What the Matrix Looks Like

Each discrete equation links a cell to its neighbours. For diffusion or pressure on a square grid with spacing $h$, the equation $-\nabla^2\varphi = f$ becomes

$$
4\varphi_P - \varphi_N - \varphi_S - \varphi_E - \varphi_W = h^2f_P
$$

Write all of them as $A\boldsymbol\varphi = \mathbf{b}$. With a million cells, $A$ has a million rows with five entries each. Everything else is zero, and storing only the entries that are not is the first rule of the trade.

The neighbours to the left and right are next to $P$ in the numbering. Those above and below are a whole grid row away. On an $n\times n$ grid the entries therefore reach out to a distance $b = n$ from the diagonal, the **bandwidth**. In three dimensions it is $n^2$.

What else matters is whether the matrix is **symmetric** and **positive definite**, as it is for diffusion and pressure, or not symmetric, as it is once convection is present. In the first case better methods exist.

## Elimination, and What It Leaves Behind

If each unknown has only two neighbours, elimination is unbeatable. Take

```math
\begin{bmatrix} 4 & -1 & 0 \\ -1 & 4 & -1 \\ 0 & -1 & 4 \end{bmatrix}
\begin{bmatrix} \varphi_1 \\ \varphi_2 \\ \varphi_3 \end{bmatrix} =
\begin{bmatrix} 2 \\ 4 \\ 10 \end{bmatrix}
```

The first equation gives $\varphi_1 = 0.5 + 0.25\varphi_2$. Insert it into the second: $3.75\varphi_2 = 4.5 + \varphi_3$, so $\varphi_2 = 1.2 + 0.2667\varphi_3$. Insert that into the third: $3.7333\varphi_3 = 11.2$, so $\varphi_3 = 3$. Going back, $\varphi_2 = 2$ and $\varphi_1 = 1$.

One pass forward and one back, about eight operations per unknown. This is the **Thomas algorithm** for tridiagonal matrices. In general, with entries $a_i$, $d_i$, $c_i$ below, on and above the diagonal, the forward pass computes

```math
c'_i = \frac{c_i}{d_i - a_ic'_{i-1}},
\qquad b'_i = \frac{b_i - a_ib'_{i-1}}{d_i - a_ic'_{i-1}}
```

and the backward pass $`\varphi_i = b'_i - c'_i\varphi_{i+1}`$. It needs no reordering of equations if the diagonal entry of each row is at least as large as the others together, which diffusion and upwind convection guarantee.

In two dimensions something unpleasant happens. Eliminate the unknown $P$ from the five-point equations. Its equation expresses $\varphi_P$ by its four neighbours, and each of the four now contains the other three. Cells that had nothing to do with each other have become coupled. New nonzero entries appear in the matrix. This is **fill-in**.

![Nonzero entries of a five-point matrix, of its factors, and of its factors after reordering](../../../scripts/algorithms/iterative_linear_solvers/matrix_fill_in.png)

The matrix on the left belongs to a small grid of $15\times15$ cells and has 1065 entries. Elimination turns it into two triangular **factors**, $A = LU$. With row-by-row numbering (centre) nearly the whole band has filled up, 6553 entries. A cleverer order of elimination (right) halves that.

For a small grid this is no problem. But the filled band has about $n^2\times2n$ entries, while the matrix has $5n^2$, so the ratio grows with the grid. At $127\times127$ the script finds 80,137 entries in the matrix and 4.1 million in the factors, or 0.64 million after reordering. The work grows even faster, as $Nb^2$ for $N$ unknowns:

| Grid | Unknowns $N$ | Bandwidth | Entries of the factors | Work |
| --- | --- | --- | --- | --- |
| Line | $n$ | 1 | $N$ | $N$ |
| Square | $n^2$ | $n$ | $N^{3/2}$ | $N^2$ |
| Cube | $n^3$ | $n^2$ | $N^{5/3}$ | $N^{7/3}$ |

A cube of $10^7$ cells has a bandwidth of 46,000. One factor contains $4.6\times10^{11}$ numbers, 3.7 terabytes. The best orderings (George, 1973) reduce the storage in three dimensions to order $N^{4/3}$ and the work to $N^2$, which moves the limit but does not remove it. Direct solvers are excellent for two-dimensional problems and for moderate three-dimensional ones, especially if many right-hand sides share one matrix.

## Improving a Guess

Now forget about being exact. Start with zeros and let each cell correct its own value so that its own equation holds, using whatever its neighbours have at the moment. For the system above:

|  | $\varphi_1$ | $\varphi_2$ | $\varphi_3$ |
| --- | --: | --: | --: |
| Start | 0 | 0 | 0 |
| Jacobi, 1st pass | 0.5 | 1 | 2.5 |
| Jacobi, 2nd pass | 0.75 | 1.75 | 2.75 |
| Gauss–Seidel, 1st pass | 0.5 | 1.125 | 2.7813 |
| Gauss–Seidel, 2nd pass | 0.7813 | 1.8906 | 2.9727 |
| Exact | 1 | 2 | 3 |

**Jacobi's method** uses the values of the previous pass throughout. **Gauss–Seidel** uses each new value as soon as it is known. Neither touches a zero of the matrix, so there is no fill-in and hardly any memory.

How quickly does the error disappear? Each pass multiplies the vector of errors by a fixed matrix $G$. After many passes only the slowest component is left, and it shrinks by a factor $\rho$ per pass, the **spectral radius** of $G$. To gain $m$ decimal digits takes

$$
k \approx \frac{m\ln10}{-\ln\rho}
$$

passes. In the small example $\rho = 0.35$ for Jacobi and $0.125$ for Gauss–Seidel, and a few passes suffice. For the pressure equation on a grid with spacing $h$ in a unit square (Young, 1954)

$$
\rho_{Jacobi} = \cos\pi h \approx 1 - \tfrac12\pi^2h^2,
\qquad \rho_{GS} = \cos^2\pi h
$$

On $127\times127$ cells $\rho_{Jacobi} = 0.99970$. Eight digits take more than 60,000 passes by this formula. Halving $h$ makes it four times as many, on four times as many cells.

The cause can be understood without matrices. In one pass a cell hears only from its neighbours. News from the wall travels one cell per pass and is watered down on the way, like a rumour. This is diffusion, and diffusion across $n$ cells takes of order $n^2$ steps.

**Over-relaxation** (SOR) helps. If each correction is enlarged by a factor $\omega$ between 1 and 2, and $\omega$ is chosen well, the number of passes grows only like $n$. The best value here is $\omega = 2/(1 + \sin\pi h)$, 1.91 for 63 cells per side. For less regular problems it is not known in advance.

## Choosing the Direction of the Next Step

Relaxation corrects each cell in isolation. One can also take a step for all cells together. After a pass, the **residual** $\mathbf{r} = \mathbf{b} - A\boldsymbol\varphi$ tells how badly each equation is violated. Go in that direction, but how far? And how to avoid undoing the previous step?

For symmetric positive definite matrices the **conjugate gradient method** (CG; Hestenes and Stiefel, 1952) answers both questions. It keeps a search direction $\mathbf{p}$, and in each iteration

```math
\alpha = \frac{\mathbf{r}^T\mathbf{r}}{\mathbf{p}^TA\mathbf{p}},
\qquad \boldsymbol\varphi \leftarrow \boldsymbol\varphi + \alpha\mathbf{p},
\qquad \mathbf{r}' = \mathbf{r} - \alpha A\mathbf{p},
\qquad \mathbf{p} \leftarrow \mathbf{r}' + \frac{\mathbf{r}'^T\mathbf{r}'}{\mathbf{r}^T\mathbf{r}}\mathbf{p}
```

The step length $\alpha$ is the best possible in the direction $\mathbf{p}$. The last term turns the new direction so that all earlier progress is kept. After $k$ iterations the error is the smallest that can be had by combining $\mathbf{r}, A\mathbf{r}, A^2\mathbf{r}, \dots$ up to $k$ terms, a set of vectors called a **Krylov space**. The matrix is used only to multiply a vector.

The number of iterations is governed by the **condition number** $\kappa$, the ratio of the largest to the smallest eigenvalue. For the pressure equation $\kappa \approx 4/(\pi h)^2$. The error falls at least as fast as

$$
2\left(\frac{\sqrt\kappa - 1}{\sqrt\kappa + 1}\right)^k
$$

which gives an iteration count proportional to $\sqrt\kappa$, that is to $n$. This equals the best SOR, and there is no parameter to tune.

With convection the matrix is not symmetric and the short recursion no longer exists. **GMRES** (Saad and Schultz, 1986) keeps all previous directions and finds the smallest residual among them. Since this takes more and more memory, it is restarted every 20 to 100 iterations. **BiCGStab** (van der Vorst, 1992) gets by with little memory and accepts a bumpy convergence.

All of them become much faster with a **preconditioner** $P$, a rough approximation of $A$ that is easy to solve. One applies the method to $P^{-1}A\boldsymbol\varphi = P^{-1}\mathbf{b}$, whose condition number is smaller. The diagonal of $A$ is the simplest choice and repairs bad scaling. An **incomplete factorization** (ILU) performs elimination but throws away all fill-in; it typically reduces the count several times over, though it still grows with $n$. The best preconditioner for pressure is the method of the next section.

## Multigrid: Let the Coarse Grid Do It

Look again at relaxation, but at the shape of the error and not only its size.

![An error with two wavelengths under weighted Jacobi, and the damping factor of every mode](../../../scripts/algorithms/iterative_linear_solvers/multigrid_smoothing.png)

The initial error is the sum of a long wave and a short one. After a single pass the short wave is nearly gone. After ten passes the long wave is almost untouched. Relaxation is a very good smoother and a very poor solver.

The right panel shows the factor per pass for all wavelengths. The version used here goes only $\omega = 2/3$ of Jacobi's way. All waves in the shaded half are reduced to a third or less in each pass. Plain Jacobi (red) lacks this property; it leaves the shortest wave as it is, with the sign reversed.

Now comes the idea. After a few passes the remaining error is smooth, and a smooth function does not need a fine grid. Transfer the problem for the error to a grid with twice the spacing. There, waves look shorter in terms of cells, and half of those that were slow are now fast. In addition a pass costs a quarter of the work in two dimensions, an eighth in three.

**Three unknowns by hand.** Take $-\varphi'' = f$ on four intervals with $\varphi = 0$ at both ends and $h^2f = 1$. The equations are $-\varphi_{i-1} + 2\varphi_i - \varphi_{i+1} = 1$, with the solution $(1.5,\ 2,\ 1.5)$.

1. *Smooth.* One pass of weighted Jacobi from zero, $\varphi_i \leftarrow \varphi_i + \tfrac23\cdot\tfrac12r_i$, gives $(\tfrac13, \tfrac13, \tfrac13)$.
2. *Residual.* What is left of each equation: $(\tfrac23, 1, \tfrac23)$.
3. *Go to the coarse grid.* It has one unknown, in the middle. Its right-hand side is a weighted mean of the residuals, $\tfrac14\cdot\tfrac23 + \tfrac12\cdot1 + \tfrac14\cdot\tfrac23 = \tfrac56$.
4. *Solve there.* With twice the spacing the equation is $2e = 4\times\tfrac56$, so $e = \tfrac53$.
5. *Come back.* The middle point receives $\tfrac53$, its neighbours by interpolation half of it, $\tfrac56$. The new solution is $(1.167,\ 2,\ 1.167)$.

The middle is exact, and the largest error has fallen from 2 to 0.33. Three passes of weighted Jacobi alone would have given $(0.741,\ 0.926,\ 0.741)$ and an error of 1.07.

On a real grid step 4 is not solved but treated by the same recipe, on a still coarser grid, and so on down to a few cells. The path down and up again is called a **V-cycle**. All coarse grids together cost only $\tfrac14 + \tfrac1{16} + \dots = \tfrac13$ of the finest one.

![Residual histories on 63 × 63 unknowns, and iteration counts on four grids](../../../scripts/algorithms/iterative_linear_solvers/iterative_linear_solvers.png)

The figure and the table compare the methods for a random source term. All runs stop when the residual has fallen by $10^{-8}$.

| $n$ | $\kappa$ | Jacobi | Gauss–Seidel | SOR | CG | Multigrid |
| --: | --: | --: | --: | --: | --: | --: |
| 15 | 103 | 813 | 389 | 51 | 49 | 7 |
| 31 | 414 | 3,040 | 1,556 | 106 | 99 | 7 |
| 63 | 1,659 | 12,121 | 6,156 | 217 | 194 | 7 |
| 127 | 6,640 | 46,436 | 23,564 | 435 | 388 | 7 |

Read the columns from top to bottom. When $n$ doubles, Jacobi and Gauss–Seidel need four times as many iterations, SOR and CG twice as many, and multigrid the same seven. (Jacobi's 46,436 is less than the 60,000 estimated above, because the residual hides the slowest component, as the note on [Iterative Convergence](./iterative_convergence.md) explains.) Seven cycles with three smoothing passes each are about as much work as 40 passes of Gauss–Seidel. On the finest grid of the table that is a factor of 600, and it quadruples each time $n$ doubles.

**Limits.** The weak point of multigrid is error that relaxation does not smooth. In the flat cells of a boundary layer the coupling across the layer is thousands of times stronger than along it, and relaxation smooths only in the strong direction. The remedy is to solve whole lines of cells with the Thomas algorithm, or to coarsen in one direction only. On unstructured meshes there is no obvious coarse grid. **Algebraic multigrid** (AMG) builds one from the size of the matrix entries. It is the default for pressure in many codes; OpenFOAM calls its solver GAMG.

## What to Use

| Problem | Good choice |
| --- | --- |
| One-dimensional problems, lines of cells | Thomas algorithm |
| Small or two-dimensional problems, many right-hand sides | Sparse direct solver |
| Pressure | Multigrid, or CG with multigrid or incomplete factorization as preconditioner |
| Momentum, temperature, turbulence quantities one at a time | A few passes of Gauss–Seidel, or BiCGStab with ILU |
| Coupled systems from Newton's method | GMRES with ILU or multigrid by blocks |

The second to last row needs so little because the time step or the relaxation factor strengthens the diagonal, which makes these systems similar to the $3\times3$ example. Pressure has no such help. Information in it really does cross the whole domain, and that is where the computing time goes.

Do not solve more accurately than needed. Inside a nonlinear iteration the matrix will change in a moment, and a reduction of the residual by a factor of 10 is often enough. The pressure in an unsteady incompressible calculation is an exception. Whatever error is left there becomes mass that appears or disappears, and tolerances of $10^{-6}$ are usual. How to judge what is enough is the subject of [Iterative Convergence](./iterative_convergence.md).

## Related Scripts

- [Iterative Linear Solvers on the Poisson Equation](../../../scripts/algorithms/iterative_linear_solvers/): solves the 2D Poisson equation on an $N \times N$ grid with Jacobi, Gauss–Seidel, SOR with the optimal relaxation factor, conjugate gradients and a geometric multigrid V-cycle, and compares how many iterations each needs as the grid is refined.
- [Residual Monitoring During an Iterative Solve](../../../scripts/algorithms/residual_monitoring/): follows a Gauss–Seidel solve of the 2D Poisson equation sweep by sweep and records everything a CFD user might look at to decide whether the run has converged: the residual with two normalisations, the change between iterates, the true iterative error, and an integral quantity (the flux through a wall).
- [Variation of Residual with Iteration](../../../scripts/plots/variation_of_residual/): solves the 1D Laplace equation with Gauss-Seidel iteration on a 100-point grid and plots the normalised residual against iteration number on a logarithmic scale.
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [Laplace Equation Maze Solver](../../../scripts/simulations/laplace_equation_maze_solver/): solves a randomly generated maze by computing a potential that satisfies Laplace's equation in the maze passages and then following the potential uphill from the entrance to the exit.
- [Picard Iteration and Newton's Method for Steady Burgers](../../../scripts/algorithms/picard_vs_newton/): solves the discretized steady viscous Burgers equation, a 1D model of the convective nonlinearity in the Navier–Stokes equations, with Picard iteration and Newton's method and compares their convergence.
- [Simplified Real-Time Fluid Dynamics Simulator](../../../scripts/simulations/simplified_real_time_fluid_dynamics_simulator/): is an interactive 2D smoke simulation that uses Jos Stam's Stable Fluids algorithm (1999) to approximate the incompressible Navier-Stokes equations fast enough to run in real time in a Matplotlib window.

## Exercises

**Exercise 1.** Solve the system with diagonal 3, off-diagonals $-1$ and right-hand side $(1, 2, 7)$ with the Thomas algorithm. Then do two passes of Gauss–Seidel from zero.

<details>
<summary>Answer</summary>

Forward: $c'_1 = -0.3333$, $b'_1 = 0.3333$. Then the pivot is $3 - 0.3333 = 2.6667$, $c'_2 = -0.375$, $b'_2 = 2.3333/2.6667 = 0.875$. Then the pivot is $2.625$ and $b'_3 = 7.875/2.625 = 3$.

Back: $\varphi_3 = 3$, $\varphi_2 = 0.875 + 0.375\times3 = 2$, $\varphi_1 = 0.3333 + 0.3333\times2 = 1$.

Gauss–Seidel: $(0.3333,\ 0.7778,\ 2.5926)$, then $(0.5926,\ 1.7284,\ 2.9095)$.

</details>

**Exercise 2.** A bar is divided into 100 intervals and its steady temperature is computed with Jacobi's method, $\rho = \cos\pi h$ with $h = 0.01$. How many passes reduce the error by a factor of a million? How many does an unsteady implicit step need, where the iteration matrix has $\rho = \dfrac{2r\cos\pi h}{1 + 2r}$ with $r = 1$?

<details>
<summary>Answer</summary>

$\rho = 0.999507$ and $13.816/0.0004936 = 27{,}990$ passes.

With $r = 1$: $\rho = 0.6663$ and $13.816/0.4060 = 34$ passes. The time step makes the diagonal strong. Each cell depends mostly on its own past and hardly on distant cells.

</details>

**Exercise 3.** Compare the work of banded elimination, about $2Nb^2$ operations, with that of seven V-cycles on $127\times127$ and on $1023\times1023$ unknowns. Count a V-cycle as 60 operations per unknown.

<details>
<summary>Answer</summary>

On $127^2 = 16{,}129$ unknowns: $2\times16129\times127^2 = 5.2\times10^8$ against $7\times60\times16129 = 6.8\times10^6$, a factor of 77.

On $1023^2 = 1.05\times10^6$ unknowns: $2.2\times10^{12}$ against $4.4\times10^8$, a factor of 5000.

</details>

**Exercise 4.** Use the CG bound to estimate the number of iterations that reduce the error by $10^{-8}$ on the $63\times63$ grid, $\kappa = 1659$. Compare with the table. Why is the bound pessimistic?

<details>
<summary>Answer</summary>

For large $\kappa$ the bound is $2e^{-2k/\sqrt\kappa}$, so $`k = \tfrac12\sqrt\kappa\,\ln(2\times10^8) = \tfrac12\times40.7\times19.1 = 389`$.

The table has 194. The bound assumes the worst possible spread of eigenvalues between the smallest and the largest. CG adapts to the eigenvalues that are actually there. In addition, the script monitors the residual, which is not the same as the error.

</details>

**Exercise 5.** A user makes the cells at the wall ten times flatter, and the multigrid solver that needed 7 cycles now needs 80. What happened? Name a remedy.

<details>
<summary>Answer</summary>

In a cell with height $\Delta y$ and length $\Delta x$, the coupling across is $(\Delta x/\Delta y)^2$ times as strong as along the wall. Flattening the cells tenfold makes this ratio a hundred times larger.

Relaxation then smooths the error only across the layer. Along the wall it stays rough, and the coarse grid cannot represent it. Remedies are line relaxation, which solves each column of cells across the layer exactly, coarsening across the layer only, or using multigrid as a preconditioner for CG, which deals well with a few stubborn components.

</details>

## References

- Saad, Y., *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM, 2003.
- Briggs, W. L., Henson, V. E., and McCormick, S. F., *A Multigrid Tutorial*, 2nd ed., SIAM, 2000.
- Golub, G. H., and Van Loan, C. F., *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013.
- Hestenes, M. R., and Stiefel, E., "Methods of conjugate gradients for solving linear systems", *Journal of Research of the National Bureau of Standards* 49(6), 409–436, 1952.
- Saad, Y., and Schultz, M. H., "GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear systems", *SIAM Journal on Scientific and Statistical Computing* 7(3), 856–869, 1986.
- van der Vorst, H. A., "Bi-CGSTAB: a fast and smoothly converging variant of Bi-CG for the solution of nonsymmetric linear systems", *SIAM Journal on Scientific and Statistical Computing* 13(2), 631–644, 1992.
- Brandt, A., "Multi-level adaptive solutions to boundary-value problems", *Mathematics of Computation* 31(138), 333–390, 1977.
- George, A., "Nested dissection of a regular finite element mesh", *SIAM Journal on Numerical Analysis* 10(2), 345–363, 1973.
- Young, D. M., "Iterative methods for solving partial difference equations of elliptic type", *Transactions of the American Mathematical Society* 76(1), 92–111, 1954.
- Patankar, S. V., *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
