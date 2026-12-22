# Finite Difference Method

A derivative is defined by a limit: take two points on a curve, draw the chord through them, and let the points move together. A computer cannot take the limit. It stores a function as a list of numbers, one for each point of a grid, and between neighbouring points there is nothing. The finite difference method accepts this and simply stops before the limit. It uses the chord in place of the tangent.

Everything else in this note follows from that one decision. How wrong is the chord? What happens when a whole differential equation is rewritten with chords? And why can a rewriting that looks perfectly reasonable produce an answer that is useless? The questions are the same for every other discretization method, but here they can be answered with pencil and paper.

## A Slope from Three Numbers

Suppose we know $\phi = \sin x$ only at $x = 0.5$, $1$ and $1.5$, where it is $0.4794$, $0.8415$ and $0.9975$. What is its slope at $x = 1$? There are three natural answers, depending on which two points we connect:

$$
\text{forward:}\ \frac{0.9975 - 0.8415}{0.5} = 0.312,
\qquad \text{backward:}\ \frac{0.8415 - 0.4794}{0.5} = 0.724,
\qquad \text{central:}\ \frac{0.9975 - 0.4794}{1} = 0.518
$$

![The curve sin x with its tangent at x = 1 and the forward, backward and central chords](../../../scripts/algorithms/finite_difference_stencils/finite_difference_secants.png)

The exact slope is $\cos 1 = 0.540$. The forward chord is too flat, because the curve bends down on its way to the right. The backward chord is too steep for the same reason. The central chord skips the point in the middle, yet it is almost parallel to the tangent: the two errors nearly cancel.

A Taylor series shows how nearly. Let the grid points be $x_i = ih$, a distance $h$ apart, and write $\phi_i$ for the value at $x_i$. The neighbours of point $i$ are

$$
\phi_{i\pm1} = \phi_i \pm h\phi'_i + \frac{h^2}{2}\phi''_i \pm \frac{h^3}{6}\phi'''_i +
\frac{h^4}{24}\phi''''_i \pm \dots
$$

Solve the upper version for $\phi'_i$ and the forward difference appears, together with its error. The lower version gives the backward difference. Subtracting the two removes the term with $\phi''$, the one responsible for the bending, and gives the central difference:

$$
\frac{\phi_{i+1} - \phi_i}{h} = \phi'_i + \frac{h}{2}\phi''_i + \dots,
\qquad \frac{\phi_i - \phi_{i-1}}{h} = \phi'_i - \frac{h}{2}\phi''_i + \dots
$$

$$
\frac{\phi_{i+1} - \phi_{i-1}}{2h} = \phi'_i + \frac{h^2}{6}\phi'''_i + \dots
$$

What is left over when the exact solution is put into the formula is called the **truncation error** $\tau$. If it shrinks like $h^p$ the formula is of **order** $p$. The forward and backward differences are first order, the central difference is second order. Halving $h$ should therefore halve the first two errors and quarter the third:

| $h$ | forward error | backward error | central error |
| --- | --: | --: | --: |
| $0.5$ | $-0.2283$ | $0.1838$ | $-0.02223$ |
| $0.25$ | $-0.1102$ | $0.0990$ | $-0.00561$ |
| $0.125$ | $-0.0539$ | $0.0511$ | $-0.00141$ |

The leading terms do more than give the order. For $h = 0.25$ they predict $-\frac{h}{2}\sin 1 = -0.1052$ and $-\frac{h^2}{6}\cos 1 = -0.00563$, close to what the table shows.

Adding the two Taylor series instead of subtracting them removes the odd derivatives. What remains is a formula for the second derivative, the one that diffusion and viscosity need:

$$
\frac{\phi_{i+1} - 2\phi_i + \phi_{i-1}}{h^2} = \phi''_i + \frac{h^2}{12}\phi''''_i +
\dots
$$

At the edge of a grid there is no neighbour on one side. A second-order slope is still possible if a third point is used, for instance $(3\phi_i - 4\phi_{i-1} + \phi_{i-2})/(2h)$, with the error $-\frac{h^2}{3}\phi'''$. How to find such formulas for any set of points is the subject of [Systematic Finite-Difference Discretization](./discretization.md).

### Truncation Error Against Round-Off

If a smaller $h$ is better, why not take $h = 10^{-14}$? Because a computer rounds. In double precision every stored value carries a relative error of about $\epsilon_{\mathrm{mach}} = 2.2\times10^{-16}$. When the two samples are almost equal, their difference keeps only the last few digits, and dividing by the tiny $h$ magnifies the error in them. The total error is roughly

$$
E(h) \approx C h^p + \frac{\epsilon_{\mathrm{mach}}|\phi|}{h}
$$

which is smallest near $h \sim \epsilon_{\mathrm{mach}}^{1/(p+1)}$.

![Error of three difference formulas for spacings from 1 down to 1e-14](../../../scripts/algorithms/finite_difference_stencils/finite_difference_round_off.png)

The figure shows this for the slope of $e^{\sin x}$ at $x = 1$. Read it from right to left. The errors first fall along straight lines whose slopes are the orders $1$, $2$ and $4$. Then each line meets the dotted one and turns round. The best the forward difference can do is $9.5\times10^{-9}$, at $h = 10^{-8}$. Half of the sixteen digits are lost no matter what we do. The fourth-order formula reaches $3.2\times10^{-13}$, and at a much larger $h$.

A flow solver rarely gets near this limit, because its grid is far too coarse. The limit matters when a derivative of a computed result is taken, such as the change of drag with angle of attack, since an incompletely converged solution has far more noise in it than $10^{-16}$ (Exercise 3).

## A Whole Equation on Five Points

Now the unknown is a function. Take the one-dimensional Poisson problem

$$
-\frac{d^2\phi}{dx^2} = \pi^2 \sin \pi x,
\qquad \phi(0) = \phi(1) = 0
$$

It describes, for example, the steady temperature in a wall that is heated from within and kept cold at both faces. The exact solution is $\phi = \sin\pi x$.

Five points, $h = 1/4$, leave three unknowns. At each of them the second derivative is replaced by the three-point formula, multiplied here by $h^2 = 1/16$:

```math
\begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix}
\begin{pmatrix} \phi_1 \\ \phi_2 \\ \phi_3 \end{pmatrix}
= \frac{\pi^2}{16}\begin{pmatrix} \sin(\pi/4) \\ 1 \\ \sin(3\pi/4) \end{pmatrix}
= \begin{pmatrix} 0.4362 \\ 0.6169 \\ 0.4362 \end{pmatrix}
```

The differential equation has become three linear equations. By symmetry $\phi_3 = \phi_1$. The first row then says $2\phi_1 - \phi_2 = 0.4362$ and the second $2\phi_2 - 2\phi_1 = 0.6169$. Adding them gives

$$
\phi_2 = 1.0530,
\qquad \phi_1 = \phi_3 = 0.7446
$$

against the exact $1$ and $0.7071$. Five points give the peak to about 5%. With $h = 1/8$, $1/16$ and $1/32$ the error at the peak is $1.30\times10^{-2}$, $3.22\times10^{-3}$ and $8.04\times10^{-4}$, a quarter each time.

On a larger grid the matrix keeps its pattern: twos on the diagonal, minus ones beside it, zeros elsewhere. Such a *tridiagonal* system is solved by eliminating once from top to bottom and substituting once from bottom to top (the Thomas algorithm), so the work grows only in proportion to the number of points.

### Why a Small Truncation Error Gives a Small Error

We know that each equation is nearly satisfied by the exact solution. It does not follow automatically that the computed solution is near the exact one. Call the matrix, including the factor $1/h^2$, $A$. The computed values satisfy $A\phi_h = f$, the exact ones satisfy $A\phi = f - \tau$ up to a sign, and so the error $e$ obeys $Ae = \pm\tau$, or

```math
\| e\| \le \| A^{-1}\|\,\|\tau\|
```

Two separate things are needed. The truncation error must vanish with $h$; this is **consistency**. And $`\|A^{-1}\|`$ must stay bounded while the matrix grows; this is **stability**. Together they give **convergence**. For the matrix above $`\|A^{-1}\|`$ is at most $1/8$ in the maximum norm on every grid. With $\tau \le \pi^4h^2/12 = 0.507$ for $h = 1/4$, the error can be at most $0.063$. It was $0.053$.

For equations that march in time the same statement is the *Lax equivalence theorem*: a consistent scheme for a well-posed linear problem converges if and only if it is stable. We will see below what happens when it is not.

## One Careless Formula

The solution of the wall problem is symmetric, so computing the left half should be enough. At $x = 1/2$ the condition is then a slope, $\phi' = 0$, instead of a value. How should it be imposed?

The obvious way is to set the last two values equal, $\phi_2 - \phi_1 = 0$. This is a backward difference. On our five-point grid the first equation becomes $2\phi_1 - \phi_1 = 0.4362$, and the solution is $\phi_1 = \phi_2 = 0.4362$. The peak should be $1$.

A better way is to imagine one more point beyond the boundary, a **ghost node**, whose value makes the *central* difference zero: $\phi_3 = \phi_1$. The ordinary equation for point 2 then reads $2\phi_2 - 2\phi_1 = 0.6169$. This is the equation we had before, and the answer is $1.0530$ again. If the slope is $g$ instead of zero, the ghost value is $\phi_{N+1} = \phi_{N-1} + 2hg$.

![The five-node solution, the ruined half-domain solution, and the convergence of both treatments](../../../scripts/algorithms/finite_difference_stencils/finite_difference_boundary_value.png)

The right panel shows that refinement does not repair the first version quickly. Its error falls only in proportion to $h$: $0.151$ at $h = 1/16$ and $0.076$ at $h = 1/32$. All but one of the equations are second order, and the single first-order one decides the result everywhere, because equal values at the last two nodes mean no heat flows between them. The heat released beyond the midpoint of that interval is simply lost, and it is missing in the whole wall. Always check the order of the boundary formula along with that of the interior. [Boundary Conditions](../cfd/boundary_conditions.md) treats the conditions needed in flow problems.

## Two Dimensions

On a square grid the Laplacian needs the three-point formula once in each direction:

$$
\nabla^2\phi\big|_{i,j} \approx
\frac{\phi_{i+1,j} + \phi_{i-1,j} + \phi_{i,j+1} + \phi_{i,j-1} - 4\phi_{i,j}}{h^2},
\qquad
\tau = \frac{h^2}{12}\left(\frac{\partial^4\phi}{\partial x^4} +
\frac{\partial^4\phi}{\partial y^4}\right) + \dots
$$

Where there are no sources, $\nabla^2\phi = 0$, this *five-point formula* says something simple: each value is the average of its four neighbours.

**Example.** A square plate has its top edge at $100\ ^\circ\text{C}$ and the other three at $0\ ^\circ\text{C}$. Divide it into $3 \times 3$ squares. There are four interior points, an upper pair with temperature $t$ and a lower pair with temperature $b$. The averages are

$$
4t = 100 + 0 + t + b,
\qquad 4b = t + b + 0 + 0
$$

The second equation gives $t = 3b$, and then $t = 37.5\ ^\circ\text{C}$, $b = 12.5\ ^\circ\text{C}$. The exact values are $38.07$ and $11.93$. Four unknowns are good to about half a degree.

A real grid has many more. With $N$ intervals along each side there are $(N-1)^2$ unknowns, and numbering them row by row places a point's upper and lower neighbours $N - 1$ positions away in the matrix. Elimination fills the space in between, and its cost grows like $N^4$. The matrix also becomes ill-conditioned: its *condition number*, the ratio of the largest to the smallest eigenvalue, is about $4/(\pi^2h^2)$, or $4000$ for $N = 100$. This is why large problems are solved by [iterative methods](../cfd/direct_and_iterative_solvers.md) and why those slow down on fine grids unless they are preconditioned.

## Grids with Unequal Spacing

A boundary layer needs small spacing near the wall and nowhere else. If the distances to the left and right neighbours are $h_-$ and $h_+$, Taylor series give

```math
\phi'_i \approx
\frac{h_-^2\,\phi_{i+1} + (h_+^2 - h_-^2)\,\phi_i - h_+^2\,\phi_{i-1}}{h_+ h_-(h_+ + h_-)},
\qquad \phi''_i \approx
\frac{2}{h_+ + h_-}\left(\frac{\phi_{i+1} - \phi_i}{h_+} -
\frac{\phi_i - \phi_{i-1}}{h_-}\right)
```

The first formula remains second order. The second does not: the odd derivatives no longer cancel, and its truncation error starts with $\frac13(h_+ - h_-)\phi'''$, which is first order wherever the spacing changes abruptly.

One would expect the solution to be first order as well. It need not be. Here is the wall problem on a grid whose spacing suddenly doubles in the middle:

| intervals | largest $\tau$ | largest error |
| --: | --: | --: |
| $16$ | $0.178$ | $3.05\times10^{-3}$ |
| $32$ | $0.098$ | $7.62\times10^{-4}$ |
| $64$ | $0.052$ | $1.91\times10^{-4}$ |

The truncation error halves, but the error in the solution falls by four. The second formula is a difference of two fluxes, so whatever is wrong with the flux on one side of a point enters the next equation with the opposite sign. The local errors largely cancel when the system is solved. This idea, to balance fluxes, is the starting point of the [finite volume method](../fvm/intro.md). The size of the error is still affected by abrupt jumps, which is one reason to let neighbouring cells grow by no more than about 20%; see [Boundary-Layer Meshing](../../../practice/mesh_generation/boundary_layers.md).

## Marching in Time, and How It Goes Wrong

Heat the middle of a steel rod to $100\ ^\circ\text{C}$ and hold its ends at $20\ ^\circ\text{C}$. The temperature obeys $`\partial\phi/\partial t = \alpha\,\partial^2\phi/\partial x^2`$ with $\alpha = 1.2\times10^{-5}\ \text{m}^2/\text{s}$. With a forward difference in time, and $n$ counting the time steps, every new value follows from three old ones:

```math
\phi_i^{n+1} = \phi_i^n + r\left(\phi_{i+1}^n - 2\phi_i^n + \phi_{i-1}^n\right),
\qquad r = \frac{\alpha\,\Delta t}{h^2}
```

No system has to be solved. The formula is consistent, and nothing in it looks dangerous. Now compute with $h = 5\ \text{mm}$ and two time steps that differ by a fifth of a second.

![Temperature in a rod computed with r = 0.45 and r = 0.55](../../../scripts/algorithms/finite_difference_stencils/finite_difference_heat_limit.png)

On the left the heat spreads out as it should. On the right a sawtooth has appeared, and it grows with every step.

To see why, feed the formula a pure sawtooth, $\phi_i = (-1)^i$. Its neighbours all have the opposite sign, so the bracket is $-4\phi_i$ and one step multiplies the sawtooth by

$$
G = 1 - 4r
$$

For $r = 0.45$ this is $-0.8$ and the sawtooth dies out. For $r = 0.55$ it is $-1.2$: the sawtooth changes sign and grows by 20% in every step, from whatever small amount of it was present at the start. The limit is $|G| = 1$, so

$$
r \le \frac12
\qquad \text{or}
\qquad \Delta t \le
\frac{h^2}{2\alpha} = \frac{(5\times10^{-3})^2}{2 \times 1.2\times10^{-5}} = 1.04\ \text{s}
$$

The physical reason is that for $r > 1/2$ the old value $\phi_i^n$ enters with the negative weight $1 - 2r$. A point that is hotter than its neighbours is then cooled past their temperature. Halving the spacing divides the permitted step by four, so doubling the resolution of an explicit heat equation costs eight times the work. Implicit schemes avoid the limit by solving a tridiagonal system in each step. [Numerical Stability](../cfd/numerical_stability.md) extends the sawtooth argument to all wavelengths, and [Time Integration](../cfd/time_integration.md) compares the schemes.

## Where the Method Reaches Its Limits

Taylor series assume that the solution is smooth over a few grid points. At a shock, or at a wall that has not been resolved, the terms that were dropped are as large as those that were kept, and the order means nothing. For convection the central difference produces oscillations when the cell Péclet number $uh/\nu$ exceeds $2$; [Convection Schemes](../fvm/convection_schemes.md) explains why and what to do about it.

The method also wants a structured grid, in which every point has a left and a right neighbour. Around a complicated body such a grid must be bent to the surface with a coordinate transformation, or the body must be cut out of it. Finite volumes and finite elements take over there, though their face values and gradients are often the formulas of this note in another guise.

Lastly, a computed answer has the order of its scheme only once the grid is fine enough. Measure the order on at least three grids, as described in [Verification and Validation](../cfd/verification_and_validation.md), before relying on it.

## Related Scripts

- [Finite-Difference Stencils](../../../scripts/algorithms/finite_difference_stencils/): computes finite-difference weights for any set of stencil offsets by solving the Taylor-series (Vandermonde) system, then measures how the error of each stencil depends on the grid spacing and how well it represents each Fourier wavenumber.
- [1D Heat and Wave Equation Simulations](../../../scripts/simulations/1d_heat_and_wave_equations/): solves the 1D heat equation with the implicit Crank–Nicolson scheme and the 1D wave equation with the explicit leapfrog scheme, animating both from the same initial Gaussian pulse.
- [2D Wave Equation Simulation](../../../scripts/simulations/2d_wave_simulation/): solves the 2D scalar wave equation on a square domain with an explicit leapfrog finite difference scheme and animates the result as a 3D surface.
- [Variation of Residual with Iteration](../../../scripts/plots/variation_of_residual/): solves the 1D Laplace equation with Gauss-Seidel iteration on a 100-point grid and plots the normalised residual against iteration number on a logarithmic scale.
- [Laplace Equation Maze Solver](../../../scripts/simulations/laplace_equation_maze_solver/): solves a randomly generated maze by computing a potential that satisfies Laplace's equation in the maze passages and then following the potential uphill from the entrance to the exit.
- [Gray-Scott Reaction-Diffusion Simulation](../../../scripts/simulations/gray_scott_reaction_diffusion/): simulates the Gray-Scott reaction-diffusion system, in which two chemicals that react and diffuse on a periodic square turn a small seeded square into self-replicating spots or branching coral, and animates the concentration of one of them with Matplotlib.
- [Numerical vs. Exact Solution Comparison](../../../scripts/plots/numerical_vs_exact_solution/): solves $du/dx + u = 0$ with $u(0) = 1$ by a first-order finite-difference scheme and compares the result with the exact solution $u(x) = e^{-x}$, plotting the pointwise error.

## Exercises

**Exercise 1.** Water ($\mu = 10^{-3}\ \text{Pa s}$) flows between two plates $H = 2\ \text{mm}$ apart, driven by a pressure drop of $G = 3\ \text{Pa/m}$, so that $`-\mu\,u'' = G`$ and $u = 0$ on both plates. Solve for $u$ with $h = 0.5\ \text{mm}$ and compare with $u = \frac{G}{2\mu}y(H - y)$. Then compute the flow rate per unit width from the nodal values with the trapezoidal rule.

<details>
<summary>Answer</summary>

The right-hand side is $h^2G/\mu = 7.5\times10^{-4}$ m/s. With $u_3 = u_1$, the equations $2u_1 - u_2 = 7.5\times10^{-4}$ and $2u_2 - 2u_1 = 7.5\times10^{-4}$ give $u_2 = 1.5\times10^{-3}$ and $u_1 = 1.125\times10^{-3}$ m/s. Both are exact. The truncation error starts with $\phi''''$, which is zero for a parabola.

The trapezoidal rule gives $`0.5\times10^{-3}(1.125 + 1.5 + 1.125)\times10^{-3} = 1.875\times10^{-6}\ \text{m}^2/\text{s}`$, while the exact flow rate is $`GH^3/(12\mu) = 2.0\times10^{-6}\ \text{m}^2/\text{s}`$. Exact point values do not make every result derived from them exact; here 6% is lost in the integration.

</details>

**Exercise 2.** The slope of $\sin x$ at $x = 1$ is wanted with an error of $10^{-4}$. How large may $h$ be for the forward and for the central difference?

<details>
<summary>Answer</summary>

Use the leading terms. Forward: $\frac{h}{2}\sin 1 = 10^{-4}$ gives $h = 2.4\times10^{-4}$. Central: $\frac{h^2}{6}\cos 1 = 10^{-4}$ gives $h = 0.033$. The second-order formula manages with a spacing 140 times larger.

</details>

**Exercise 3.** A flow solver returns a drag coefficient of about $1$ (suitably scaled) with noise of $10^{-6}$ from incomplete convergence. Its derivative with respect to a design parameter is computed with a central difference, and the third derivative is about $1$. Which step is best, and how accurate is the result?

<details>
<summary>Answer</summary>

The error is about $E = h^2/6 + 10^{-6}/h$. Setting its derivative $h/3 - 10^{-6}/h^2$ to zero gives $`h = (3\times10^{-6})^{1/3} = 0.0144`$. Then $E = 3.5\times10^{-5} + 6.9\times10^{-5} = 1.0\times10^{-4}$. A step of $10^{-5}$, which might seem careful, would give an error of $0.1$.

</details>

**Exercise 4.** Apply the three-point formula for unequal spacing to $\phi = x^3$ at $x = 0$ with $h_- = 1$ and $h_+ = 2$. Compare the error with the leading term given in the text.

<details>
<summary>Answer</summary>

The values are $\phi_{i-1} = -1$, $\phi_i = 0$ and $\phi_{i+1} = 8$, so the formula gives $\frac{2}{3}\left(\frac{8}{2} - \frac{1}{1}\right) = 2$. The exact second derivative at $x = 0$ is zero. The predicted error is $\frac13(2 - 1)\phi''' = \frac13 \times 6 = 2$. It is exact, since all higher derivatives of $x^3$ vanish.

</details>

**Exercise 5.** The rod of this note ($L = 0.1\ \text{m}$, $\alpha = 1.2\times10^{-5}\ \text{m}^2/\text{s}$) is computed with the explicit scheme for $60\ \text{s}$. How many steps are needed with $50$ and with $100$ intervals? What is the limit on a square two-dimensional grid with $h = 2\ \text{mm}$?

<details>
<summary>Answer</summary>

With 50 intervals $h = 2$ mm and $`\Delta t \le 4\times10^{-6}/2.4\times10^{-5} = 0.167`$ s, which makes 360 steps. With 100 intervals the limit is $0.0417$ s and 1440 steps are needed, each with twice as many points.

In two dimensions the checkerboard $\phi_{i,j} = (-1)^{i+j}$ has four neighbours of the opposite sign, so $G = 1 - 8r$ and $r \le 1/4$. For $h = 2$ mm that is $\Delta t \le 0.083$ s.

</details>

## References

- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations: Steady-State and Time-Dependent Problems*, SIAM, 2007.
- J. C. Strikwerda, *Finite Difference Schemes and Partial Differential Equations*, 2nd ed., SIAM, 2004.
- K. W. Morton and D. F. Mayers, *Numerical Solution of Partial Differential Equations: An Introduction*, 2nd ed., Cambridge University Press, 2005.
- J. H. Ferziger, M. Perić and R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- C. Hirsch, *Numerical Computation of Internal and External Flows, Vol. 1: Fundamentals of Computational Fluid Dynamics*, 2nd ed., Butterworth-Heinemann, 2007.
- P. D. Lax and R. D. Richtmyer, "Survey of the stability of linear finite difference equations", *Communications on Pure and Applied Mathematics*, 9(2), 267–293, 1956.
