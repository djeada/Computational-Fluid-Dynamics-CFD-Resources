# Dealing with Nonlinearity

A boat has switched off its engine and coasts. The drag of the water grows with the square of the speed, so in suitable units the speed obeys $dV/dt = -V^2$. How fast is it a third of a time unit later, if it starts at $V = 1$? Take one implicit time step: the change of speed is the step times the drag at the *new* speed,

$$
V = 1 - \tfrac13V^2
\qquad\Longleftrightarrow
\qquad V^2 + 3V - 3 = 0
$$

The unknown appears squared. For one boat this is a school exercise, with the answer $V = \tfrac12(\sqrt{21} - 3) = 0.7913$. In a flow solver the same thing happens in every cell. The momentum carried through a cell face is velocity times velocity, and the unknowns of neighbouring cells multiply each other. A million coupled quadratic equations have no solution formula. All that can be done is to replace them by linear equations, solve those, and repeat.

There are two natural ways to do it, and they differ in character. One is slow and good-natured, the other fast and temperamental. Practical solvers borrow from both.

## Two Ways to Straighten a Square

Suppose we have a guess $V^\ast$ for the speed.

**Picard's way** is to use the guess for one of the two factors: $V^2 \approx V^\ast V$. The equation becomes linear, $V^\ast V + 3V - 3 = 0$, and gives

$$
V = \frac{3}{3 + V^\ast}
$$

**Newton's way** is to follow the tangent. Write $V = V^\ast + \delta$. Then $V^2 = V^{\ast2} + 2V^\ast\delta + \delta^2$, and only the last term is dropped, which is tiny if the guess is good. The equation becomes

$$
V = \frac{3 + V^{\ast2}}{3 + 2V^\ast}
$$

Start both from $V^\ast = 1$ and use each result as the next guess:

| Iteration | Picard | Error | Newton | Error |
| --: | --: | --: | --: | --: |
| 0 | 1 | $2.1\times10^{-1}$ | 1 | $2.1\times10^{-1}$ |
| 1 | 0.75 | $-4.1\times10^{-2}$ | 0.8 | $8.7\times10^{-3}$ |
| 2 | 0.8 | $8.7\times10^{-3}$ | 0.7913043 | $1.7\times10^{-5}$ |
| 3 | 0.7894737 | $-1.8\times10^{-3}$ | 0.7912878 | $5.9\times10^{-11}$ |
| 4 | 0.7916667 | $3.8\times10^{-4}$ |  |  |

![Newton's method as a walk along tangents, and the errors of both iterations](../../../scripts/algorithms/picard_vs_newton/scalar_linearization.png)

The speed is called $\varphi$ in the figure. On the left Newton starts farther away, at $\varphi = 3$. Each step follows the tangent down to the axis. On the right the errors behave quite differently. Picard's fall by the same factor each time, a straight line on a logarithmic axis. This is **linear convergence**. Newton's plunge: the number of correct digits doubles with each step. This is **quadratic convergence**.

Where do the rates come from? Let $V_s$ be the solution and $e$ the error of the guess. Picard's formula is a function $F(V^\ast)$, and near the solution the new error is $F'(V_s)e$, with

$$
F'(V_s) = -\frac{3}{(3 + V_s)^2} = -0.21
$$

The minus sign explains why the errors alternate. For Newton the dropped term was $\delta^2$, so the new error is proportional to $e^2$; here $e_{new} = e^2/(3 + 2V_s) = 0.22e^2$. Insert $e = 8.7\times10^{-3}$ and get $1.7\times10^{-5}$, as in the table.

## Many Equations

Collect all discrete equations as $\mathbf{R}(\boldsymbol\varphi) = \mathbf{0}$, where $R_i$ is the imbalance in cell $i$, called the **residual**.

**Picard iteration** uses the old solution in the coefficients: $`A(\boldsymbol\varphi^k)\,\boldsymbol\varphi^{k+1} = \mathbf{b}`$. For the momentum equations this means that the old velocity does the carrying and the new velocity is what gets carried. The mass flux $\dot m$ through each face is frozen, and the rest is a linear transport equation for one velocity component at a time. The matrix has a strong diagonal and is easy to solve. This is how SIMPLE and its relatives treat convection ([Pressure–Velocity Coupling](../fvm/pressure_velocity_coupling.md)).

Whether it converges depends on the matrix $G$ that takes the old error to the new one. Its eigenvalues replace the number $-0.21$. If the largest in absolute value, the **spectral radius** $\rho$, is below 1, the iteration converges, and $\rho$ is its rate.

**Newton's method** needs the derivative of every equation with respect to every unknown, the **Jacobian** $J_{ij} = \partial R_i/\partial\varphi_j$:

```math
J(\boldsymbol\varphi^k)\,\boldsymbol\delta = -\mathbf{R}(\boldsymbol\varphi^k),
\qquad \boldsymbol\varphi^{k+1} = \boldsymbol\varphi^k + \boldsymbol\delta
```

For the convective term the difference is easy to see. Picard replaces $u^2$ by $u^\ast u$, Newton by $2u^\ast u - u^{\ast2}$. In several dimensions the additional terms tie the velocity components to each other and to the pressure, so everything has to be solved at once. The matrix is larger, has no strong diagonal, and is expensive to compute and to store.

### Holding Back

Picard iteration tends to overshoot. The usual remedy is to accept only a fraction $\alpha$ of each change:

$$
\varphi^{new} = \varphi^{old} + \alpha(\varphi^\ast - \varphi^{old})
$$

This is **under-relaxation**. It replaces an eigenvalue $g$ of $G$ by $1 - \alpha + \alpha g$. An eigenvalue near $-1$, which makes the solution swing back and forth, is pulled toward the centre. An eigenvalue near $+1$ is not improved at all, so relaxation cures oscillation and not slowness.

Finite-volume codes build it into the matrix. For an equation $a_P\varphi_P = \sum a_{nb}\varphi_{nb} + b$ of a cell $P$ and its neighbours they solve

$$
\frac{a_P}{\alpha}\varphi_P = \sum a_{nb}\varphi_{nb} + b +
\frac{1 - \alpha}{\alpha}a_P\varphi_P^{old}
$$

If the iteration converges, the additional terms cancel, so $\alpha$ does not change the result. It also strengthens the diagonal, which helps the linear solver. Typical values in SIMPLE are 0.7 for momentum and 0.3 for pressure. Sources get similar care: they are written as $S_C + S_P\varphi_P$ with $S_P \le 0$, so that they too add to the diagonal (Patankar, 1980).

## A Flow with a Thin Layer

The steady Burgers equation contains the essential difficulty, a flow that carries itself:

$$
u \frac{du}{dx} = \nu \frac{d^2u}{dx^2},
\qquad u(0) = 1,
\qquad u(1) = 0
$$

With $\nu = 0.02$ the solution stays near 1 almost everywhere and drops to 0 in a layer of width about $2\nu$ at the right end. On 64 cells with central differences, start from a straight line.

![Newton iterates for the Burgers equation, and residual histories of Picard, relaxed Picard and Newton](../../../scripts/algorithms/picard_vs_newton/picard_vs_newton.png)

The left panel shows that Newton's path is not a gentle one. The first step overshoots to 2.7, and the solution is worse than the guess. After three steps the shape is right, and after seven the residual is at round-off level. The largest errors of the last four iterates are $9.6\times10^{-2}$, $4.0\times10^{-3}$, $7.5\times10^{-6}$ and $2.4\times10^{-11}$, the doubling of digits again.

Picard with $\alpha = 1$ swings without end; after 200 iterations the residual is still 0.04. The critical eigenvalues of its iteration are $-0.94 \pm 0.24i$, of size 0.97. With $\alpha = 0.7$ they become

$$
0.3 + 0.7(-0.94 \pm 0.24i) = -0.36 \pm 0.17i
$$

of size 0.40. That is the slope of the orange line, and it takes 28 iterations. More caution would not help: with $\alpha = 0.3$, the swinging is gone completely but every error is reduced by only 30% per step, and 75 iterations are needed.

## When Newton Is Given a Bad Start

Quadratic convergence is a promise about the neighbourhood of the solution. Farther away there is no promise at all. Take the same problem and start with $u = 1 - x - 2\sin\pi x$, a guess with the flow reversed in the interior.

![First steps from a poor guess, and the residual histories of four strategies](../../../scripts/algorithms/picard_vs_newton/newton_globalization.png)

The full Newton step (red) shoots to a velocity of 21 in a problem where nothing exceeds 1. The next one produces a residual of $10^{13}$ and the run is over. Three kinds of help are available.

**Shorten the step.** A **line search** halves the step until the residual decreases. Here it fails: it stops after two iterations because no step length is any good. Shortening helps if Newton points in a good direction and goes too far. Here the Jacobian is nearly singular and the direction itself is nonsense.

**Imitate time.** Add a time derivative and take implicit steps of size $\Delta\tau$:

$$
\left(\frac{1}{\Delta\tau}I + J\right)\boldsymbol\delta = -\mathbf{R}
$$

With small $\Delta\tau$ the solution moves along the path that the real flow might take from this starting state, and with infinite $\Delta\tau$ this is Newton's method. So start small and let the step grow as the residual falls, $\Delta\tau_k = \Delta\tau_0\lVert\mathbf{R}_0\rVert/\lVert\mathbf{R}_k\rVert$. This **pseudo-transient continuation** (Mulder and van Leer, 1985; Kelley and Keyes, 1998) needs 20 iterations. For 15 of them the residual hardly moves, while the layer travels into place. Then Newton takes over. When a CFD code asks for a "CFL ramp", this is what it does.

**Take a detour.** Solve an easier problem first, at a lower Reynolds number or with a first-order scheme or on a coarse mesh, and start from its solution.

Relaxed Picard also succeeds here, after 34 iterations and with the same steady slope as before. It does not care much where it starts. This is why many codes begin with Picard and switch to Newton when the residual has dropped by one or two orders of magnitude.

## Which One?

|  | Picard, relaxed | Newton |
| --- | --- | --- |
| Convergence | Linear, a constant number of iterations per digit | Quadratic near the solution |
| Bad start | Usually survives | Needs help |
| Matrix | Small systems with a strong diagonal, one variable at a time | One large coupled system |
| Programming | Uses the existing discretization | Needs all derivatives |
| Where used | SIMPLE-type solvers, first phase of a run | Coupled and compressible implicit solvers, last phase |

Two refinements make Newton affordable for large problems. Far from the solution the tangent is a crude picture of the equations, so there is no point in solving the linear system exactly. **Inexact Newton** methods stop the linear solver when its residual is a fraction $\eta$ of $\lVert\mathbf{R}\rVert$, and tighten $\eta$ along the way (Dembo, Eisenstat and Steihaug, 1982).

And the Jacobian never has to be written down. The linear solvers of the Krylov type, described in the [next note](./direct_and_iterative_solvers.md), only need its product with a vector, and a difference supplies that:

$$
J\mathbf{v} \approx
\frac{\mathbf{R}(\boldsymbol\varphi + \epsilon\mathbf{v}) - \mathbf{R}(\boldsymbol\varphi)}{\epsilon}
$$

with a small $\epsilon$. Any code that can compute residuals can use this **Jacobian-free Newton–Krylov** method (Knoll and Keyes, 2004). Its success depends on a preconditioner, and a simplified Picard matrix often serves.

**If nothing converges.** Some steady problems have no steady solution, or the flow does not settle into it. Behind a bluff body the steady equations may have a solution that is unstable, and the iteration then wanders around in the way the real wake does. No relaxation factor will help. [Iterative Convergence](./iterative_convergence.md) describes how to recognize this case.

## Related Scripts

- [Picard Iteration and Newton's Method for Steady Burgers](../../../scripts/algorithms/picard_vs_newton/): solves the discretized steady viscous Burgers equation, a 1D model of the convective nonlinearity in the Navier–Stokes equations, with Picard iteration and Newton's method and compares their convergence.
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [Iterative Linear Solvers on the Poisson Equation](../../../scripts/algorithms/iterative_linear_solvers/): solves the 2D Poisson equation on an $N \times N$ grid with Jacobi, Gauss–Seidel, SOR with the optimal relaxation factor, conjugate gradients and a geometric multigrid V-cycle, and compares how many iterations each needs as the grid is refined.

## Exercises

**Exercise 1.** A second boat starts at $V = 1$ too, but the time step is 1 instead of $1/3$, so $V^2 + V - 1 = 0$. Do four Picard and two Newton iterations from $V^\ast = 1$. What is Picard's rate now?

<details>
<summary>Answer</summary>

The solution is $\tfrac12(\sqrt5 - 1) = 0.618034$.

Picard, $V = 1/(1 + V^\ast)$: $0.5,\ 0.6667,\ 0.6,\ 0.625$. The rate is $F' = -1/(1 + V_s)^2 = -0.382$.

Newton, $V = (1 + V^{\ast2})/(1 + 2V^\ast)$: $0.6667$, then $1.4444/2.3333 = 0.6190$.

The larger the time step, the more nonlinear the problem and the slower the iteration. Small time steps make life easy for Picard, which is one reason why unsteady codes get by with it.

</details>

**Exercise 2.** The eigenvalues of a Picard iteration all lie on the real axis between $-0.9$ and $0.5$. Which relaxation factor gives the smallest spectral radius, and how large is it?

<details>
<summary>Answer</summary>

After relaxation the ends of the interval become $1 - 1.9\alpha$ and $1 - 0.5\alpha$. The larger absolute value is smallest when $1.9\alpha - 1 = 1 - 0.5\alpha$, so $\alpha = 2/2.4 = 0.833$.

The spectral radius is then $1 - 0.417 = 0.583$ instead of $0.9$.

</details>

**Exercise 3.** Linearize the drag source $S = -\rho C\lvert u\rvert u$ in a momentum equation about $u^\ast > 0$ once in Picard's and once in Newton's way, in the form $S_C + S_Pu$. Which adds more to the diagonal?

<details>
<summary>Answer</summary>

Picard: $S_C = 0$ and $S_P = -\rho Cu^\ast$.

Newton: $u^2 \approx 2u^\ast u - u^{\ast2}$, so $S_P = -2\rho Cu^\ast$ and $S_C = +\rho Cu^{\ast2}$.

Newton's version adds twice as much to the diagonal and is the more accurate of the two. Both have $S_P < 0$ and are safe.

</details>

**Exercise 4.** Apply Newton's method to $f(V) = V^2 + 3V - 3$ with the start $V = -1.4$. What happens, and why? What happens with $V = -1.5$?

<details>
<summary>Answer</summary>

$V = (3 + 1.96)/(3 - 2.8) = 24.8$. The tangent is almost horizontal, because the parabola has its lowest point at $-1.5$, and it hits the axis far away. From $24.8$ the iteration needs seven more steps to come back to $0.7912878$, because far from the solution each step only halves the distance.

At $V = -1.5$ the derivative is zero and the step is infinite. A singular Jacobian does the same in a flow solver.

</details>

**Exercise 5.** A linear solver returns the Newton correction with a relative residual of $\eta = 0.1$ in every iteration. How does the nonlinear residual decrease near the solution? How many iterations are needed for ten orders of magnitude, and is this worse than solving exactly, if ten times more accuracy costs as much again as the first ten?

<details>
<summary>Answer</summary>

Near the solution the remaining residual is about $\eta\lVert\mathbf{R}\rVert$ plus a quadratic term. So it falls by a factor of 10 per iteration: linear convergence, 10 iterations.

Each iteration costs one unit, 10 units in total. Exact Newton might need 4 iterations from a residual of order one, with accuracies of say 1, 2, 4 and 8 digits, or 15 units. The sloppy version wins although it takes more iterations, as long as evaluating residuals and Jacobians is cheap compared with the linear solver.

</details>

## References

- Kelley, C. T., *Iterative Methods for Linear and Nonlinear Equations*, SIAM, 1995.
- Dennis, J. E., and Schnabel, R. B., *Numerical Methods for Unconstrained Optimization and Nonlinear Equations*, SIAM, 1996.
- Knoll, D. A., and Keyes, D. E., "Jacobian-free Newton–Krylov methods: a survey of approaches and applications", *Journal of Computational Physics* 193(2), 357–397, 2004.
- Dembo, R. S., Eisenstat, S. C., and Steihaug, T., "Inexact Newton methods", *SIAM Journal on Numerical Analysis* 19(2), 400–408, 1982.
- Kelley, C. T., and Keyes, D. E., "Convergence analysis of pseudo-transient continuation", *SIAM Journal on Numerical Analysis* 35(2), 508–523, 1998.
- Mulder, W. A., and van Leer, B., "Experiments with implicit upwind methods for the Euler equations", *Journal of Computational Physics* 59(2), 232–246, 1985.
- Patankar, S. V., *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
- Ferziger, J. H., Perić, M., and Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
