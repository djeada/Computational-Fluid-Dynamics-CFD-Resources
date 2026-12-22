# Iterative Convergence

A flow solver has been running all night. The residuals have fallen by three orders of magnitude, the curves are smooth, and the last hundred iterations changed the solution by one part in ten thousand per step. Can you stop?

The tempting answer is yes, because hardly anything is changing any more. But a solution that changes slowly is not the same as a solution that is nearly finished. A clock hand hardly seems to move either. This note shows how the quantities a solver displays are related to the quantity you want to know, the distance to the final answer, and how to tell from the shape of a curve what is going on.

![Solution profile after 10, 100 and 1000 sweeps, compared with the exact solution](../../../scripts/algorithms/residual_monitoring/residual_profiles.png)

The figure shows the danger. A temperature-like quantity in a square is computed with the Gauss–Seidel method on $31\times31$ points. After 100 sweeps (orange) the profile through the middle is smooth, symmetric and has the right shape. The next sweep changes it by less than 1%. Yet the value in the centre is 0.70, and the correct one is 1.20.

## What a Residual Is

After discretization each cell $P$ has one equation, which connects its value to those of its neighbours:

$$
a_P\varphi_P = \sum a_{nb}\varphi_{nb} + b_P
$$

Insert the current, unfinished values. The two sides do not match, and the difference

$$
r_P = b_P + \sum a_{nb}\varphi_{nb} - a_P\varphi_P
$$

is the **residual**. In a finite-volume method it has a physical meaning: it is the amount of mass, momentum or energy per second that has gone missing in this cell, or has appeared from nowhere.

What we want is something else, the **iterative error** $\mathbf{e} = \boldsymbol\varphi_h - \boldsymbol\varphi^k$, where $\boldsymbol\varphi_h$ is the exact solution of the discrete equations and $\boldsymbol\varphi^k$ what we have after $k$ iterations. For linear equations $A\boldsymbol\varphi_h = \mathbf{b}$ and $\mathbf{r} = \mathbf{b} - A\boldsymbol\varphi^k$. Subtract:

$$
A\mathbf{e} = \mathbf{r}
$$

The residual is the error seen through the matrix. And the matrix does not see everything equally well.

### Three Unknowns by Hand

Take the equations $-\varphi_{i-1} + 2\varphi_i - \varphi_{i+1} = 1$ for three points between walls with $\varphi = 0$. The solution is $(1.5,\ 2,\ 1.5)$. Gauss–Seidel from zero, always using the newest neighbours, gives

| Pass | $\varphi_1$ | $\varphi_2$ | $\varphi_3$ | Largest change | Largest error |
| --: | --: | --: | --: | --: | --: |
| 1 | 0.5 | 0.75 | 0.875 | 0.875 | 1.25 |
| 2 | 0.875 | 1.375 | 1.1875 | 0.625 | 0.625 |
| 3 | 1.1875 | 1.6875 | 1.34375 | 0.3125 | 0.3125 |

The residuals after the third pass are $1 - 2.375 + 1.6875 = 0.3125$ in the first cell, $0.15625$ in the second, and zero in the third, which has just been satisfied. That zero does not mean that $\varphi_3$ is right.

From the second pass on, everything halves with each pass. Here the change happens to equal the error. This is a coincidence of the rate one half, as the next section shows.

## How Far Is It Still?

After some time an iteration usually settles into a steady rhythm in which each step multiplies the error by the same factor $\rho$. The change made by step $k$ is the difference of two errors, $`\mathbf{e}^{k-1} - \mathbf{e}^k = (1/\rho - 1)\,\mathbf{e}^k`$. Turn this around:

$$
\text{remaining error} = \frac{\rho}{1 - \rho}\times \text{last change}
$$

For $\rho = 0.5$ the factor is 1. For $\rho = 0.99$ it is 99. If the solution changes by one part in ten thousand per iteration and each change is 99% of the previous one, there is still 1% to go. For $\rho = 0.999$ it would be 10%. This answers the question of the opening paragraph: it depends on $\rho$, and $\rho$ can be read off from the ratio of two successive changes or residuals.

The formula does more. Adding the estimated error to the current solution gives a better one at no cost. In the table above, third pass: $\varphi_1 = 1.1875 + 0.3125 = 1.5$ and $\varphi_2 = 1.6875 + 0.3125 = 2$, both exact.

![Residual, change per sweep and true error during a Gauss–Seidel solution, and the flux through a wall](../../../scripts/algorithms/residual_monitoring/residual_monitoring.png)

The script [Residual Monitoring](../../../scripts/algorithms/residual_monitoring/) can draw what no real calculation shows, the true error, because it also solves the same equations directly. Look at the left panel. The three curves are parallel, so each of them tells the *rate* correctly, $\rho = 0.9904$ per sweep. But they lie far apart. The true error is 6.5 times the relative residual and 103 times the change per sweep, and $\rho/(1 - \rho)$ is 103.

The dashed line marks the **discretization error**, the difference between $\boldsymbol\varphi_h$ and the exact solution of the differential equation, 0.076% here. The iterative error falls below it after 739 sweeps. By then the residual has dropped by four orders of magnitude. Continuing for a while is sensible, continuing to $10^{-10}$ is a waste, since the grid cannot deliver any more.

### Why the Residual Can Be So Much Smaller

Suppose the error is a long smooth hump. In each cell $\varphi_P$ is nearly the mean of its neighbours, so each equation is almost satisfied although all values are wrong together. A jagged error, in contrast, violates every equation at once. The matrix has a large factor for jagged errors and a small one for smooth ones, and the ratio of the extremes is the condition number $\kappa$. In general

```math
\frac{\lVert\mathbf{e}\rVert}{\lVert\boldsymbol\varphi_h\rVert} \le \kappa\,
\frac{\lVert\mathbf{r}\rVert}{\lVert\mathbf{b}\rVert}
```

For this grid $\kappa = 414$, and it grows like $1/h^2$. The measured factor of 6.5 is far from this worst case. Still, the trend is real: on a finer grid the same residual conceals a larger error. This is unfortunate, since the finer grid was chosen in order to have a smaller one.

## Reading the Number on the Screen

Solvers compress the residuals of all cells into one number per equation. To compare it with anything you need to know how.

First there is the **norm**. The sum of absolute values and the root mean square describe the average cell. The largest value shows the worst one. A good mean can hide a single cell at a sharp corner in which nothing converges.

Then there is the **scale**. A raw residual has units, kilograms per second for example, and changes with the mesh. Common ways to make it a pure number are

| Divided by | What the number tells | What to watch |
| --- | --- | --- |
| The first residual, or the largest of the first few | How many orders of magnitude have been gained | A good initial guess makes the same final state look worse |
| $\lVert\mathbf{b}\rVert$ | The standard for linear solvers | Changes if the boundary values change |
| The sum of $\lvert a_P\varphi_P\rvert$ | The imbalance relative to the terms of the equation | Looks good if a large constant is added to $\varphi$ |
| The same, with the mean of $\varphi$ subtracted | As before, without that weakness | Used by OpenFOAM, for example |

Codes differ, and the same flow field may be called $10^{-3}$ by one and $10^{-5}$ by another. A threshold taken from a colleague's rule of thumb is only valid for the same definition.

Finally, solvers with an inner linear solver report two residuals per iteration. The one *before* the linear solution tells how well the present fields satisfy the nonlinear equations and is the one to look at. The one after it only tells that the linear solver has done its job.

## Watch the Answer Itself

No client asks for a residual. The question is about a drag force, a pressure drop or a heat flux. So let the solver write that number at every iteration.

In the right panel of the figure above it is the flux through the bottom wall. It stays within 0.1% of its final value after 736 sweeps. When the residual has dropped by three orders of magnitude, a common criterion, the flux is still off by 0.84%. In other problems it is the other way round: the residual may hang in some irrelevant corner of the domain while the drag has long settled.

The same estimate applies to a monitored quantity. Suppose the drag coefficient at iterations 2000, 2500 and 3000 is $0.3120$, $0.3060$ and $0.3030$. Each change is half of the previous one, so the factor is 1 and the final value should be about $0.3000$. The coefficient looks settled to 1% and is wrong by 1%. This works only if the changes really shrink at a constant ratio. For a noisy curve, use averages over blocks of iterations.

A second check costs nothing: **balances**. In a steady flow the mass that enters has to leave, and the heat given off by the walls has to be found in the outflow. A discrepancy should be small compared with the *smallest* quantity of interest, not only with the throughput. Exercise 3 shows how a harmless mass error of 1% ruins a heat balance.

## When to Stop

The rule that matters is that the iterative error should be well below the discretization error, by a factor of ten at least. If you plan to estimate the discretization error from several grids, make it a hundred, because that estimate uses *differences* between solutions ([Verification and Validation](./verification_and_validation.md)). In practice:

1. The residuals have dropped by at least three to four orders of magnitude and are still going down, or have arrived at round-off.
2. The quantities of interest, corrected by $\rho/(1 - \rho)$, are within the tolerance you need. Judge the change over hundreds of iterations, not between two.
3. The balances of mass and energy close.
4. For one typical case, somebody has continued the run far beyond this point and looked at how much the answer moves.

Within one outer iteration of a segregated solver the linear systems are solved only roughly, to a tenth or a hundredth of the initial residual, since the matrix will change anyway. In implicit unsteady calculations the iterations within a time step must be converged by two to four orders. What is left over is an error that is committed in every step, always in the same direction perhaps, and accumulates.

## The Shape of the Curve

A linear iteration produces a characteristic curve. The next figure shows the change per iteration for a one-dimensional Laplace equation on 100 points.

![Change per sweep against iteration number, on a linear and on a logarithmic iteration axis](../../../scripts/plots/variation_of_residual/variation_of_residual.png)

First there is a rapid drop. The jagged part of the initial error disappears within a few sweeps. After about 2000 iterations a straight line remains, the smoothest error, with $\rho = 0.99899$. The run stops at $10^{-9}$ after 9709 iterations. The factor $\rho/(1 - \rho)$ is 992, so the error is about $10^{-6}$, and a comparison with the exact solution confirms it. The steep first part says nothing about what is to come. Whoever extrapolates from it will be off by hours.

Now to curves that do not go down.

![Residuals that stall because of round-off and because no solution exists](../../../scripts/algorithms/residual_monitoring/residual_stalls.png)

On the left the same problem is solved in single precision. At $1.4\times10^{-5}$ the residual stops, since numbers with seven digits cannot satisfy the equations any better. The solution is fine for most purposes.

The right panel looks similar, only higher up, and means something entirely different. This is a problem in which only the flux is prescribed on every wall, and the sum of the fluxes does not match the source inside. Think of a closed vessel into which more flows than flows out. There is no steady solution. The residual stops at 0.14, and meanwhile the mean value climbs by the same small amount in every sweep, forever. In a flow solver this happens to the pressure if the prescribed inflow and outflow do not balance. No solver setting will fix it.

| What you see | Probable cause | What to do |
| --- | --- | --- |
| Flat at $10^{-5}$ to $10^{-7}$ | Round-off in single precision | Usually nothing, or use double precision |
| Flat at a high level, some quantity drifts steadily | Boundary conditions that contradict each other | Check the balance of the prescribed fluxes |
| Regular waves, and the forces oscillate too | The flow is unsteady, for example vortex shedding | Run it unsteady and average |
| Small irregular noise | A flux limiter switching back and forth, or a few bad cells | Locate the cells with the largest residual, improve the mesh there |
| Falls, then rises and blows up | Relaxation factor or Courant number too large | Reduce them, or start with a first-order scheme |

Locating the worst cells is the most useful step of all, and often forgotten. Plot the residual as a field. If it is concentrated in one spot, look at the mesh there. If it is spread over the wake, look at the physics.

## Related Scripts

- [Residual Monitoring During an Iterative Solve](../../../scripts/algorithms/residual_monitoring/): follows a Gauss–Seidel solve of the 2D Poisson equation sweep by sweep and records everything a CFD user might look at to decide whether the run has converged: the residual with two normalisations, the change between iterates, the true iterative error, and an integral quantity (the flux through a wall).
- [Variation of Residual with Iteration](../../../scripts/plots/variation_of_residual/): solves the 1D Laplace equation with Gauss-Seidel iteration on a 100-point grid and plots the normalised residual against iteration number on a logarithmic scale.
- [Iterative Linear Solvers on the Poisson Equation](../../../scripts/algorithms/iterative_linear_solvers/): solves the 2D Poisson equation on an $N \times N$ grid with Jacobi, Gauss–Seidel, SOR with the optimal relaxation factor, conjugate gradients and a geometric multigrid V-cycle, and compares how many iterations each needs as the grid is refined.
- [Grid Convergence Index](../../../scripts/algorithms/grid_convergence_index/): estimates discretization error from three meshes with Richardson extrapolation and the grid convergence index (GCI), following the procedure of Celik et al. (2008).
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [SIMPLE in a 1D Converging Nozzle](../../../scripts/algorithms/simple_1d_nozzle/): solves steady, incompressible, frictionless flow through a converging nozzle with the SIMPLE and SIMPLEC pressure–velocity coupling algorithms on a staggered grid, and compares the converged mass flow and pressure with Bernoulli's equation.
- [Grid Convergence Comparison](../../../scripts/plots/comparing_grid_convergence/): solves the laminar flow through a square duct on successively finer grids and compares velocity and flow rate with the exact series solution.

## Exercises

**Exercise 1.** Continue the table of the $3\times3$ example with a fourth pass. Use the last two changes to estimate $\rho$ and the error, and compare with the true one.

<details>
<summary>Answer</summary>

$\varphi_1 = (1 + 1.6875)/2 = 1.34375$, $\varphi_2 = (1 + 1.34375 + 1.34375)/2 = 1.84375$ and $\varphi_3 = (1 + 1.84375)/2 = 1.421875$.

The largest change is $0.15625$, half of the one before, so $\rho = 0.5$ and the estimated error is $1\times0.15625$. The true error is $2 - 1.84375 = 0.15625$.

</details>

**Exercise 2.** A linear solver on the $31\times31$ grid stops at a relative residual of $10^{-6}$. What does the bound with $\kappa = 414$ guarantee? The script finds an error of $6.5\times10^{-6}$ at this point. How does the guarantee change on a grid of $127\times127$ points, where $\kappa = 6640$?

<details>
<summary>Answer</summary>

The bound gives $4.1\times10^{-4}$. That is 63 times the true error: a safe but pessimistic statement.

On the finer grid it is $6.6\times10^{-3}$, sixteen times worse for the same residual, while the discretization error is sixteen times smaller. A fixed residual tolerance that was adequate on a coarse grid may not be so on a fine one.

</details>

**Exercise 3.** Air flows through a heated duct at $1.200$ kg/s, enters at 293 K and leaves 5 K warmer. The unfinished solution lets $1.188$ kg/s leave. Compare the enthalpy ($c_p = 1005\ \text{J/(kg K)}$, measured from 0 K) carried by the missing mass with the heating power.

<details>
<summary>Answer</summary>

Heating: $1.2\times1005\times5 = 6030$ W. Missing: $0.012\times1005\times293 = 3530$ W, or 59% of it.

The mass balance is wrong by 1%, and the heat balance is worthless. Small temperature differences require a tight continuity residual.

</details>

**Exercise 4.** The equation $d\varphi/dx + \varphi^2 = 0$ with $\varphi(0) = 1$ is discretized on four points with upwind differences, $\varphi_i - \varphi_{i-1} + \varphi_i^2/3 = 0$, and each point does one Newton step per sweep, from right to left. The changes per sweep are $0.17,\ 0.099,\ 0.051,\ 5.1\times10^{-3},\ 2.6\times10^{-5},\ 4.7\times10^{-10}$. Why is it slow first and fast afterwards? The result at the last point is 0.5496, the exact value 0.5. Was it worth doing the last sweep?

<details>
<summary>Answer</summary>

In a sweep from right to left each point uses the *old* value of its left neighbour. News of the boundary value moves one point per sweep and needs three sweeps to reach the end. Only then is every point solving the right problem, and Newton's method shows its quadratic convergence. A sweep from left to right would avoid the wait.

No. The discretization error is 0.05, 10%. After the fourth sweep the iterative error was already far below it. A finer grid would have been the better use of time.

</details>

**Exercise 5.** A steady simulation of the flow past a van shows a residual that waves around $10^{-3}$ and a drag coefficient that swings between 0.33 and 0.37 with a period of 400 iterations. A colleague suggests stopping when the drag is at its mean. What do you think?

<details>
<summary>Answer</summary>

A regular swing of the forces points to a wake that wants to be unsteady. The iterates then resemble moments of a flow, but the iteration count is not a time, and neither a single iterate nor their mean solves the steady equations. Picking the moment at which the drag looks right is choosing the answer.

Run the case unsteady and average over many periods. If that is too expensive, average over whole swings and state the result as $0.35$ with an uncertainty of at least $\pm0.02$.

</details>

## References

- Ferziger, J. H., Perić, M., and Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- Versteeg, H. K., and Malalasekera, W., *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd ed., Pearson Education, 2007.
- Roache, P. J., *Verification and Validation in Computational Science and Engineering*, Hermosa Publishers, 1998.
- Oberkampf, W. L., and Roy, C. J., *Verification and Validation in Scientific Computing*, Cambridge University Press, 2010.
- ASME, *Standard for Verification and Validation in Computational Fluid Dynamics and Heat Transfer*, ASME V\&V 20-2009, American Society of Mechanical Engineers, 2009.
- Saad, Y., *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM, 2003.
- Patankar, S. V., *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
