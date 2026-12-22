# The Strategy of CFD

Hot water enters a buried pipe at 60 °C. The ground around it is at 10 °C. How warm is the water when it comes out? Between this question and a trustworthy number lie five decisions: what to include in the picture, which equation describes it, where to store numbers, how to turn the equation into algebra, and how to find out whether the answer is good enough. The same five decisions are made for a car in a wind tunnel with a hundred million cells. There a mouse click hides each of them, which makes it easier to get them wrong.

This note takes the pipe through every step with numbers small enough to check by hand, and after each step says what changes when the problem is large.

## From the Pipe to an Equation

First decide what to leave out. The pipe is thin and long, so one temperature $T$ per cross-section will do. The flow is steady. Conduction along the water is small compared with the heat the water carries. What remains is a balance on a slice of length $dx$: the water loses as much heat as passes through the wall,

```math
\dot m c\, \frac{dT}{dx} = -k_w\pi D\,(T - T_g)
```

where $\dot m$ is the mass flow, $c$ the specific heat, $D$ the pipe diameter, $T_g$ the ground temperature and $k_w$ the heat transfer coefficient between water and ground. Take $\dot m = 0.05\ \text{kg/s}$, $c = 4180\ \text{J/(kg K)}$, $D = 20\ \text{mm}$ and $k_w = 200\ \text{W/(m}^2\text{K)}$. These numbers combine to a single length,

$$
L_c = \frac{\dot mc}{k_w\pi D} = \frac{209}{12.57} = 16.6\ \text{m}
$$

the distance over which the temperature excess falls by a factor $e$. Let the pipe be exactly this long. With $x$ measured in units of $L_c$ and $u = (T - T_g)/(T_{in} - T_g)$, the problem has no parameters left:

$$
\frac{du}{dx} + u = 0,
\qquad 0 < x \le 1,
\qquad u(0) = 1
$$

The exact solution is $u = e^{-x}$, so the outlet temperature is $10 + 50/e = 28.39\ °\text{C}$. We keep this in the drawer and pretend not to know it.

Two things have already been fixed for good. If conduction along the pipe or a leak mattered, no later step could notice. And the equation needs one condition, at the inlet, because the water carries information downstream and nothing travels back.

In a large calculation this stage is called **pre-processing**. It includes choosing how much of the surroundings to model. A car with a frontal area of $2.2\ \text{m}^2$ in a virtual tunnel of 8 m by 6 m blocks 4.6% of the cross-section. Continuity alone then speeds up the air beside it by 4.8% and raises the dynamic pressure by nearly 10%. If the prediction is meant for an open road, that error is built in before the first cell exists. Open boundaries therefore belong several body lengths away, farther downstream than upstream, and their distance should be tested like any other choice. Which conditions to set there is the subject of [Boundary Conditions](./boundary_conditions.md).

## From the Continuum to a Grid

A computer stores numbers, not functions. Choose $N$ equally spaced points $x_i = (i-1)\Delta x$ and keep only $u_i \approx u(x_i)$. With $N = 4$ the spacing is $\Delta x = 1/3$, or 5.5 m of pipe.

![The same field as a curve and as four numbers, and the approach to the exact solution](../../../scripts/plots/continuous_vs_discrete_domain/continuous_vs_discrete_domain.png)

The upper part of the figure shows what is given up. Between the points the discrete solution says nothing at all; the lines that a plotting program draws are its own invention.

In two and three dimensions the points become cells. A **structured** mesh numbers them $(i, j, k)$, so a cell finds its neighbours by counting. An **unstructured** mesh of tetrahedra, prisms, hexahedra or general polyhedra stores the list of neighbours and can follow any shape. Most finite-volume codes keep their unknowns at the cell centres. Codes for incompressible flow sometimes keep the velocities on the faces instead, for a reason explained in [Pressure–Velocity Coupling](../fvm/pressure_velocity_coupling.md).

Where should the cells go? Where the solution bends. A boundary layer needs cells that are thin across it and may be long along it; a wake or a shock needs small cells in the region it might occupy. Cell shape also matters. Strongly skewed cells and sudden jumps in size add errors that refinement removes only slowly. The practical rules are collected in the guides on [boundary-layer meshing](../../../practice/mesh_generation/boundary_layers.md) and [mesh quality](../../../practice/mesh_generation/mesh_quality.md).

## From Calculus to Algebra

At point $i$ the derivative is replaced by the slope of a chord. Water flows from left to right, so the chord should reach upstream:

$$
\frac{u_i - u_{i-1}}{\Delta x} + u_i = 0
\qquad\Longrightarrow
\qquad (1 + \Delta x)u_i = u_{i-1}
$$

A Taylor series shows the price. The chord differs from the tangent by $`\tfrac12\Delta x\,u''`$, so the method is first order.

Together with the inlet condition this gives four equations for four numbers:

```math
\begin{bmatrix}
1 & & & \\
-1 & 4/3 & & \\
& -1 & 4/3 & \\
& & -1 & 4/3
\end{bmatrix}
\begin{bmatrix} u_1 \\ u_2 \\ u_3 \\ u_4 \end{bmatrix} =
\begin{bmatrix} 1 \\ 0 \\ 0 \\ 0 \end{bmatrix}
```

Look at the structure, because every CFD method produces it. Each row belongs to one point. A row contains only the point and its neighbours, so nearly all entries are zero, however large the problem. The boundary condition occupies a row of its own, or modifies the row of the point next to it.

A central difference, $(u_{i+1} - u_{i-1})/2\Delta x$, would be second order. But at the outlet it asks for a point beyond the pipe, and on a longer pipe it lets a sawtooth grow that is larger than the solution. The [finite-difference note](../fdm/intro.md) shows it happening. The more accurate formula is not automatically the better method.

## From Algebra to Numbers

This matrix is solved from top to bottom:

| Point | $x$ | $u_i$ | $T$ | Heat lost since the last point |
| --: | --: | --: | --: | --: |
| 1 | 0 m | 1 | 60.00 °C |  |
| 2 | 5.54 m | 3/4 = 0.7500 | 47.50 °C | 2612.5 W |
| 3 | 11.09 m | 9/16 = 0.5625 | 38.13 °C | 1959.4 W |
| 4 | 16.63 m | 27/64 = 0.4219 | 31.09 °C | 1469.5 W |

The last column is $`k_w\pi D\Delta x\,(T_i - T_g)`$, the heat that the scheme sends through the wall. It adds up to 6041.4 W. The water, on the other hand, has cooled by 28.906 K, which at 209 W/K is also 6041.4 W. The energy balance closes to the last digit.

And yet the answer is wrong. The outlet should be at 28.39 °C, not 31.09 °C, and the true heat loss is 6606 W. A perfect balance shows that the algebra has been solved. It does not show that the algebra is close to the physics. Many solvers print a mass or energy imbalance after each run, and many a poor result has been defended with it.

Real systems are not triangular. The pressure at one point of an incompressible flow depends on all others, the equations are nonlinear, and there are millions of unknowns. The nonlinearity is treated by solving a sequence of linear problems ([Dealing with Nonlinearity](./dealing_with_nonlinearity.md)), and each linear problem is solved by repeated improvement of a guess ([Direct and Iterative Solvers](./direct_and_iterative_solvers.md)). On a parallel computer the mesh is cut into blocks, one for each processor core, and neighbouring blocks exchange the values in their outermost cells after every pass.

## Is It Good Enough?

Without the exact solution, there is only one honest way to find out: solve again with more points and see what changes.

| Points | $\Delta x$ | Outlet $T$ | Error | Observed order |
| --: | --: | --: | --: | --: |
| 4 | 1/3 | 31.09 °C | 2.70 K |  |
| 8 | 1/7 | 29.63 °C | 1.24 K | 0.92 |
| 16 | 1/15 | 28.99 °C | 0.60 K | 0.96 |
| 32 | 1/31 | 28.69 °C | 0.29 K | 0.98 |

The **observed order** is $p = \ln(e_1/e_2)/\ln(\Delta x_1/\Delta x_2)$, where $e_1$ and $e_2$ are the errors on two grids. It approaches 1, the order that the Taylor series promised, and this agreement is itself a check on the program. The lower panels of the figure above show the same thing graphically.

When successive grids agree to within the tolerance that the purpose allows, the solution is called **grid converged**. Two grids are not enough to be sure, because two coarse grids can agree by accident. A third shows whether the changes shrink at the expected rate, and then the remaining error can be estimated as described in [Verification and Validation](./verification_and_validation.md). For comfort in a house, 0.3 K is more than enough. For a heat-metering contract it might not be.

## How a Refinement Study Goes Wrong

Refinement can mislead when the algebra is not solved properly. Here is how that looks. The figure uses the square duct from [Why CFD](./intro.md). Its equations were solved by sweeping over the grid again and again (Gauss–Seidel iteration, starting from zero), and the sweeps were stopped when the largest change per sweep, relative to the largest velocity, had fallen below a tolerance.

![Error of the flow rate against the number of intervals for four stopping tolerances](../../../scripts/plots/comparing_grid_convergence/loose_tolerance.png)

The blue curve does what it should. The red curve, with a tolerance of $10^{-3}$, improves up to 16 intervals and then gets worse. On 128 intervals, the finest grid of all, the flow rate is 55% too low. Even $10^{-5}$ leaves an error of 1.4% there, seventy times the 0.02% that the grid is capable of.

The reason is that information moves by one cell per sweep. On a fine grid each sweep changes little because progress is slow, and the change per sweep says "nearly finished" when the solution has barely left its starting value. The remedy is to tighten the tolerance until the answer you want stops moving, and to do it on the finest grid. [Iterative Convergence](./iterative_convergence.md) explains how much is enough.

## The Same Steps for a Car

| Step | The pipe | A car at 120 km/h |
| --- | --- | --- |
| Question | Outlet temperature | Drag coefficient, to about 0.003 |
| Simplify | One temperature per section | No panel gaps or bolt heads; incompressible air; steady mean flow |
| Model | Newton's law of cooling | A turbulence model for all the eddies |
| Boundary data | Inlet temperature | Inlet speed and turbulence, moving ground, rotating wheels, outlet pressure |
| Grid | 4 points | $10^7$ to $10^8$ cells, layers on every surface |
| Algebra | 4 equations, solved exactly | Hundreds of millions of coupled nonlinear equations, thousands of iterations |
| Checks | Heat balance, 3 grids | Mass balance, drag history, $y^+$, 3 grids, wind tunnel |

**Post-processing** is the step in which the numbers are made to answer the question. It should start with suspicion, not with pictures. Does the mass that enters also leave? Is there flow coming in through an outlet? Does the first cell at the wall have the height that the wall treatment assumes (see [Turbulence Modeling in CFD](./turbulence_modeling.md))? Has the drag stopped changing? Is the separation line where one would expect it? Only when these are settled is it worth making a colour plot of the pressure. The purpose of the calculation decides which number has to be converged, and it is worth writing that number down before the mesh is made.

If a check fails, the loop starts again, and it usually starts at the beginning. Most disappointing results come from the first three rows of the table: a domain that was too small, a missing detail, an unsuitable model or a guessed inlet condition. Solvers get blamed for them.

## Related Scripts

- [Continuous vs Discrete Domain](../../../scripts/plots/continuous_vs_discrete_domain/): illustrates the central step of CFD, replacing a field defined at every point of a continuous domain by values stored at a finite set of grid points, and measures the error this introduces for the model problem $du/dx + u = 0$, $u(0) = 1$.
- [Grid Convergence Comparison](../../../scripts/plots/comparing_grid_convergence/): solves the laminar flow through a square duct on successively finer grids and compares velocity and flow rate with the exact series solution.
- [Numerical vs. Exact Solution Comparison](../../../scripts/plots/numerical_vs_exact_solution/): solves $du/dx + u = 0$ with $u(0) = 1$ by a first-order finite-difference scheme and compares the result with the exact solution $u(x) = e^{-x}$, plotting the pointwise error.
- [Grid Convergence Index](../../../scripts/algorithms/grid_convergence_index/): estimates discretization error from three meshes with Richardson extrapolation and the grid convergence index (GCI), following the procedure of Celik et al. (2008).
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Mean Velocity Magnitude: Experiment vs CFD Comparison](../../../scripts/plots/mean_velocity_magnitude/): plots a mock experimental profile and a mock CFD scale-resolving simulation (SRS) profile of the normalised mean velocity magnitude $|U|/U_0$ along an under-body centreline.

## Exercises

**Exercise 1.** Solve the pipe with five points. Give all temperatures and the error at the outlet.

<details>
<summary>Answer</summary>

$\Delta x = 1/4$, so each value is the previous one divided by 1.25: $u = 1,\ 0.8,\ 0.64,\ 0.512,\ 0.4096$.

The temperatures are 60, 50, 42, 35.6 and 30.48 °C. The outlet is $30.48 - 28.39 = 2.09$ K too warm.

</details>

**Exercise 2.** Use the outlet values $u = 0.4096$, $0.389744$ and $0.379085$ on grids with $\Delta x = 1/4$, $1/8$ and $1/16$ to estimate the order and the limit, without using the exact solution.

<details>
<summary>Answer</summary>

The changes are $0.019856$ and $0.010659$. Their ratio is $1.863$, and $p = \ln1.863/\ln2 = 0.90$.

```math
u_{ext} = 0.379085 - \frac{0.010659}{2^{0.90} - 1} = 0.3667
```

The exact value is $0.3679$. The extrapolated outlet temperature is 28.34 °C, wrong by 0.06 K, while the finest grid is wrong by 0.56 K.

</details>

**Exercise 3.** Someone uses the chord to the downstream point instead, $(u_{i+1} - u_i)/\Delta x + u_i = 0$. What happens on the four-point grid, and what happens if the pipe is $9L_c$ long and still has four points?

<details>
<summary>Answer</summary>

Now $u_{i+1} = (1 - \Delta x)u_i$. With $\Delta x = 1/3$ the values are $1,\ 0.667,\ 0.444,\ 0.296$. The error has the opposite sign and a similar size.

With $\Delta x = 3$ the factor is $-2$ and the values are $1, -2, 4, -8$. The water would be at $-90$ °C, then at $210$ °C. The upstream chord gives $1,\ 1/4,\ 1/16,\ 1/64$, which is inaccurate but stays between the ground and the inlet temperature.

</details>

**Exercise 4.** A two-dimensional problem has $10^6$ unknowns and five entries per row. Compare the memory for the full matrix with that for a compressed-row format with 8-byte values and 4-byte indices.

<details>
<summary>Answer</summary>

The full matrix has $10^{12}$ entries of 8 bytes, or 8 TB.

The compressed format stores $5\times10^6$ values and column indices, $5\times10^6\times12 = 60$ MB, and one pointer per row, 4 MB. That is 64 MB in total, smaller by a factor of 125,000.

</details>

**Exercise 5.** In the study with tolerance $10^{-4}$, the flow-rate errors on 16, 32 and 64 intervals are $-1.46$, $-1.18$ and $-3.45$%. An engineer who does not know the exact value sees only the changes, 0.28% and 2.27%. What should make him suspicious?

<details>
<summary>Answer</summary>

The change from 32 to 64 is eight times larger than the change from 16 to 32. For a second-order method it should be four times smaller. Changes that grow under refinement mean that something other than the grid spacing is at work, here the unfinished iteration.

</details>

## References

- Anderson, J. D., *Computational Fluid Dynamics: The Basics with Applications*, McGraw-Hill, 1995.
- Versteeg, H. K., & Malalasekera, W., *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd ed., Pearson Education, 2007.
- Ferziger, J. H., Perić, M., & Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- Patankar, S. V., *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
- Roache, P. J., *Verification and Validation in Computational Science and Engineering*, Hermosa Publishers, 1998.
- Saad, Y., *Iterative Methods for Sparse Linear Systems*, 2nd ed., SIAM, 2003.
