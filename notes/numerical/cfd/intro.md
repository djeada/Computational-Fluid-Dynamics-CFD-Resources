# Why CFD

Water runs through a square duct five millimetres wide. How fast does it move in the middle, and how much of it comes out? The equation of motion for this flow is one line long. Yet no formula in elementary functions solves it. The exact answer is an infinite series, and if somebody dents the duct there is no answer on paper at all.

Computational fluid dynamics (CFD) gives up on a formula. It asks for numbers instead: the velocity at a finite set of points, close enough to the truth to be useful. The equations then become ordinary algebra, which a computer can do for a duct, a dented duct or an aircraft. The price is that every answer is approximate, and most of the craft consists of knowing how wrong it is. This note solves the duct by hand on a tiny grid, watches the error shrink as the grid is refined, counts what refinement costs, and then sorts the methods and the errors that the other notes in this folder treat one by one.

## Why Not Solve the Equations Exactly?

A fluid of constant density $\rho$ and kinematic viscosity $\nu$ obeys two statements. No fluid is created, and each parcel accelerates according to the forces on it:

$$
\nabla\cdot\mathbf{u} = 0,
\qquad \frac{\partial\mathbf{u}}{\partial t} +
(\mathbf{u}\cdot\nabla)\mathbf{u} = -\frac{1}{\rho}\nabla p + \nu\nabla^2\mathbf{u} +
\mathbf{f}
$$

Here $\mathbf{u}$ is the velocity, $p$ the pressure and $\mathbf{f}$ a body force per unit mass such as gravity. The [Navier–Stokes note](../../fluid_mechanics/governing_equations/navier_stokes.md) derives them.

Three features defeat pencil and paper. The convective term $(\mathbf{u}\cdot\nabla)\mathbf{u}$ contains the unknown twice, so solutions cannot be added to make new ones. The pressure has no equation of its own; it takes whatever value keeps the flow free of divergence. And at high speed the solutions are turbulent, with eddies of many sizes at once. Nobody has even proved that smooth solutions in three dimensions exist for all time, which is one of the Millennium Prize problems (Fefferman, 2006).

Exact solutions are known for a few dozen simple flows: between parallel plates, in a round pipe, near an oscillating wall, at a stagnation point. They matter here as test cases, because a program that cannot reproduce them should not be trusted with anything else.

The equations also have a range of validity of their own. They treat the fluid as a continuum, which requires the mean free path $\lambda$ of the molecules to be small compared with the size $L$ of the flow. The ratio is the **Knudsen number** $Kn = \lambda/L$. Below about $10^{-3}$ the equations hold with fluid sticking to the walls. From there to about $10^{-1}$ they still work if slip at the wall is allowed. Beyond that, CFD in the usual sense is the wrong tool.

## A Duct Solved by Hand

In a long straight duct the velocity has a single component $w(x, y)$ along the axis, and it no longer changes downstream. The convective term vanishes, and what remains is a balance between the pressure gradient $G = -dp/dz$ that pushes and the friction that holds back:

$$
\mu\left(\frac{\partial^2 w}{\partial x^2} +
\frac{\partial^2 w}{\partial y^2}\right) = -G,
\qquad w = 0 \text{ on the walls}
$$

Measure lengths in units of the side $a$ and velocity in units of $Ga^2/\mu$. Every square duct then has the same equation, $\nabla^2w = -1$ on a unit square.

A computer cannot store a value at every point, so we choose a grid with spacing $h$ and keep only the values at its nodes. At a node the second derivative has to be built from neighbours. Add the Taylor series for the points on either side, and the odd terms cancel:

$$
w(x + h) + w(x - h) = 2w(x) + h^2w''(x) + \tfrac{h^4}{12}w''''(x) + \dots
$$

Solve for $w''$, do the same in $y$, and drop the $h^4$ terms. With subscripts N, S, E, W for the four neighbours of a node P, the differential equation becomes

$$
4w_P - w_N - w_S - w_E - w_W = h^2
$$

This is the central step of all CFD: a statement about derivatives has turned into a statement about numbers. In words, each node moves a little faster than the average of its neighbours.

**One unknown.** Take $h = 1/2$. The only node inside the walls is the centre, all its neighbours are zero, and $4w = 1/4$ gives $w = 0.0625$. The exact value is $0.07367$. One line of arithmetic is already within 15%.

**Nine unknowns.** Take $h = 1/4$. By symmetry there are only three different values: $c$ in the centre, $e$ at the middle of each edge of the inner block, and $q$ at its corners. The corner has two inner neighbours, both of type $e$; the edge node touches the centre and two corners.

$$
4c - 4e = h^2,
\qquad 4e - c - 2q = h^2,
\qquad 4q - 2e = h^2
$$

The last equation gives $q = (h^2 + 2e)/4$. Put it into the second to get $3e - c = \tfrac32h^2$, and the first gives $c = e + \tfrac14h^2$. The result is

$$
e = 0.875h^2 = 0.0547,
\qquad c = 1.125h^2 = 0.0703,
\qquad q = 0.6875h^2 = 0.0430
$$

The centre is now 4.6% low. For the flow rate, give each node a square of area $h^2$ and add: $(c + 4e + 4q)h^2 = 7.375/256 = 0.0288$. The exact value is $0.0351$, so this one is still 18% low. Different results of the same calculation have different errors, and the one you care about is the one to check.

**Back to units.** For water, $\mu = 10^{-3}\ \text{Pa s}$, with $a = 5\ \text{mm}$ and $G = 100\ \text{Pa/m}$, the velocity scale $Ga^2/\mu$ is $2.5\ \text{m/s}$. The exact centre velocity is $0.184\ \text{m/s}$ and the mean is $0.088\ \text{m/s}$. The Reynolds number $\rho\bar wa/\mu$ is about 440. That is well below 2000, so the laminar flow we assumed is the one that occurs.

## What Refinement Buys

![The duct solved with 9, 225 and 3969 unknowns](../../../scripts/plots/comparing_grid_convergence/duct_flow_grids.png)

The script [Grid Convergence Comparison](../../../scripts/plots/comparing_grid_convergence/) repeats the hand calculation on finer grids. In the figure each node colours the square it stands for. The nine-value solution on the left has the right general shape and nothing else. The outer band is blank because the nodes there lie on the wall, which is one reason why its flow rate is so poor. On the right the squares are too small to notice, but they are still there. A smooth picture is made by the plotting program and is no evidence of accuracy.

![Velocity profile through the centre, and the error against the grid spacing](../../../scripts/plots/comparing_grid_convergence/comparing_grid_convergence.png)

Evidence comes from the second figure. On the right, look at the slope. Each time the spacing is halved, the error falls by a factor of four. That is what the dropped terms predict: they were of order $h^4$ in an equation multiplied by $h^2$, so the error in $w$ is proportional to $h^2$. In general a method with **order of accuracy** $p$ in space and $q$ in time obeys

$$
\text{error} \approx C_1h^p + C_2\Delta t^q
$$

once the grid is fine enough. The constants depend on the flow and are unknown, but they do not change with $h$, and that is enough to estimate the error without the exact answer. On $16\times16$ intervals the flow rate is $0.034703$, on $8\times8$ it is $0.033423$. If the error drops by four, the difference between the two is three times the error that remains. The estimate of the limit is

$$
0.034703 + \frac{0.034703 - 0.033423}{3} = 0.03513
$$

which is within 0.05% of the exact $0.035144$, although neither grid came closer than 1.2%. This trick, **Richardson extrapolation**, is developed into a proper error estimate in [Verification and Validation](./verification_and_validation.md). One solution says nothing about its own accuracy. Two or three do.

Errors do not always shrink. A scheme must be **consistent**, meaning that the algebra turns back into the differential equation as $h$ and $\Delta t$ go to zero. It must also be **stable**, meaning that small errors are not amplified from step to step. For linear problems with a well-posed initial value, Lax and Richtmyer (1956) proved that a consistent scheme converges exactly when it is stable. A sound-looking formula can fail the second test and produce numbers that explode within a hundred steps, as [Numerical Stability](./numerical_stability.md) shows.

## What Refinement Costs

Halving $h$ in three dimensions gives eight times as many cells. In an unsteady calculation the time step usually has to be halved as well, because information should not cross more than about one cell per step. The work grows by at least $2^4 = 16$, and the error of a second-order method falls by 4. A run of two hours becomes a run of 32 hours. One more halving takes three weeks. Accuracy is bought at a steep price, and the first question in planning a calculation is where small cells are needed and where they are a waste.

Turbulence sharpens the question, because it brings its own smallest scale. The ratio of the largest to the smallest eddies grows as $Re^{3/4}$, where $Re$ is the Reynolds number of the large eddies. The grid of a direct numerical simulation (DNS), which resolves all of them, grows as $Re^{9/4}$ and the total work roughly as $Re^3$. The [Energy Cascade](../../fluid_mechanics/turbulence/energy_cascade.md) note derives these laws and puts a price on them. At $Re = 10^4$ about $10^9$ points are needed. Near walls it is worse: Choi and Moin (2012) estimate that the grid for a boundary layer of length $x$ grows as $Re_x^{37/14}$ for DNS, as $Re_x^{13/7}$ for large-eddy simulation that resolves the wall region, and as $Re_x$ if that region is modelled.

A car has $Re \approx 10^7$. Its smallest eddies will not be computed in any working design office for a long time to come. Engineering CFD therefore replaces some or all of the eddies by a model, and the model has an error that no grid removes. [Turbulence Modeling in CFD](./turbulence_modeling.md) deals with that compromise.

## Five Ways to Turn Equations into Algebra

The hand calculation above used **finite differences**. Other methods store something else than point values, and what they store decides what they are good at.

| Method | What is stored | How the equations enter | Strength | Limitation |
| --- | --- | --- | --- | --- |
| [Finite differences](../fdm/README.md) | Values at grid nodes | Taylor series replace derivatives | Simple, and high order is cheap | Needs a smooth, structured grid |
| [Finite volumes](../fvm/README.md) | Averages over cells | Balance of fluxes through cell faces | Conserves mass, momentum and energy on any mesh | More than second order is hard on general meshes |
| [Finite elements](../fem/README.md) | Coefficients of local polynomials | Equation multiplied by test functions and integrated | Curved geometry, sound error theory | Convection needs special stabilization |
| [Spectral and discontinuous Galerkin](../high_order/README.md) | Coefficients of high-degree polynomials | Same, with few large elements | Very accurate for smooth flow | Shocks and complex geometry are difficult |
| [Lattice Boltzmann](../lattice_boltzmann/README.md) | Particle populations on a lattice | Streaming and collision of the populations | Simple local steps, suited to graphics processors | Low Mach number, small time steps |

Most general-purpose codes, commercial and open source, use finite volumes. What leaves one cell enters its neighbour exactly, so a coarse solution can be inaccurate but it cannot lose mass. The boundaries between the methods are soft: on a uniform grid, a finite-volume scheme for the duct gives the same equations as above.

## Five Ways to Be Wrong

Suppose a calculation predicts a drag coefficient of 0.31 and the wind tunnel says 0.29. Where did the difference come from? There are five suspects, and each needs its own test.

| Error | Where it comes from | How to find it |
| --- | --- | --- |
| Model | The equations are not those of the real flow: turbulence model, laminar or incompressible assumption, simplified geometry | Compare with experiments (validation) |
| Input | Inlet conditions, fluid properties or dimensions are not known exactly | Change them within their uncertainty |
| Discretization | Cells and time steps are finite | Refine and compare |
| Iteration | The algebraic system is solved only approximately | Tighten the tolerance; see [Iterative Convergence](./iterative_convergence.md) |
| Round-off | Numbers carry about 16 digits | Usually negligible in double precision |

The order of the tests matters. The numerical errors have to be small and known before a comparison with measurements means anything, because errors have signs and can cancel. A wrong turbulence model on a coarse mesh may match the experiment better than the same model on a fine one. That is luck, and it will not survive the next design change. The note on [Verification and Validation](./verification_and_validation.md) shows such a case with numbers.

## Where CFD Earns Its Keep

Experiments remain the reference, but a calculation gives every quantity at every point, needs no model shop, and can look into places where no probe fits. Car makers compute drag and cooling flow on tens to hundreds of millions of cells. Aircraft designers compute lift, drag and surface heating. Engineers use it for wind loads on buildings, blade rows in turbines, mixing in tanks, and blood flow in arteries whose wall stress cannot be measured directly.

It serves best when the question is comparative ("which of these two mirrors causes less drag?"), when the physics is within the reach of known models, and when some experiment exists to anchor the result. It serves worst when separated turbulent flow, transition or chemistry decides the answer and nobody has a measurement.

The next note, [The Strategy of CFD](./cfd_process.md), follows one problem through the whole workflow.

## Related Scripts

- [Grid Convergence Comparison](../../../scripts/plots/comparing_grid_convergence/): solves the laminar flow through a square duct on successively finer grids and compares velocity and flow rate with the exact series solution.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Eulerian Cylinder Flow](../../../scripts/simulations/eulerian_cylinder_flow/): simulates 2D incompressible, inviscid flow past a circular cylinder on a fixed Eulerian grid and animates a dye tracer with Matplotlib.

## Exercises

**Exercise 1.** The mean free path in air at sea level is about 68 nm. Is the continuum model with fluid sticking to the wall safe for a car of length 4 m, and for a microchannel 10 µm wide?

<details>
<summary>Answer</summary>

For the car, $Kn = 6.8\times10^{-8}/4 = 1.7\times10^{-8}$, which is safe beyond doubt.

For the channel, $Kn = 6.8\times10^{-8}/10^{-5} = 6.8\times10^{-3}$. This lies between $10^{-3}$ and $10^{-1}$. The Navier–Stokes equations still apply, but the gas slips at the wall and the wall condition must say so.

</details>

**Exercise 2.** The flow rate through the duct is 1.256% too low on a grid of $16\times16$ intervals. How many intervals per side are needed for 0.1%, and by how much does the number of unknowns grow?

<details>
<summary>Answer</summary>

The error is proportional to $h^2$, so it must fall by a factor of 12.56 and $h$ by $\sqrt{12.56} = 3.54$. That gives $16\times3.54 = 56.7$, so 57 intervals.

The unknowns grow from $15^2 = 225$ to $56^2 = 3136$, a factor of 14. The script finds 0.079% on 64 intervals, in agreement with $1.256/16 = 0.079$.

</details>

**Exercise 3.** The same water duct is run at $G = 1000\ \text{Pa/m}$. What does the formula give for the Reynolds number? Would a finer grid make this answer right?

<details>
<summary>Answer</summary>

The velocity is proportional to $G$, so the mean velocity becomes $0.88\ \text{m/s}$ and $Re \approx 4400$.

At this Reynolds number the flow in a duct is normally turbulent. The equation $\nabla^2w = -1$ no longer describes it, because it assumes steady flow along the axis. This is a model error. Refinement would only approach the exact solution of the wrong equation.

</details>

**Exercise 4.** A virtual wind tunnel measures 20 m by 8 m by 6 m. How many cells of 1 cm does it hold, and how many of 2 cm? The boundary layer on the car needs cells a few hundredths of a millimetre high. What follows for the mesh?

<details>
<summary>Answer</summary>

The volume is $960\ \text{m}^3$. That is $9.6\times10^8$ cells of 1 cm or $1.2\times10^8$ cells of 2 cm.

Even a billion uniform cells are hundreds of times too coarse at the wall. The mesh has to be graded: thin, flat layers on the surface, small cells near the car and in its wake, large cells far away.

</details>

**Exercise 5.** Which of the five errors does each activity examine? (a) The mesh is halved and the drag changes by 0.4%. (b) The residual tolerance is reduced from $10^{-4}$ to $10^{-6}$. (c) The inlet speed is varied by its measurement uncertainty. (d) The drag is compared with a wind-tunnel test.

<details>
<summary>Answer</summary>

(a) Discretization. (b) Iteration. (c) Input. (d) The sum of all of them. It tests the model only if (a), (b) and (c) have shown that the other errors are small compared with the difference.

</details>

## References

- Anderson, J. D., *Computational Fluid Dynamics: The Basics with Applications*, McGraw-Hill, 1995.
- Ferziger, J. H., Perić, M., & Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- Versteeg, H. K., & Malalasekera, W., *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd ed., Pearson Education, 2007.
- Pope, S. B., *Turbulent Flows*, Cambridge University Press, 2000.
- Choi, H., & Moin, P., "Grid-point requirements for large eddy simulation: Chapman's estimates revisited," *Physics of Fluids*, 24, 011702, 2012.
- Lax, P. D., & Richtmyer, R. D., "Survey of the stability of linear finite difference equations," *Communications on Pure and Applied Mathematics*, 9(2), 267–293, 1956.
- Fefferman, C. L., "Existence and smoothness of the Navier–Stokes equation," in Carlson, J., Jaffe, A., & Wiles, A. (eds.), *The Millennium Prize Problems*, Clay Mathematics Institute and American Mathematical Society, 57–67, 2006.
- Oberkampf, W. L., & Roy, C. J., *Verification and Validation in Scientific Computing*, Cambridge University Press, 2010.
