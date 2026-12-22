# Boundary Conditions

Two engineers compute the same exhaust duct with the same mesh and the same program. One sees a quiet flow. The other sees pressure waves that bounce back and forth and never die. The only difference is a single line at the outlet: one asked the boundary to let waves out, the other asked it to hold the pressure constant.

The equations of motion are the same for every flow. What makes a flow particular is what happens at the edges of the domain. Boundary conditions therefore carry most of the information that the user supplies, and they fail in three ways. There can be too few or too many of them. They can be right in principle but crudely implemented, and spoil the accuracy of the whole field. Or they can stand where the real flow has no boundary at all, and reflect things that should have left. This note takes these in turn.

## Three Kinds of Condition

A quantity $\varphi$ at a boundary with outward normal $n$ can be tied down in three standard ways.

| Name | Condition | Example |
| --- | --- | --- |
| **Dirichlet** | $\varphi = g$ | Inlet velocity; wall temperature; fluid sticking to a wall |
| **Neumann** | $\partial\varphi/\partial n = g$ | Heat flux from a heater; insulated wall or symmetry plane, $g = 0$ |
| **Robin** | $`a\varphi + b\,\partial\varphi/\partial n = g`$ | Wall that loses heat to the surrounding air |

Different parts of a boundary may use different kinds. One combination needs care. Suppose the flux is prescribed everywhere for steady diffusion with a source, $-\nabla^2\varphi = f$. Integrate over the domain $\Omega$ and use the divergence theorem:

```math
\int_\Omega f\,dV + \oint_{\partial\Omega} g\,dA = 0
```

What is produced inside must leave through the walls. If the data violate this balance there is no steady solution at all; think of a sealed, insulated box with a heater in it. If they satisfy it there are infinitely many, because any constant can be added. The pressure in a closed cavity is in this position. Solvers fix its level at one point, and they need the mass inflow and outflow to match to the last digit.

## How Many Conditions?

The equations decide, not the user. [Governing Equations](./governing_equations.md) sorts them by the way information travels. Elliptic equations need one condition everywhere on the boundary. Parabolic ones need the same plus an initial state. For hyperbolic equations the rule is less obvious: **one condition for every wave that enters, none for a wave that leaves.**

In a compressible inviscid flow, five signals cross a boundary. Let $u_n$ be the velocity normal to it, counted positive into the domain, and $c$ the speed of sound. Entropy and the two tangential velocity components travel with the fluid at speed $u_n$. Two sound waves travel at $u_n + c$ and $u_n - c$. Count how many of the five speeds are positive:

| Boundary | $u_n - c$ | $u_n$ (three times) | $u_n + c$ | Conditions | Usual choice |
| --- | :-: | :-: | :-: | --: | --- |
| Supersonic inflow | in | in | in | 5 | Everything |
| Subsonic inflow | out | in | in | 4 | Total pressure, total temperature, flow direction |
| Subsonic outflow | out | out | in | 1 | Static pressure |
| Supersonic outflow | out | out | out | 0 | Nothing |
| Inviscid wall | out | along | in | 1 | $u_n = 0$ |

At a subsonic outlet one wave can still run upstream, and through it the outside world tells the flow what the pressure is. At a supersonic outlet no message gets in, and a prescribed pressure would be ignored by nature and mishandled by the program.

Viscous terms add conditions, because a viscous fluid cannot slip: at a solid wall all velocity components are prescribed, together with a temperature or a heat flux. In incompressible flow sound is infinitely fast and the counting changes. The usual rule is to prescribe on each part of the boundary either the velocity or the pressure, but not both.

### One Condition Too Many

What does a superfluous condition look like? A dye with concentration $\varphi = 1$ enters a channel and is carried along with $Pe = UL/\Gamma = 50$, where $\Gamma$ is the diffusivity. Nothing happens to it on the way, so $\varphi = 1$ should leave as well. Now somebody types $\varphi = 0$ at the outlet.

![Concentration along a channel with a fixed outlet value and with zero gradient, on 10 and on 100 cells](../../../scripts/algorithms/open_boundary_conditions/outflow_value_or_gradient.png)

With a zero-gradient outlet (blue) both grids return $\varphi = 1$ exactly. The fixed value (red) forces the concentration down in a layer of thickness $L/Pe = 0.02L$ at the exit. On 100 cells this layer is resolved, and the numerical solution follows the exact solution of the wrong problem. On 10 cells it is not, and central differences respond with a zigzag that reaches 2.5 in the last cell and is still visible in the middle of the channel. Whenever wiggles grow toward an outlet, look at the outlet condition first.

## Getting the Boundary into the Algebra

A Dirichlet condition is easy on a grid with nodes on the boundary: the value is known and moves to the right-hand side. A derivative takes more thought, and a small problem shows why. Solve

$$
-\varphi'' = 2,
\qquad \varphi(0) = 0,
\qquad \varphi'(1) = 0
$$

which describes a heated plate, cold on one side and insulated on the other. The exact solution is $\varphi = 2x - x^2$. Take two intervals, $h = 1/2$, with nodes at $0$, $1/2$ and $1$. The equation at the middle node is

$$
-\varphi_0 + 2\varphi_1 - \varphi_2 = 2h^2
\qquad\Longrightarrow
\qquad 2\varphi_1 - \varphi_2 = 0.5
$$

**First try: a one-sided difference.** The obvious way to say "no gradient at $x = 1$" is $(\varphi_2 - \varphi_1)/h = 0$. Then $\varphi_1 = \varphi_2 = 0.5$. The exact values are $0.75$ and $1$. The error is 50% at the wall and 33% in the middle, where a perfectly good second-order formula was used.

**Second try: a ghost node.** Imagine one more node at $x = 1.5$, outside the plate. A central difference across the boundary, $(\varphi_3 - \varphi_1)/2h = 0$, gives $\varphi_3 = \varphi_1$. The differential equation should hold at the wall too, so write it there:

$$
-\varphi_1 + 2\varphi_2 - \varphi_3 = 2h^2
\qquad\Longrightarrow
\qquad 2\varphi_2 - 2\varphi_1 = 0.5
$$

Together with the first equation this gives $\varphi_1 = 0.75$ and $\varphi_2 = 1$. Both are exact.

A Taylor series explains the difference. The one-sided formula equals $\varphi'(1) - \tfrac h2\varphi''(1) + \dots$. It really imposes a heat flux of size $h\varphi''/2$ on the insulated face, and heat that leaks there warms or cools the whole plate. The ghost node makes an error of order $h^2$.

![Boundary stencils, fin temperatures on four intervals, and error against grid spacing for four boundary treatments](../../../scripts/algorithms/ghost_cell_boundary_conditions/ghost_cell_boundary_conditions.png)

This figure repeats the comparison for a cooling fin with a given heat flux at its base and heat loss to the air at its tip. The interior scheme is second order in all cases. Look at the slopes in the error plot. A first-order boundary formula makes the entire solution first order. On four intervals the one-sided version is 18 times less accurate than the ghost node; on 512 intervals it is about 2000 times less accurate. Refining the grid widens the gap.

In diffusion-dominated and steady problems the lesson is strict: the boundary formula should be as accurate as the interior one. For advection and wave problems Gustafsson (1975) proved a milder rule. There the boundary may be one order lower without damage, because errors made at an outlet are carried away.

### Finite Volumes

In a [finite-volume method](../fvm/README.md) the boundary lies on a cell face, and a condition is a statement about the flux through that face. The nearest value is stored at the cell centre, half a cell away.

Take a wall cell 1 cm wide in a material of conductivity $k = 1\ \text{W/(m K)}$, with its centre at 60 °C. The wall loses heat to air at 20 °C with a coefficient $h_c = 100\ \text{W/(m}^2\text{K)}$. A tempting shortcut takes the wall to be as warm as the cell centre:

$$
q = h_c(T_P - T_{air}) = 100\times40 = 4000\ \text{W/m}^2
$$

But the heat first has to cross half a cell of material. That resistance is $0.005/1 = 0.005\ \text{m}^2\text{K/W}$, and the air film adds $1/h_c = 0.01$. In series,

$$
q = \frac{40}{0.010 + 0.005} = 2667\ \text{W/m}^2
$$

and the wall is at $20 + 2667/100 = 46.7$ °C. The shortcut overestimates the loss by 50%. It is harmless only if the cell Biot number $h_c\Delta x/k$ is small; here it is 1.

Many codes do this with **ghost cells**, a layer of cells outside the domain. Their values are chosen so that the ordinary formula for an interior face returns the right boundary value. With the wall midway between cell $P$ and ghost $G$:

| Wanted at the face | Ghost value |
| --- | --- |
| Value $g$ | $\varphi_G = 2g - \varphi_P$ |
| Outward gradient $g$ | $\varphi_G = \varphi_P + hg$ |
| Wall moving with velocity $\mathbf{u}_w$, no slip | $\mathbf{u}_G = 2\mathbf{u}_w - \mathbf{u}_P$ |
| Symmetry plane | Normal velocity with opposite sign, all else copied |
| Periodic boundary | Values from the opposite end |

The solver then needs no special cases at the edges. Schemes with a wide reach need several layers. The [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/) simulation uses two for all its walls, its inflow and its outflow.

## Conditions for Incompressible Flow

| Boundary | Velocity | Pressure | Turbulence and scalars |
| --- | --- | --- | --- |
| Velocity inlet | Given profile | Zero normal gradient | Given |
| Pressure outlet | Zero normal gradient | Given | Zero gradient, with values ready for backflow |
| Total-pressure inlet | Direction given, size from $p_0 = p + \tfrac12\rho\lvert\mathbf{u}\rvert^2$ | From the interior | Given |
| Wall | Velocity of the wall | Zero normal gradient | $k = 0$; temperature or heat flux |
| Symmetry plane | No normal component | Zero normal gradient | Zero gradient |
| Periodic pair | Equal | Equal, or with a fixed drop | Equal |

The zero pressure gradient at a wall is not a new physical law. The wall fixes the normal velocity, so the pressure has no velocity there to correct. [Governing Equations](./governing_equations.md) shows this for a single cell.

A given inlet profile should be a plausible one. A uniform profile in a pipe forces the flow to develop inside your domain; this takes about $`0.05\,Re`$ diameters in laminar flow, 50 diameters at $Re = 1000$. A pressure outlet belongs where the fluid leaves across the whole section. If it cuts through a vortex, fluid enters there with properties nobody has thought about, and the iteration often stalls. The [backward-facing step](../../../scripts/simulations/backward_facing_step_simple/) simulation keeps its outlet 40 step heights behind the step, more than six times the length of the recirculation zone.

At a turbulent wall the condition may be a **wall function**, a formula that supplies the wall stress when the grid does not resolve the steep layer near the wall. The choice depends on the height of the first cell and is treated in [Turbulence Modeling in CFD](./turbulence_modeling.md).

## Boundaries That Are Not There

The outlet of a wind-tunnel model or the edge of the air around an aircraft is not a physical object. The domain has to end somewhere, and whatever arrives there should leave as if the domain went on.

Sound shows how hard this is. In a duct with fluid nearly at rest, the pressure disturbance $p'$ and the velocity disturbance $u'$ form two waves that ignore each other,

$$
w^+ = p' + \rho cu' \ \text{ (moving right)},
\qquad w^- = p' - \rho cu' \ \text{ (moving left)},
\qquad p' = \tfrac12(w^+ + w^-)
$$

At the right end, $w^+$ arrives from inside and $w^-$ is what we prescribe. Suppose the outlet holds the pressure, $p' = 0$. Then $w^- = -w^+$: the outlet sends back a wave as strong as the one that came, with opposite sign. A **non-reflecting** outlet sets $w^- = 0$.

![A pressure pulse before and after it meets three kinds of outlet](../../../scripts/algorithms/open_boundary_conditions/outlet_pulse_reflection.png)

A pulse of 100 Pa runs toward the end of a duct. On the right, 2.35 ms after the start, the fixed-pressure outlet (red) has returned a pulse of $-100$ Pa, and the non-reflecting outlet (blue) has returned nothing.

Why not always use the second? Because an outlet that accepts everything holds nothing. No message about the outside pressure enters, and the mean pressure in the duct is free to drift. The compromise of Poinsot and Lele (1992) lets $w^-$ respond slowly to a deviation from the target:

$$
\frac{dw^-}{dt} = -Kp'
$$

How much does it reflect? Let the arriving wave oscillate with angular frequency $\omega$, so that $w^+ = Ae^{i\omega t}$ and $w^- = Be^{i\omega t}$. The condition becomes $i\omega B = -\tfrac K2(A + B)$, and therefore

$$
\left| \frac BA\right| = \frac{K/2}{\sqrt{\omega^2 + (K/2)^2}}
$$

![Reflected amplitude against frequency for three relaxation rates](../../../scripts/algorithms/open_boundary_conditions/relaxed_outlet_reflection.png)

Slow changes are reflected and so held in check, fast ones pass. The crossover lies at the frequency $K/4\pi$. With $K = 2000\ \text{s}^{-1}$ it is 159 Hz: the outlet reflects 99.8% of a 10 Hz oscillation but only 16% at 1 kHz. This value of $K$ gives the orange curve in the previous figure. Poinsot and Lele suggest $K = \sigma(1 - Ma^2)c/L$ with $\sigma$ about 0.25 and $L$ the length of the domain. For this duct of 1 m that is only $85\ \text{s}^{-1}$, with the crossover near 7 Hz.

The formula assumes that waves meet the boundary head on. Waves at a grazing angle and vortices are partly reflected even by a "non-reflecting" condition. For vortices in incompressible wakes the usual remedy is a **convective outlet**, $`\partial\varphi/\partial t + U_c\,\partial\varphi/\partial n = 0`$, which lets the pattern slide out at a speed $U_c$ close to the mean velocity (Orlanski, 1976). Where the noise itself is the question, a sponge layer of coarse, damped cells is added in front of the boundary.

For steady external flow the disturbance to worry about is the body's own influence. It decays slowly, so the far field is usually placed tens of body lengths away. The test is always the same: move the boundary and see whether the answer changes.

## The Start

An unsteady calculation also needs an initial state, and this has to respect the equations. A velocity field that is not free of divergence will be corrected by the first pressure solution, with a violent pressure peak. A jump between the initial field and a boundary value sends out a wave that is entirely your own making.

For a steady problem the initial state is only a first guess. It affects how long the iteration takes and whether it converges, but not the result, as long as the steady solution is unique. Free-stream values, a potential flow or the solution on a coarser mesh are common starts. Turbulence quantities must begin positive.

## Related Scripts

- [Open Boundary Conditions](../../../scripts/algorithms/open_boundary_conditions/): sends a sound pulse into fixed-pressure, relaxed and non-reflecting outlets, and shows what a prescribed value does at the outflow of an advection-diffusion problem.
- [Ghost-Cell Boundary Conditions](../../../scripts/algorithms/ghost_cell_boundary_conditions/): compares first-order and second-order ways of imposing Neumann and Robin boundary conditions in finite-difference and finite-volume discretizations of a 1D diffusion problem.
- [Method of Manufactured Solutions](../../../scripts/algorithms/method_of_manufactured_solutions/): verifies a second-order finite-difference Poisson solver with the method of manufactured solutions (MMS) and shows how the same test exposes a first-order boundary treatment.
- [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/): solves the 2D compressible Euler equations for a Mach 3 stream that meets a forward-facing step in a wind tunnel, the benchmark of Woodward and Colella (1984), and animates the shock pattern that forms.
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.

## Exercises

**Exercise 1.** An engine intake is computed with the inviscid equations in three dimensions. How many conditions are needed at the intake lip if the air enters at Mach 0.6, and how many if it enters at Mach 1.6? How many at the compressor face, where it leaves the domain at Mach 0.4?

<details>
<summary>Answer</summary>

At Mach 0.6 the speeds are $-0.4c$, $0.6c$ (three times) and $1.6c$. Four are positive, so 4 conditions.

At Mach 1.6 all are positive, so 5.

At the compressor face the flow leaves, $u_n = -0.4c$, and the speeds are $-1.4c$, $-0.4c$ (three times) and $0.6c$. One is positive: 1 condition, the static pressure. This is how the engine controls the mass flow.

</details>

**Exercise 2.** Solve the heated plate, $-\varphi'' = 2$ with $\varphi(0) = 0$ and $\varphi'(1) = 0$, with the one-sided condition on four intervals. How large is the error at $x = 1$ now, and what order does it show compared with two intervals?

<details>
<summary>Answer</summary>

With $h = 1/4$ each equation reads $-\varphi_{i-1} + 2\varphi_i - \varphi_{i+1} = 0.125$, and $\varphi_4 = \varphi_3$. The increments $d_i = \varphi_i - \varphi_{i-1}$ then satisfy $d_4 = 0$ and $d_i = d_{i+1} + 0.125$, so $d_3 = 0.125$, $d_2 = 0.25$, $d_1 = 0.375$.

$\varphi_4 = 0.75$, an error of 0.25. It was 0.5 on two intervals. Halving $h$ halves the error: first order, although every interior equation is exact for this solution.

</details>

**Exercise 3.** The pressure in a closed lid-driven cavity satisfies a Poisson equation with zero normal gradient on every wall. A program solves it with a direct method and stops with "matrix is singular". Explain, and give two remedies.

<details>
<summary>Answer</summary>

Adding a constant to the pressure changes neither the equation nor the conditions, so the solution is not unique and the matrix has no inverse.

Remedy one: replace the equation of a single cell by $p = 0$. Remedy two: use an iterative solver, which does not need the inverse, and subtract the mean pressure at the end. Both work only if the sources of all cells add up to zero, which here means that no net mass enters the cavity.

</details>

**Exercise 4.** A wall at 80 °C bounds a cell of width $h = 2\ \text{mm}$ whose centre is at 70 °C. Find the ghost-cell temperature. Show that the interior formula $k(T_G - T_P)/h$ then gives the same flux as the difference over the half cell.

<details>
<summary>Answer</summary>

$T_G = 2\times80 - 70 = 90$ °C.

The interior formula gives $`k\,(90 - 70)/0.002 = 10{,}000\,k`$. Over the half cell, $`k\,(80 - 70)/0.001 = 10{,}000\,k`$. The two views are the same equation.

</details>

**Exercise 5.** A gas turbine combustor of length $L = 0.5\ \text{m}$ with $c = 800\ \text{m/s}$ and a low Mach number is simulated with the relaxed outlet and $\sigma = 0.25$. What is $K$? What fraction of a 500 Hz sound wave is reflected? A colleague fixes the outlet pressure "to be safe". What will he find in his spectrum?

<details>
<summary>Answer</summary>

$K = 0.25\times800/0.5 = 400\ \text{s}^{-1}$, and $K/2 = 200\ \text{s}^{-1}$.

At 500 Hz, $\omega = 3142\ \text{s}^{-1}$ and the reflected fraction is $200/\sqrt{3142^2 + 200^2} = 0.064$.

The fixed pressure reflects everything. The combustor becomes an organ pipe, and the spectrum shows sharp peaks at its acoustic resonances. They depend on the position of the outlet and may have nothing to do with the real machine.

</details>

## References

- Ferziger, J. H., Perić, M., & Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- Versteeg, H. K., & Malalasekera, W., *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd ed., Pearson Education, 2007.
- Hirsch, C., *Numerical Computation of Internal and External Flows, Volume 1: Fundamentals of Computational Fluid Dynamics*, 2nd ed., Butterworth-Heinemann, 2007.
- LeVeque, R. J., *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002.
- Gustafsson, B., "The convergence rate for difference approximations to mixed initial boundary value problems," *Mathematics of Computation*, 29(130), 396–406, 1975.
- Thompson, K. W., "Time dependent boundary conditions for hyperbolic systems," *Journal of Computational Physics*, 68(1), 1–24, 1987.
- Poinsot, T. J., & Lele, S. K., "Boundary conditions for direct simulations of compressible viscous flows," *Journal of Computational Physics*, 101(1), 104–129, 1992.
- Orlanski, I., "A simple boundary condition for unbounded hyperbolic flows," *Journal of Computational Physics*, 21(3), 251–269, 1976.
