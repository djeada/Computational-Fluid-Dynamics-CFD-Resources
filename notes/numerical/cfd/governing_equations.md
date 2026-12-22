# Governing Equations for CFD

On paper, $\partial(\tfrac12u^2)/\partial x$ and $`u\,\partial u/\partial x`$ are the same thing. In a computer they are not. Discretize one and a shock wave travels at the right speed. Discretize the other and, in the example below, it falls 0.17 m behind in less than a second, and no refinement of the grid will correct that.

The flow equations can be written in many equivalent forms, and a solver has to choose one. This note is about that choice and about two more things a numerical method must know before it starts: what the pressure does when the density is constant, and in which directions information travels. The physical derivations are elsewhere: [Continuity](../../fluid_mechanics/governing_equations/continuity.md), [Navier–Stokes](../../fluid_mechanics/governing_equations/navier_stokes.md), [Energy](../../fluid_mechanics/governing_equations/energy.md) and [Equation of State](../../fluid_mechanics/governing_equations/equation_of_state.md).

## Book-Keeping on a Box

Every law of motion that CFD solves is an account. Something is stored in a box, it enters and leaves through the sides, and it may be produced inside. For the amount $\mathbf{U}$ per unit volume, the flux $\mathbf{F}$ through the surface and the production $\mathbf{S}$ in a fixed volume $V$ with outward normal $\mathbf{n}$,

```math
\frac{d}{dt}\int_V \mathbf{U}\,dV + \oint_A \mathbf{F}\cdot\mathbf{n}\,dA =
\int_V \mathbf{S}\,dV
```

This **integral form** makes sense even if $\mathbf{U}$ jumps inside the box. If it is smooth, the divergence theorem turns the surface integral into a volume integral, and since the box was arbitrary the integrands must agree:

$$
\frac{\partial\mathbf{U}}{\partial t} + \nabla\cdot\mathbf{F} = \mathbf{S}
$$

This is the **conservation form**, also called divergence form. Its mark is that every spatial derivative stands outside, acting on a complete flux. For a compressible fluid in two dimensions the stored quantities are mass, momentum and total energy, and with $\mathbf{F}$ and $\mathbf{G}$ for the inviscid fluxes in $x$ and $y$,

```math
\mathbf{U} = \begin{bmatrix} \rho \\ \rho u \\ \rho v \\ \rho E \end{bmatrix},
\quad
\mathbf{F} = \begin{bmatrix} \rho u \\ \rho u^2 + p \\ \rho u v \\ (\rho E + p)u \end{bmatrix},
\quad
\mathbf{G} = \begin{bmatrix} \rho v \\ \rho u v \\ \rho v^2 + p \\ (\rho E + p)v \end{bmatrix},
\quad
\mathbf{F}_v = \begin{bmatrix} 0 \\ \tau_{xx} \\ \tau_{xy} \\ u\tau_{xx} + v\tau_{xy} - q_x \end{bmatrix},
\quad
\mathbf{G}_v = \begin{bmatrix} 0 \\ \tau_{xy} \\ \tau_{yy} \\ u\tau_{xy} + v\tau_{yy} - q_y \end{bmatrix}
```

The complete system is $\partial_t\mathbf{U} + \partial_x(\mathbf{F} - \mathbf{F}_v) + \partial_y(\mathbf{G} - \mathbf{G}_v) = \mathbf{S}$. Here $E = e + \tfrac12(u^2 + v^2)$ is the total energy per unit mass, and the viscous stresses and the heat flux are

$$
\boldsymbol{\tau} = \mu\left(\nabla\mathbf{u} + \nabla\mathbf{u}^T\right) -
\frac{2}{3}\mu(\nabla\cdot\mathbf{u})\mathbf{I},
\qquad \mathbf{q} = -k\nabla T
$$

There are four equations for four stored quantities. A solver updates $\mathbf{U}$ and then recovers what it needs for the fluxes: $u = \rho u/\rho$, and for a gas with constant specific heats

```math
p = (\gamma - 1)\left(\rho E - \tfrac12\rho(u^2 + v^2)\right),
\qquad T = \frac{p}{\rho R}
```

## Why the Form Matters

Take the simplest equation in which a wave steepens into a shock, the inviscid **Burgers equation**. It can be written in two ways:

$$
\frac{\partial u}{\partial t} +
\frac{\partial}{\partial x}\left(\frac{u^2}{2}\right) = 0
\qquad \text{or}
\qquad \frac{\partial u}{\partial t} + u \frac{\partial u}{\partial x} = 0
$$

Let $u = 1.2\ \text{m/s}$ on the left of a jump and $0.2\ \text{m/s}$ on the right. How fast does the jump move? Draw a box around it. In a time $dt$ the flux $u_L^2/2$ enters and $u_R^2/2$ leaves, while a length $`s\,dt`$ changes from $u_R$ to $u_L$. The account balances if

$$
s = \frac{\tfrac12u_L^2 - \tfrac12u_R^2}{u_L - u_R} = \frac{u_L + u_R}{2} = 0.7\ \text{m/s}
$$

Now let a computer do one step on cells of width $\Delta x$ with $\Delta t/\Delta x = 0.5\ \text{s/m}$, taking differences toward the left, where the flow comes from. Look at the first cell ahead of the jump. It holds 0.2 and its left neighbour holds 1.2.

- Conservative: $u^{new} = 0.2 - 0.5\left(\tfrac12\times0.2^2 - \tfrac12\times1.2^2\right) = 0.2 + 0.35 = 0.55$
- Primitive: $`u^{new} = 0.2 - 0.5\times0.2\,(0.2 - 1.2) = 0.2 + 0.10 = 0.30`$

All other cells stay as they are. The boundaries of the box have delivered $`0.5\,(0.72 - 0.02) = 0.35`$, so the first number is right and the second has lost most of the supply. If the fluid ahead were at rest, the primitive form would multiply by $u = 0$. The cell would never change, and the shock would stand still forever.

![The shock computed with both forms, and the error of its position against the number of cells](../../../scripts/plots/pde_types_and_conservation_form/conservation_form.png)

The left panel shows both results after 0.8 s. Both shocks are sharp, both solutions are free of wiggles, and nothing in the red curve warns that it is wrong. The right panel shows that refinement does not help. The primitive form converges, but to a shock that moves at 0.49 m/s instead of 0.70 m/s.

The reason is that $`u\,\partial u/\partial x`$ has no meaning at a jump, where $u$ has two values and the derivative is infinite. The scheme settles for some product of the two, and it depends on the scheme. In the conservative form, whatever leaves one cell enters the next. Add up all cells and the interior fluxes cancel in pairs, so the total can change only at the ends of the domain. Lax and Wendroff (1960) proved the consequence: if a conservative scheme converges, its limit satisfies the integral law, including the jump condition.

In smooth flow both forms converge to the same solution, and incompressible flow has no shocks. The conservation form is preferred there too, because a scheme that cannot lose mass or momentum is much easier to trust.

**A real shock.** Air at $288.15\ \text{K}$ and $101.3\ \text{kPa}$ meets a normal shock at Mach 2. The [shock relations](../../fluid_mechanics/compressible_flow/shock_waves.md) give the state behind it. Compare what jumps with what does not:

|  | Ahead | Behind |
| --- | --: | --: |
| Density $\rho$ | 1.225 kg/m³ | 3.267 kg/m³ |
| Velocity $u$ | 680.6 m/s | 255.2 m/s |
| Pressure $p$ | 101.3 kPa | 456.0 kPa |
| Mass flux $\rho u$ | 833.7 kg/(m² s) | 833.7 kg/(m² s) |
| Momentum flux $\rho u^2 + p$ | 668.8 kPa | 668.8 kPa |

The primitive variables change by factors of 2.7 to 4.5. The fluxes are continuous. A scheme that differences fluxes sees nothing dramatic in a shock at all.

## Constant Density: The Pressure as a Referee

At low Mach number the density hardly changes, and the mass equation loses its time derivative:

$$
\nabla\cdot\mathbf{u} = 0,
\qquad \frac{\partial\mathbf{u}}{\partial t} +
\nabla\cdot(\mathbf{u}\otimes\mathbf{u}) = -\frac{1}{\rho}\nabla p +
\nu\nabla^2\mathbf{u} + \mathbf{f}
$$

Now something is missing. There are momentum equations for the velocity, but no equation says how the pressure evolves. The equation of state is no help, because it would need the density changes we have just discarded. Instead the pressure has one task: at every instant it takes the values that keep the velocity free of divergence.

**One cell by hand.** A square cell of side $h = 1\ \text{cm}$ holds water. A momentum step of $\Delta t = 1\ \text{ms}$ without pressure has produced these velocities on its faces, counted positive outward: east $1.0$, west $-0.8$, north $0.1$, south $0.1\ \text{m/s}$. The sum is $0.4\ \text{m/s}$, so more water leaves than enters, which is impossible. Let the cell have pressure $p$ and its neighbours zero. The pressure difference across each face accelerates the water outward by

```math
\frac{\Delta t}{\rho h}\, p = \frac{10^{-3}}{1000\times0.01}\, p = 10^{-4}\, p
```

with $p$ in pascals and the result in metres per second. Four faces have to remove $0.4\ \text{m/s}$, so $4\times10^{-4}p = -0.4$ and $p = -1000\ \text{Pa}$. Every outward velocity drops by $0.1$: the faces now carry $0.9,\ -0.9,\ 0,\ 0$, and the cell is balanced.

In a real grid the neighbours have the same problem, so all pressures have to be found together. In the continuous equations the corresponding step is to take the divergence of the momentum equation, which leaves

```math
\nabla^2p = -\rho\,\frac{\partial u_i}{\partial x_j}\frac{\partial u_j}{\partial x_i} +
\rho\,\nabla\cdot\mathbf{f}
```

This Poisson equation has no time derivative. A change anywhere is felt everywhere at once, as if sound travelled infinitely fast. Only pressure differences appear, so if the velocity is prescribed on the whole boundary the pressure is known only up to a constant, and its level has to be fixed at one point.

The discrete equations have the block structure

```math
\begin{bmatrix} \mathbf{A} & \mathbf{G} \\ \mathbf{D} & \mathbf{0} \end{bmatrix}
\begin{bmatrix} \mathbf{u} \\ \mathbf{p} \end{bmatrix} =
\begin{bmatrix} \mathbf{b} \\ \mathbf{0} \end{bmatrix}
```

with convection and diffusion in $\mathbf{A}$, the pressure gradient in $\mathbf{G}$ and the divergence in $\mathbf{D}$. The zero block means that no equation has a diagonal entry for the pressure, so methods that solve each row for "its" unknown fail. Solvers derive an equation for the pressure first, as in the hand calculation. [Pressure–Velocity Coupling](../fvm/pressure_velocity_coupling.md) shows how SIMPLE, PISO and projection methods do it.

When may the compressible equations be dropped? The relative density change is about $Ma^2/2$, where $Ma$ is the Mach number, which is 4.5% at $Ma = 0.3$. At much lower Mach numbers the compressible equations are still correct but awkward. An explicit method must follow the sound waves. For a car at 30 m/s sound travels at 340 m/s, so the step is $(30 + 340)/30 = 12$ times shorter than the flow itself would require.

## One Equation for Everything Else

Write out the equations for a velocity component, temperature, a chemical species or the turbulent kinetic energy, and the same pattern appears each time. A quantity $\varphi$ per unit mass is stored, carried along, spread by diffusion with a coefficient $\Gamma$, and produced (Patankar, 1980):

$$
\frac{\partial(\rho\varphi)}{\partial t} +
\nabla\cdot(\rho\mathbf{u}\varphi) = \nabla\cdot(\Gamma\nabla\varphi) + S
$$

| Equation | $\varphi$ | $\Gamma$ | Source $S$ |
| --- | --- | --- | --- |
| Mass | 1 | 0 | 0 |
| $x$-momentum, constant $\mu$ and $\rho$ | $u$ | $\mu$ | $-\partial p/\partial x + \rho f_x$ |
| Energy, constant $c_p$ | $T$ | $k/c_p$ | (dissipation + heat source)$`/c_p`$ |
| Species | mass fraction $Y$ | $\rho D$ | reaction rate |
| Turbulent kinetic energy | $k$ | $\mu + \mu_t/\sigma_k$ | production $-\ \rho\varepsilon$ |

A program that handles this one equation well can handle all of them. Only the pressure needs special treatment.

How such an equation should be discretized depends on which term wins. Over a length $L$ convection is $\rho UL/\Gamma$ times as strong as diffusion. For momentum this ratio is the Reynolds number, for heat it is the **Péclet number** $`Pe = Re\,Pr`$. In a discrete equation the relevant length is the cell. If the **cell Péclet number** $\rho U\Delta x/\Gamma$ exceeds 2, central differences for the convection term can produce wiggles. Water at 1 m/s on cells of 1 mm has a cell Reynolds number of 1000. This is the normal situation, not an exception, and [Convection Schemes](../fvm/convection_schemes.md) deals with it.

## Where Does Information Come From?

Before solving an equation we have to know where its data live. Tap a stretched string and the disturbance runs away in both directions at a fixed speed. Touch a metal bar with a flame and the heat creeps along it. Raise one edge of a soap film and the whole film adjusts. These are the three types of equation in CFD.

![Reach of one disturbance under the wave equation, the diffusion equation and Laplace's equation](../../../scripts/plots/pde_types_and_conservation_form/pde_types.png)

Each panel starts from the same small bump at the bottom. The colour shows how large the disturbance is, on a logarithmic scale, and the orange line marks one hundredth of its original size.

The wave equation $\varphi_{tt} = c^2\varphi_{xx}$ is **hyperbolic**. The bump splits and follows two lines in the $x$–$`t`$ plane, the **characteristics** $x = \pm ct$. Outside them nothing has happened. A point half a metre away knows nothing for half a second, and then the full signal passes.

The diffusion equation $\varphi_t = \alpha\varphi_{xx}$ is **parabolic**. There is a direction, time, in which everything moves forward, but at any instant the whole line is affected. The front spreads as $\sqrt t$. Half a metre away the disturbance is $3\times10^{-9}$ of the original after 0.1 s and $1.3\times10^{-2}$ after 1 s.

Laplace's equation $\varphi_{xx} + \varphi_{yy} = 0$ is **elliptic**. There is no time and no forward direction. Here the bump is a value prescribed on the lower edge, and every point in the square responds to it.

For a second-order equation $a\varphi_{xx} + b\varphi_{xy} + c\varphi_{yy} + \dots = 0$ the type can be calculated. Ask along which directions $dy/dx$ information could travel; the answer is

$$
\frac{dy}{dx} = \frac{b \pm \sqrt{b^2 - 4ac}}{2a}
$$

Two real directions mean hyperbolic, one parabolic, none elliptic.

| Type | Data needed | How it is solved | In CFD |
| --- | --- | --- | --- |
| Hyperbolic | Initial values, and one condition for each characteristic that enters | March in time, with a step limited by the wave speed | Euler equations, sound, steady supersonic flow |
| Parabolic | Initial values, and a condition along each side; none at the end | March in time, often with implicit steps | Unsteady heat conduction, boundary-layer equations |
| Elliptic | One condition at every point of a closed boundary | All unknowns together, usually by iteration | Pressure in incompressible flow, steady conduction |

**A flow that changes type.** Small disturbances of a steady stream with Mach number $Ma$ obey $(1 - Ma^2)\varphi_{xx} + \varphi_{yy} = 0$. The discriminant is $-4(1 - Ma^2)$. Below the speed of sound it is negative and the equation is elliptic: the air ahead of a wing begins to move aside before the wing arrives. Above, it is positive, and disturbances stay within the Mach lines. A transonic wing has both regions in one picture, and a solver that assumes one type everywhere will fail in the other. Unsteady equations avoid the difficulty. In time they are hyperbolic at any Mach number, which is why many steady flows are computed by marching in time until nothing changes.

The full Navier–Stokes equations are a mixture. Compressible flow is hyperbolic with parabolic friction. Its characteristic speeds in one dimension are $u - c$, $u$ and $u + c$, and they determine the time step, the upwind direction in [Riemann solvers](../fvm/riemann_solvers.md) and the number of [boundary conditions](./boundary_conditions.md). Incompressible flow marches parabolically in time but has to solve an elliptic pressure equation in every step. That step takes most of the computing time in many codes, which is why [linear solvers](./direct_and_iterative_solvers.md) matter so much.

## Related Scripts

- [Equation Types and Conservation Form](../../../scripts/plots/pde_types_and_conservation_form/): compares a shock computed with the conservative and the primitive form of the Burgers equation, and shows which points a disturbance reaches in hyperbolic, parabolic and elliptic equations.
- [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/): solves the 2D compressible Euler equations for a Mach 3 stream that meets a forward-facing step in a wind tunnel, the benchmark of Woodward and Colella (1984), and animates the shock pattern that forms.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [1D Heat and Wave Equation Simulations](../../../scripts/simulations/1d_heat_and_wave_equations/): solves the 1D heat equation with the implicit Crank–Nicolson scheme and the 1D wave equation with the explicit leapfrog scheme, animating both from the same initial Gaussian pulse.
- [Rayleigh-Bénard Convection Simulation](../../../scripts/simulations/rayleigh_benard_convection/): simulates Rayleigh-Bénard convection, the buoyancy-driven flow in a fluid layer heated from below and cooled from above, and animates the temperature field with Matplotlib.

## Exercises

**Exercise 1.** Multiply the smooth Burgers equation by $2u$ to obtain $\partial_t(u^2) + \partial_x(\tfrac23u^3) = 0$, which is also in conservation form. What shock speed does it give for $u_L = 1.2$ and $u_R = 0.2$? What does this say about conservation forms?

<details>
<summary>Answer</summary>

The jump of the flux divided by the jump of the stored quantity is

```math
s = \frac{\tfrac23(1.2^3 - 0.2^3)}{1.2^2 - 0.2^2} = \frac{\tfrac23\times1.72}{1.40} = 0.819\ \text{m/s}
```

This is not 0.70. The two laws are equivalent only where $u$ is smooth. A conservation form gives the right jump only if the quantity it conserves is the one that nature conserves: mass, momentum and total energy. Entropy, for example, is not conserved through a shock.

</details>

**Exercise 2.** Classify $(1 - Ma^2)\varphi_{xx} + \varphi_{yy} = 0$ for $Ma = 0.5$ and $Ma = 2$. For $Ma = 2$, find the angle of the characteristics to the stream.

<details>
<summary>Answer</summary>

With $a = 1 - Ma^2$, $b = 0$, $c = 1$ the discriminant is $-4(1 - Ma^2)$.

At $Ma = 0.5$ it is $-3$: elliptic. Data are needed all around the domain.

At $Ma = 2$ it is $+12$: hyperbolic. Then $dy/dx = \pm\sqrt{12}/6 = \pm0.577$, an angle of $30^\circ$. This is the Mach angle $\arcsin(1/2)$. The solution can be marched downstream, and nothing is prescribed at the outflow.

</details>

**Exercise 3.** In the one-cell example, the north face is a solid wall with zero velocity, so its velocity is fixed at 0 and the pressure cannot change it. The other three tentative velocities are the same. Find the pressure and the corrected velocities.

<details>
<summary>Answer</summary>

The net outflow is $1.0 - 0.8 + 0 + 0.1 = 0.3\ \text{m/s}$, and three faces can respond: $3\times10^{-4}p = -0.3$ gives $p = -1000\ \text{Pa}$ again.

The corrected outward velocities are $0.9$, $-0.9$, $0$ and $0$. A wall contributes no term to the pressure equation. That is the discrete meaning of "zero normal pressure gradient at a wall".

</details>

**Exercise 4.** Water ($\nu = 10^{-6}\ \text{m}^2/\text{s}$, $Pr = 7$) flows at $1\ \text{m/s}$ through a pipe of 5 cm diameter. Find $Re$ and $Pe$, and the cell Péclet number for heat on cells of 1 mm. How small would the cells have to be to bring it down to 2?

<details>
<summary>Answer</summary>

$Re = 1\times0.05/10^{-6} = 5\times10^4$ and $Pe = 7\times5\times10^4 = 3.5\times10^5$.

The thermal diffusivity is $\nu/Pr = 1.43\times10^{-7}\ \text{m}^2/\text{s}$, so the cell value is $1\times10^{-3}/(1.43\times10^{-7}) = 7000$.

For a value of 2 the cells would have to be 3500 times smaller, or 0.29 µm. Nobody does this. One uses a convection scheme that stays free of wiggles on coarse cells.

</details>

**Exercise 5.** Show that for constant $\mu$ the divergence of the viscous stress is $\mu\nabla^2\mathbf{u} + \tfrac13\mu\nabla(\nabla\cdot\mathbf{u})$. When may a solver use the simple form $\mu\nabla^2\mathbf{u}$?

<details>
<summary>Answer</summary>

$\nabla\cdot(\nabla\mathbf{u}) = \nabla^2\mathbf{u}$ and $\nabla\cdot(\nabla\mathbf{u}^T) = \nabla(\nabla\cdot\mathbf{u})$. The last part of the stress contributes $-\tfrac23\mu\nabla(\nabla\cdot\mathbf{u})$, and $1 - \tfrac23 = \tfrac13$.

The simple form needs two things: $\nabla\cdot\mathbf{u} = 0$ and constant $\mu$. With a turbulence model the eddy viscosity varies in space, and the solver has to keep the full divergence of the stress even in incompressible flow.

</details>

## References

- Hirsch, C., *Numerical Computation of Internal and External Flows, Volume 1: Fundamentals of Computational Fluid Dynamics*, 2nd ed., Butterworth-Heinemann, 2007.
- Ferziger, J. H., Perić, M., & Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- Patankar, S. V., *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
- LeVeque, R. J., *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002.
- Lax, P. D., & Wendroff, B., "Systems of conservation laws," *Communications on Pure and Applied Mathematics*, 13(2), 217–237, 1960.
- Gresho, P. M., & Sani, R. L., *Incompressible Flow and the Finite Element Method*, Wiley, 1998.
- White, F. M., *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006.
- Anderson, J. D., *Computational Fluid Dynamics: The Basics with Applications*, McGraw-Hill, 1995.
