# Navier–Stokes Equations

Push a book across a table and its acceleration follows from Newton's second law. A fluid obeys the same law. The difficulty is only that a fluid has no fixed parts: every piece of it slides past its neighbours, deforms, and is pushed by all of them at once. The Navier–Stokes equations are Newton's law written for such a piece.

They say that a parcel of fluid accelerates because of three things: a difference in pressure from one side to the other, friction against neighbouring fluid that moves at a different speed, and gravity. This note builds the equations from those three forces, solves them in the few cases where that can be done with pen and paper, and uses the solutions to see what each term does.

## Acceleration of a Parcel

Let $\mathbf{v}(\mathbf{x}, t)$ be the velocity at the place $\mathbf{x}$. This describes what an observer at a fixed point sees, but Newton's law is about a particular piece of fluid, which moves. In a short time $dt$ a parcel travels $`\mathbf{v}\,dt`$, so its velocity changes for two reasons: time has passed, and it is now somewhere else. The chain rule adds the two:

$$
\frac{D\mathbf{v}}{Dt} = \frac{\partial\mathbf{v}}{\partial t} +
(\mathbf{v}\cdot\nabla)\mathbf{v}
$$

The second term is the **convective acceleration**. It exists even in a perfectly steady flow. In the nozzle of the [continuity note](./continuity.md) the water goes from $2$ to $12.5\ \text{m/s}$ within $0.14\ \text{m}$. A rough average of the acceleration is

```math
\frac{v_2^2 - v_1^2}{2\,\Delta x} = \frac{12.5^2 - 2^2}{2 \times 0.14} = 544\ \text{m/s}^2
```

about $55$ times gravity, although no reading at any fixed point ever changes. The term is also a product of the velocity with its own derivative. That makes the equations nonlinear, and nearly everything difficult about fluid motion comes from there.

## The Forces

Consider a small box of fluid with sides $dx$, $dy$, $dz$, and look at the forces in the $x$ direction.

**Pressure** pushes on the left face with $`p\,dy\,dz`$ and on the right face with $`(p + \frac{\partial p}{\partial x}dx)\,dy\,dz`$ the other way. The net force is $-\frac{\partial p}{\partial x}$ per unit volume. A uniform pressure, however high, moves nothing. Only differences count.

**Friction** acts between layers that slide over each other. The stress on a face is $`\tau = \mu\,\partial u/\partial y`$, where $\mu$ is the [viscosity](../fluid_properties/viscosity.md). The fluid above the box drags it forward with the stress at $y + dy$, the fluid below holds it back with the stress at $y$, and what is left is the difference,

$$
\frac{\partial\tau}{\partial y} = \mu \frac{\partial^2 u}{\partial y^2}
$$

per unit volume. So the friction force depends on the *second* derivative of the velocity. If the profile is a straight line, the pull from above and the drag from below cancel exactly. If it is curved, a parcel that is slower than the average of its neighbours is pulled forward, and a faster one is held back. Viscosity evens out velocity in just the way that heat conduction evens out temperature.

**Gravity** contributes $\rho\mathbf{g}$ per unit volume.

Setting mass times acceleration equal to the sum, and including friction on all faces, gives the **Navier–Stokes equations** for a fluid of constant density and viscosity:

$$
\rho\left(\frac{\partial\mathbf{v}}{\partial t} +
(\mathbf{v}\cdot\nabla)\mathbf{v}\right) = -\nabla p + \mu\nabla^2\mathbf{v} +
\rho\mathbf{g}
$$

Together with $\nabla\cdot\mathbf{v} = 0$ these are four equations for the four unknowns $u$, $v$, $w$ and $p$. Divided by $\rho$, they contain the viscosity only through $\nu = \mu/\rho$, the **kinematic viscosity**, about $10^{-6}\ \text{m}^2/\text{s}$ for water and $1.5\times10^{-5}\ \text{m}^2/\text{s}$ for air. By this measure air is fifteen times as viscous as water: its friction is weak, but it has so little mass to slow down.

### The General Stress

The argument above treated one velocity component varying in one direction. In general the friction stresses form a tensor $\boldsymbol\tau$, with one entry for each pair of face and force directions. In a **Newtonian** fluid it is proportional to the rate of deformation:

```math
\boldsymbol\tau = \mu\left[\nabla\mathbf{v} + (\nabla\mathbf{v})^T\right] +
\lambda(\nabla\cdot\mathbf{v})\,\mathbf{I},
\qquad \rho \frac{D\mathbf{v}}{Dt} = -\nabla p + \nabla\cdot\boldsymbol\tau +
\rho\mathbf{g}
```

The gradient is added to its own transpose so that rigid rotation, which deforms nothing, produces no stress. The second coefficient $\lambda$ matters only when the fluid changes volume. Stokes's assumption $\lambda = -\frac23\mu$, which makes the average normal stress equal to $-p$, is the usual choice. When the flow is incompressible the $\lambda$ term vanishes, and for constant $\mu$ the divergence of the rest is $\mu\nabla^2\mathbf{v}$, because $\nabla\cdot(\nabla\mathbf{v})^T = \nabla(\nabla\cdot\mathbf{v}) = 0$.

## Exact Solutions

The nonlinear term defeats most attempts at an exact solution. It drops out when the fluid moves along straight parallel lines, since each parcel then keeps its velocity as it travels. What remains is linear and can be solved.

### Flow Between Plates

A lower plate at $y = 0$ is at rest, an upper one at $y = h$ slides with speed $U$, and there may also be a pressure gradient $dp/dx = -G$, with $G > 0$ pushing in the direction of the motion. The flow is steady, $v = 0$, and $u$ depends on $y$ only. The $x$ equation becomes a balance of pressure and friction:

$$
0 = G + \mu \frac{d^2u}{dy^2}
$$

Integrating twice gives $u = -\frac{G}{2\mu}y^2 + C_1 y + C_2$. The fluid sticks to both plates: $u(0) = 0$ gives $C_2 = 0$, and $u(h) = U$ fixes $C_1$. The result is

```math
\frac{u}{U} = \frac{y}{h} + P\, \frac{y}{h}\left(1 - \frac{y}{h}\right),
\qquad P = \frac{Gh^2}{2\mu U}
```

![Velocity profiles between plates for four pressure gradients](../../../scripts/algorithms/exact_navier_stokes_solutions/exact_couette_poiseuille.png)

The straight blue line is **Couette flow**, driven by the wall alone. The other curves add a parabola. Look at the bottom of the figure, where the slope of a curve is proportional to the friction on the fixed wall. At $P = -1$ the opposing pressure has just brought that slope to zero, and beyond it fluid near the wall runs backward. This is the simplest example of the reversal that causes separation in a [boundary layer](../viscous_flow/boundary_layers.md). The oil film in a [journal bearing](../../applied_mechanics/mechanical_systems/bearings.md) is made of exactly these profiles.

If neither plate moves, only the parabola is left, with $u_{max} = Gh^2/(8\mu)$ in the middle and a mean of $\frac23 u_{max}$.

### Flow in a Pipe

In a round pipe of radius $R$ the same balance reads $0 = G + \frac{\mu}{r}\frac{d}{dr}\left(r\frac{du}{dr}\right)$. Integrate once: $r\frac{du}{dr} = -\frac{G}{2\mu}r^2 + C$, and $C = 0$, or the friction on the axis would be infinite. Integrate again and require $u(R) = 0$:

```math
u(r) = \frac{G}{4\mu}\left(R^2 - r^2\right),
\qquad Q = \int_0^R u\,2\pi r\, dr = \frac{\pi R^4 G}{8\mu}
```

This is **Hagen–Poiseuille flow**. The flow rate goes with the fourth power of the radius: a pipe narrowed by $`10\%`$ carries $`34\%`$ less at the same pressure. The [pipe note](../internal_flow/pipes.md) takes it from here.

**Example.** Water with $\mu = 1.0\times10^{-3}\ \text{Pa s}$ flows through a tube of radius $1\ \text{mm}$ and length $1\ \text{m}$ under a pressure difference of $100\ \text{Pa}$, the weight of a one-centimetre column of water. Then

$$
u_{max} = \frac{100 \times 10^{-6}}{4 \times 10^{-3}} = 0.025\ \text{m/s},
\qquad
Q = \frac{\pi \times 10^{-12} \times 100}{8 \times 10^{-3}} = 3.93\times10^{-8}\ \text{m}^3/ \text{s}
$$

or $2.4\ \text{mL}$ per minute. The mean speed is half the maximum, $12.5\ \text{mm/s}$, and the Reynolds number is $998 \times 0.0125 \times 0.002/10^{-3} = 25$, far below the value near $2300$ at which pipe flow can become turbulent. The laminar solution is consistent with itself.

### A Wall Set in Motion

Fluid at rest fills the space above a flat wall. At $t = 0$ the wall starts to slide with speed $U$. How far up is the motion felt? This is **Stokes's first problem**. With $u(y, t)$ and no pressure gradient, only two terms are left:

$$
\frac{\partial u}{\partial t} = \nu \frac{\partial^2 u}{\partial y^2}
$$

It is the heat equation, with velocity in place of temperature. Nothing in the problem provides a length except $\sqrt{\nu t}$, so $u/U$ can depend only on $\eta = y/\sqrt{\nu t}$. Substituting $u = U f(\eta)$ gives $f'' + \frac12\eta f' = 0$, hence $f' \propto e^{-\eta^2/4}$, and with $f(0) = 1$ and $f(\infty) = 0$,

```math
\frac{u}{U} = 1 - \frac{1}{\sqrt\pi}\int_0^{\eta} e^{-s^2/4}\,
ds = \mathrm{erfc}\left(\frac{y}{2\sqrt{\nu t}}\right)
```

![Velocity above a wall set in motion at three times, and the same data collapsed onto one curve](../../../scripts/algorithms/exact_navier_stokes_solutions/exact_stokes_first_problem.png)

On the left, the motion creeps upward, more and more slowly. On the right, the height is measured in units of $\sqrt{\nu t}$ and the three curves become one. The speed falls to $`1\%`$ of $U$ at $y = 3.64\sqrt{\nu t}$, which after one minute is $28\ \text{mm}$ in water and $109\ \text{mm}$ in air. Ten times the distance takes a hundred times as long.

The formula $\sqrt{\nu t}$ is the most useful thing in this note. Wherever viscosity spreads momentum for a time $t$, that is how far it gets. For flow along a plate, $t = x/U_\infty$ turns it directly into the thickness of the boundary layer.

### Starting a Channel Flow

Switch on a pressure gradient in a channel of width $h$ at rest. At first there is no velocity difference and hence no friction, so all the fluid accelerates together at the rate $G/\rho$. Friction then spreads from the walls and catches up. The solution is the final parabola minus a sum of decaying sine waves; with $\eta = y/h$,

```math
\frac{u}{u_{max}} = 4\eta(1 - \eta) - \sum_{n=1,3,5,\dots}
\frac{32}{n^3\pi^3}\sin(n\pi\eta)\, e^{-n^2\pi^2\nu t/h^2}
```

![Velocity profiles in a channel after the pressure is switched on, and the centreline speed against time](../../../scripts/algorithms/exact_navier_stokes_solutions/exact_channel_startup.png)

At $0.1\ \text{s}$ the profile is flat in the middle, where the walls have not been noticed yet, and steep at the edges. At $1\ \text{s}$ it is nearly the parabola. On the right, the centreline speed first follows the frictionless line and then bends away. It reaches $`95\%`$ of its final value at $`t = 0.307\,h^2/\nu`$, which is $1.2\ \text{s}$ for water in this $2\ \text{mm}$ gap. In a $20\ \text{mm}$ gap it would be a hundred times longer, two minutes, and by then the flow would probably have become turbulent.

## Which Terms Matter

Measure lengths in units of the body size $L$, velocities in units of the stream speed $U$, time in $L/U$ and pressure in $\rho U^2$. With stars for the dimensionless quantities the equations become

```math
\frac{\partial\mathbf{v}^*}{\partial t^*} +
(\mathbf{v}^*\cdot\nabla^*)\mathbf{v}^* = -\nabla^* p^* +
\frac{1}{Re}\nabla^{*2}\mathbf{v}^* + \frac{1}{Fr^2}\hat{\mathbf{g}}
```

where $\hat{\mathbf{g}}$ is a unit vector pointing down. Four parameters have been reduced to two:

$$
Re = \frac{UL}{\nu},
\qquad Fr = \frac{U}{\sqrt{gL}}
$$

The **Reynolds number** compares inertia, of size $U^2/L$, with friction, of size $\nu U/L^2$. The **Froude number** matters when there is a free surface; without one, gravity only adds the hydrostatic pressure. Two flows with the same geometry, $Re$ and $Fr$ are copies of each other at different scales, which is why models in wind tunnels work.

| Flow | $U$ | $L$ | $Re$ | what is left |
| --- | --: | --: | --: | --- |
| bacterium in water | $30\ \mu\text{m/s}$ | $1\ \mu\text{m}$ | $3\times10^{-5}$ | pressure and friction |
| the tube above | $12.5\ \text{mm/s}$ | $2\ \text{mm}$ | $25$ | everything, in balance |
| car in air | $30\ \text{m/s}$ | $4\ \text{m}$ | $8\times10^6$ | inertia and pressure, friction near walls |
| ship in water | $10\ \text{m/s}$ | $100\ \text{m}$ | $10^9$ | the same, in still thinner layers |

When $Re \ll 1$ the left side can be dropped. The **Stokes equations** $\nabla p = \mu\nabla^2\mathbf{v}$ are linear, and they contain no time, so a swimmer who moves its fins to and fro in the same way gets nowhere.

When $Re \gg 1$ it is tempting to drop friction, which leaves the **Euler equations**. They describe the flow well away from walls, and lead to [Bernoulli's equation](../inviscid_flow/bernoulli.md). At a wall they fail, however large $Re$ is. Without the second derivative the equations cannot satisfy the condition that the fluid sticks, so a thin layer always remains in which friction matters.

High $Re$ also makes the smooth solution unstable. Every solution above still satisfies the equations at $Re = 10^6$, but small disturbances grow, and the flow one observes is [turbulent](../turbulence/README.md).

## Boundary Conditions

At a solid wall the fluid neither passes through nor slides: $\mathbf{v} = \mathbf{v}_{wall}$. At a symmetry plane there is no normal velocity and no shear. At an inlet one gives the velocity, at an outlet usually the pressure. These last two are places where the computational domain was cut, not places in nature, so they should lie where the flow is simple.

The no-slip condition is an experimental fact. It fails when the molecules' mean free path, $68\ \text{nm}$ in air at sea level, is no longer small compared with the flow, by about one percent of it or more. That happens in gaps of a few micrometres, or at very high altitude. Other assumptions fail elsewhere: polymer melts and blood in small vessels are not Newtonian, and a [compressible flow](../compressible_flow/README.md) needs the general stress together with an [energy equation](./energy.md) and an [equation of state](./equation_of_state.md).

Whether smooth three-dimensional solutions always exist is not known. It is one of the Clay Institute's Millennium Prize problems. In practice the equations are solved numerically, and all the exact solutions here are standard tests: a code that cannot reproduce the parabola is wrong.

## In Cylindrical Coordinates

For reference, with $\nabla^2 = \frac{1}{r}\frac{\partial}{\partial r}\left(r\frac{\partial}{\partial r}\right) + \frac{1}{r^2}\frac{\partial^2}{\partial\theta^2} + \frac{\partial^2}{\partial z^2}$, $\frac{D}{Dt} = \frac{\partial}{\partial t} + v_r\frac{\partial}{\partial r} + \frac{v_\theta}{r}\frac{\partial}{\partial\theta} + v_z\frac{\partial}{\partial z}$ and body force $\mathbf{f}$ per unit mass:

$$
\begin{aligned}
  \frac{Dv_r}{Dt} - \frac{v_\theta^2}{r} &= -\frac{1}{\rho} \frac{\partial p}{\partial r} + \nu\left(\nabla^2 v_r - \frac{v_r}{r^2} - \frac{2}{r^2} \frac{\partial v_\theta}{\partial\theta}\right) + f_r \\
  \frac{Dv_\theta}{Dt} + \frac{v_r v_\theta}{r} &= -\frac{1}{\rho r} \frac{\partial p}{\partial\theta} + \nu\left(\nabla^2 v_\theta - \frac{v_\theta}{r^2} + \frac{2}{r^2} \frac{\partial v_r}{\partial\theta}\right) + f_\theta \\
  \frac{Dv_z}{Dt} &= -\frac{1}{\rho} \frac{\partial p}{\partial z} + \nu\nabla^2 v_z + f_z
\end{aligned}
$$

The extra terms arise because the directions of $r$ and $\theta$ change from place to place. The term $v_\theta^2/r$ is the centripetal acceleration: a fluid that turns in circles needs a pressure that rises outward.

## Related Scripts

- [Exact Solutions of the Navier–Stokes Equations](../../../scripts/algorithms/exact_navier_stokes_solutions/): Evaluates four exact solutions of the incompressible Navier–Stokes equations: Couette and Poiseuille flow between plates, the wall set suddenly in motion, and the start-up of channel flow.
- [Journal Bearing Reynolds Equation](../../../scripts/algorithms/bearings_journal_reynolds/): solves the Reynolds equation of a hydrodynamic journal bearing by finite differences and reproduces the classical load-capacity results: the closed-form full-Sommerfeld solution of the long bearing, the effect of film rupture under the Reynolds cavitation condition, and the Raimondi–Boyd design table for a bearing with $L/D = 1$.
- [Froude Number and Dynamic Similarity](../../../scripts/plots/froude_number/): plots the length-based Froude number of ships against speed, the collapse of the drag of four spheres onto one curve, and the size at which each force begins to matter.
- [Velocity Layers and Viscosity](../../../scripts/plots/velocity_layers_viscosity/): illustrates Newton's law of viscosity with sliding layers, the start-up of flow between two plates, the flow curves of non-Newtonian fluids, and the effect of temperature.
- [Wall Shear in Pipe Cross-Section](../../../scripts/plots/wall_shear_pipe_cross_section/): plots fully developed laminar (Hagen-Poiseuille) flow in a circular pipe, with velocity arrows that follow the parabolic profile $u(r) = u_{max}(1 - (r/R)^2)$ next to the shear stress, which grows linearly from the axis to the wall.
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Eulerian Cylinder Flow](../../../scripts/simulations/eulerian_cylinder_flow/): simulates 2D incompressible, inviscid flow past a circular cylinder on a fixed Eulerian grid and animates a dye tracer with Matplotlib.
- [Kelvin-Helmholtz Instability Simulation](../../../scripts/simulations/kelvin_helmholtz_instability/): simulates the Kelvin-Helmholtz instability, the rolling-up of a shear layer between fluid streams moving in opposite directions, in a periodic 2D incompressible flow animated with Matplotlib.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [Rayleigh-Bénard Convection Simulation](../../../scripts/simulations/rayleigh_benard_convection/): simulates Rayleigh-Bénard convection, the buoyancy-driven flow in a fluid layer heated from below and cooled from above, and animates the temperature field with Matplotlib.
- [Rayleigh-Taylor Instability](../../../scripts/simulations/rayleigh_taylor_instability/): simulates the Rayleigh-Taylor instability of heavy fluid resting on light fluid in a tall 2D box and animates how a rippled interface grows into rising bubbles and falling mushroom-shaped spikes.
- [Simplified Real-Time Fluid Dynamics Simulator](../../../scripts/simulations/simplified_real_time_fluid_dynamics_simulator/): is an interactive 2D smoke simulation that uses Jos Stam's Stable Fluids algorithm (1999) to approximate the incompressible Navier-Stokes equations fast enough to run in real time in a Matplotlib window.
- [SPH Dam Break](../../../scripts/simulations/sph_dam_break/): simulates the collapse of a water column in a closed tank, the classic dam-break problem, with weakly compressible smoothed particle hydrodynamics (SPH), and animates the water particles coloured by their speed.

## Exercises

**Exercise 1.** Water moves through a gap of 1 mm between a fixed plate and one sliding at 0.1 m/s ($\mu = 10^{-3}$ Pa s). What pressure gradient makes the net flow rate zero? What does the velocity profile look like?

<details>
<summary>Answer</summary>

Integrating the profile, $q = Uh\left(\frac12 + \frac{P}{6}\right)$ per unit width, which is zero for $P = -3$. Then $G = 2\mu U P/h^2 = 2 \times 10^{-3} \times 0.1 \times (-3)/10^{-6} = -600$ Pa/m: the pressure rises by 600 Pa per metre in the direction of the plate's motion. This is the red curve in the first figure, running backward over the lower two thirds of the gap. A sealed container with a moving lid has such a flow.

</details>

**Exercise 2.** How long does it take for the motion of a wall to be felt (at 1% of its speed) one metre away in air ($\nu = 1.5\times10^{-5}$ m²/s)? Why does a room nevertheless mix within seconds when a door opens?

<details>
<summary>Answer</summary>

$t = (y/3.64)^2/\nu = 0.0754/1.5\times10^{-5} = 5030$ s, about 84 minutes. Diffusion is slow over large distances. The door moves air bodily, and convection carries momentum across the room at the speed of the flow; the Reynolds number is large.

</details>

**Exercise 3.** For the stagnation-point flow $u = ax$, $v = -ay$ (steady, no body force) show that the viscous terms vanish and find the pressure. Is this an acceptable solution near a wall at $y = 0$?

<details>
<summary>Answer</summary>

Both second derivatives are zero, so $\nabla^2\mathbf{v} = 0$. The momentum equations give $a^2x = -\frac1\rho\frac{\partial p}{\partial x}$ and $a^2y = -\frac1\rho\frac{\partial p}{\partial y}$, hence $p = p_0 - \frac12\rho a^2(x^2 + y^2)$, which is Bernoulli's equation. It solves the full Navier–Stokes equations but slides along the wall with $u = ax$. A real flow adds a viscous layer (Hiemenz's solution) whose thickness is of order $\sqrt{\nu/a}$, the same everywhere along the wall.

</details>

**Exercise 4.** A film of water ($\rho = 998$ kg/m³, $\mu = 10^{-3}$ Pa s) of thickness $h = 0.2$ mm runs down a vertical window. Find the velocity profile, the surface speed and the flow rate per metre of width. The air exerts no friction on the surface.

<details>
<summary>Answer</summary>

With $y$ measured from the glass, $0 = \rho g + \mu u''$, $u(0) = 0$ and $u'(h) = 0$. So $u = \frac{\rho g}{\mu}\left(hy - \frac12y^2\right)$. At the surface $u = \rho g h^2/(2\mu) = 998 \times 9.81 \times 4\times10^{-8}/(2\times10^{-3}) = 0.196$ m/s. The flow rate is $\rho g h^3/(3\mu) = 2.61\times10^{-5}$ m²/s, or 26 mL per second per metre of window.

</details>

## References

- G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
- F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006.
- R. L. Panton, *Incompressible Flow*, 4th ed., Wiley, 2013.
- L. D. Landau, E. M. Lifshitz, *Fluid Mechanics*, 2nd ed., Pergamon Press, 1987.
