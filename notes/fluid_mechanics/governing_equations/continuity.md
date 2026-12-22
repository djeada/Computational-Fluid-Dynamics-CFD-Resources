# Continuity Equation

Squeeze the end of a garden hose and the water shoots out faster. Nothing pushed it harder at the end. The same amount of water has to leave every second as enters, and if the opening is smaller, the only way to manage that is to go faster.

That is the whole content of the continuity equation: fluid is neither created nor destroyed. What is in a region changes only by what crosses its boundary. This note turns the sentence into an equation, first for a pipe, then for a region of any shape, then at a single point, and shows what it says when the density is constant and when it is not.

## What Passes a Section

Fluid moves through a pipe of cross-section $A$ with mean speed $v$. In a short time $\Delta t$ everything within a distance $`v\,\Delta t`$ upstream of a section passes through it. That fluid fills a cylinder of volume $`A v\,\Delta t`$.

![A cylinder of fluid half a metre long passes a pipe section in a quarter of a second](../../../scripts/plots/flow_rate_pipe/flow_rate_pipe.png)

Divide by $\Delta t$ to get the **volume flow rate** $Q$, and multiply by the density $\rho$ to get the **mass flow rate** $\dot m$:

$$
Q = A v,
\qquad \dot m = \rho A v
$$

In steady flow no mass can pile up between two sections, so $\dot m$ is the same at both:

$$
\rho_1 A_1 v_1 = \rho_2 A_2 v_2
$$

If the density does not change either, as with water, it cancels, and $A_1 v_1 = A_2 v_2$. The speed is then set by the geometry alone.

**Example.** Water ($\rho = 998\ \text{kg/m}^3$) flows at $2\ \text{m/s}$ in a pipe of diameter $100\ \text{mm}$ that narrows to a nozzle of $40\ \text{mm}$. The areas are in the ratio $(100/40)^2 = 6.25$, so the jet leaves at $2 \times 6.25 = 12.5\ \text{m/s}$. The flow rate is

$$
Q = \frac{\pi}{4}(0.1)^2 \times 2 = 0.0157\ \text{m}^3/ \text{s},
\qquad \dot m = 998 \times 0.0157 = 15.7\ \text{kg/s}
$$

As a check at the other end, $\frac{\pi}{4}(0.04)^2 \times 12.5$ is also $0.0157\ \text{m}^3/\text{s}$. That is 15.7 litres every second, enough to fill a bathtub in about ten seconds.

![Speed in a contracting nozzle, with streamlines crowding together where the flow is fast](../../../scripts/plots/mass_conservation_examples/mass_conservation_nozzle.png)

The colours show the speed in this nozzle, taken to be uniform over each section. The white streamlines divide the flow into five equal parts, a central core and four rings around it. The outer lines lie closer together because an outer ring has a larger circumference and needs less width to have the same area. Follow the lines downstream: no fluid crosses them, so where they crowd together the flow must be faster. This is why the spacing of streamlines can be read as speed.

## Any Region, Any Flow

Now take a region $V$ of any shape, fixed in space, with surface $S$. The mass inside is $`\int_V \rho\,dV`$. Through a small patch $dS$ of the surface, with $\mathbf{n}$ the unit vector pointing outward, only the velocity component along $\mathbf{n}$ carries fluid across, so mass leaves at the rate $`\rho\,\mathbf{v}\cdot\mathbf{n}\,dS`$. The mass inside decreases at the rate at which mass leaves:

```math
\frac{d}{dt}\int_V \rho\, dV = -\int_S \rho\,\mathbf{v}\cdot\mathbf{n}\, dS
```

This is the **integral form**. It needs no smoothness at all: it holds across a shock wave, and it is the form that finite-volume codes use, with every mesh cell in the role of $V$.

To find out what it says at a point, bring both terms under one integral. The region does not move, so the time derivative can go inside, and the divergence theorem turns the surface integral into a volume integral:

$$
\int_V \left[\frac{\partial\rho}{\partial t} + \nabla\cdot(\rho\mathbf{v})\right] dV = 0
$$

This holds for *every* region, however small. If the bracket were positive somewhere, a small region around that place would give a positive integral. So the bracket must vanish everywhere:

$$
\frac{\partial\rho}{\partial t} + \nabla\cdot(\rho\mathbf{v}) = 0
$$

This is the **continuity equation**. With $\mathbf{v} = (u, v, w)$ in Cartesian coordinates it reads

$$
\frac{\partial\rho}{\partial t} + \frac{\partial(\rho u)}{\partial x} +
\frac{\partial(\rho v)}{\partial y} + \frac{\partial(\rho w)}{\partial z} = 0
$$

## Following a Parcel

The product rule splits the divergence into $`\mathbf{v}\cdot\nabla\rho + \rho\,\nabla\cdot\mathbf{v}`$. The first piece joins with $\partial\rho/\partial t$ to form the **material derivative** $D/Dt = \partial/\partial t + \mathbf{v}\cdot\nabla$, the rate of change seen by an observer who rides along with the fluid. Dividing by $\rho$ gives

$$
\frac{1}{\rho} \frac{D\rho}{Dt} = -\nabla\cdot\mathbf{v}
$$

The left side is the rate at which a parcel gets denser. A parcel's mass is fixed, so it gets denser exactly as fast as its volume shrinks. Therefore the divergence $\nabla\cdot\mathbf{v}$ is the rate at which volume grows, per unit volume. That is worth remembering, because it gives a picture to an otherwise abstract operator.

![A square carried by two flows: one stretches it at constant area, the other makes it grow](../../../scripts/plots/mass_conservation_examples/mass_conservation_parcels.png)

Both flows stretch the square along $x$ with $u = ax$ and $a = 1\ \text{s}^{-1}$. On the left it is squeezed at the same rate along $y$, so $\nabla\cdot\mathbf{v} = a - a = 0$: the shape changes, the area stays $1.00$. On the right nothing compensates, $\nabla\cdot\mathbf{v} = a$, and after one second the area has grown by the factor $e = 2.72$. A gas parcel moving like that would have lost $`63\%`$ of its density.

### When Is a Flow Incompressible?

A flow is called **incompressible** when the density of each parcel stays constant, $D\rho/Dt = 0$. Then

$$
\nabla\cdot\mathbf{v} = 0
$$

even if the flow is unsteady. Two parcels may still have different densities, as in layers of salt and fresh water; it is enough that each keeps its own.

No fluid is truly incompressible, so the useful question is how large the density changes are. In steady flow at speed $V$ they are of order $\Delta\rho/\rho \approx \frac12 M^2$, where the Mach number $M = V/c$ compares $V$ with the speed of sound $c$. At $M = 0.3$, about $100\ \text{m/s}$ in air, this is $`4.5\%`$, which is the usual limit for treating air as incompressible. Fast changes in time can violate the condition at any speed. Shut a valve abruptly and the pressure wave in the pipe, the *water hammer*, exists only because water does compress a little.

## Density That Changes: A Bicycle Pump

Gas is enclosed between a wall at $x = 0$ and a piston at $x = L(t)$ that moves in at the speed $V_p$. The piston is much slower than sound, so the pressure and the density stay uniform along the cylinder. What does the velocity look like, and how fast does the density rise?

With $\rho$ independent of $x$, continuity becomes

$$
\frac{d\rho}{dt} + \rho \frac{\partial u}{\partial x} = 0
$$

The first term does not depend on $x$, so $\partial u/\partial x$ cannot either, and the velocity is a straight line in $x$. It is zero at the wall and $-V_p$ at the piston: $`u = -V_p\,x/L`$. Inserting this, and using $dL/dt = -V_p$,

$$
\frac{1}{\rho} \frac{d\rho}{dt} = \frac{V_p}{L} = -\frac{1}{L} \frac{dL}{dt}
\qquad\Longrightarrow
\qquad \rho L = \text{constant}
$$

The mass per unit area of the piston does not change, as it must be. Take $L_0 = 0.2\ \text{m}$, $\rho_0 = 1.2\ \text{kg/m}^3$ and $V_p = 0.5\ \text{m/s}$. After $0.2\ \text{s}$ the length has halved to $0.1\ \text{m}$ and the density has doubled to $2.4\ \text{kg/m}^3$. It is rising at $\rho V_p/L = 2.4 \times 0.5/0.1 = 12\ \text{kg/m}^3$ per second, four times as fast as at the start.

![Paths of gas parcels under a piston, and the density of the gas against time](../../../scripts/plots/mass_conservation_examples/mass_conservation_piston.png)

On the left, time runs upward. The blue lines are parcels; they keep their order and draw together in equal proportion, which is what a uniform density means. On the right, the density climbs ever more steeply, because the same piston speed is a larger and larger fraction of the remaining length.

## Special Forms

A pipe or a river is often described by one coordinate, with area $A(x, t)$ and mean speed $u$. Applying the integral form to a short slice gives

$$
\frac{\partial(\rho A)}{\partial t} + \frac{\partial(\rho u A)}{\partial x} = 0
$$

The area belongs inside both derivatives. Leaving it out is right only for a duct of constant cross-section. In steady flow the equation integrates to $\rho u A = \dot m$, the starting point for [nozzle flow](../compressible_flow/isentropic_flow.md).

In **cylindrical coordinates** $(r, \theta, z)$, suited to pipes and jets,

$$
\frac{\partial\rho}{\partial t} + \frac{1}{r} \frac{\partial(r\rho v_r)}{\partial r} +
\frac{1}{r} \frac{\partial(\rho v_\theta)}{\partial\theta} +
\frac{\partial(\rho v_z)}{\partial z} = 0
$$

and in **spherical coordinates** $(r, \theta, \phi)$, with $\theta$ measured from the axis,

```math
\frac{\partial\rho}{\partial t} + \frac{1}{r^2}
\frac{\partial(r^2\rho v_r)}{\partial r} + \frac{1}{r\sin\theta}
\frac{\partial(\sin\theta\,\rho v_\theta)}{\partial\theta} + \frac{1}{r\sin\theta}
\frac{\partial(\rho v_\phi)}{\partial\phi} = 0
```

The factors $r$ and $r^2$ are geometry: a flow spreading outward passes through ever larger surfaces, and so it slows down even though nothing holds it back.

### The Stream Function

In two dimensions, incompressible continuity ties $u$ and $v$ together, so one function should be enough to describe both. Define the **stream function** $\psi$ by

$$
u = \frac{\partial\psi}{\partial y},
\qquad v = -\frac{\partial\psi}{\partial x}
$$

Then $\partial u/\partial x + \partial v/\partial y = \partial^2\psi/\partial x\partial y - \partial^2\psi/\partial y\partial x = 0$ whatever $\psi$ is. Continuity is satisfied once and for all. Moreover, along a line $\psi = \text{constant}$ we have $`0 = d\psi = -v\,dx + u\,dy`$, so the line runs in the direction of the velocity: it is a streamline. The difference in $\psi$ between two streamlines is the flow rate between them, per unit depth. The note on [potential flow](../inviscid_flow/potential_flow.md) uses this throughout.

## What It Means for a CFD Code

For a mesh cell of volume $V$ with faces $f$ of area $A_f$, the integral form becomes a sum,

```math
\frac{d}{dt}(\rho V) + \sum_f \rho_f\,(\mathbf{v}\cdot\mathbf{n})_f\, A_f = 0
```

Whatever leaves one cell through a face enters its neighbour through the same face, so on summing over the mesh all interior faces cancel. Total mass is then conserved to rounding error, no matter how coarse the mesh is. The leftover of this sum in each cell is the *continuity residual* that solvers print while they iterate.

Incompressible flow has a peculiar difficulty. The equation $\nabla\cdot\mathbf{v} = 0$ has no time derivative and does not mention the pressure. It is a constraint, and the pressure must adjust itself at every instant so that the [momentum equation](./navier_stokes.md) produces a velocity that satisfies it. Algorithms such as SIMPLE and the projection method exist to find that pressure.

Continuity alone never determines a flow. In the nozzle above it fixed the *mean* speed at each section, but not how the speed varies across the section. For that, forces are needed.

## Related Scripts

- [Conservation of Mass in Three Pictures](../../../scripts/plots/mass_conservation_examples/): Shows what the continuity equation says about a contracting nozzle, a parcel of fluid that is stretched, and a gas compressed by a piston.
- [Compressible vs. Incompressible Duct Flow](../../../scripts/plots/compressible_vs_incompressible/): follows air through a 13 m pipe with wall friction, once with its true density changes (Fanno flow) and once with constant density, to show how the compressible stream accelerates while its pressure falls ever faster.
- [Flow Rate Through a Circular Pipe](../../../scripts/plots/flow_rate_pipe/): computes the volumetric flow rate $Q = \pi r^2 v$ of a circular pipe and draws the slug of fluid that passes a section in a quarter of a second.
- [Microscopic vs. Macroscopic View of a Fluid](../../../scripts/plots/microscopic_view/): shows when a crowd of molecules can be treated as a continuous fluid, by counting the molecules of air in boxes of growing size.
- [Converging-Diverging Nozzle Flow](../../../scripts/plots/nozzle_flow/): computes quasi-one-dimensional flow through a converging-diverging (de Laval) nozzle whose exit area is twice the throat area, from the subsonic regime through a normal shock in the diverging part to the shock-free design condition.
- [Double Gyre Chaotic Mixing](../../../scripts/simulations/double_gyre_chaotic_mixing/): advects 720 000 passive dye tracers through the time-periodic double gyre and animates how the flow stretches and folds them into ever finer filaments.
- [Eulerian Cylinder Flow](../../../scripts/simulations/eulerian_cylinder_flow/): simulates 2D incompressible, inviscid flow past a circular cylinder on a fixed Eulerian grid and animates a dye tracer with Matplotlib.

## Exercises

**Exercise 1.** A heart pumps 5.0 litres of blood per minute through an aorta of 25 mm diameter. The same blood then passes through capillaries of 8 μm diameter at 0.5 mm/s. Find the mean speed in the aorta and the number of open capillaries.

<details>
<summary>Answer</summary>

$Q = 5.0\times10^{-3}/60 = 8.33\times10^{-5}$ m³/s. The aorta has $A = \frac{\pi}{4}(0.025)^2 = 4.91\times10^{-4}$ m², so $v = 0.170$ m/s. The capillaries need a total area of $Q/(5\times10^{-4}) = 0.167$ m². One has $\frac{\pi}{4}(8\times10^{-6})^2 = 5.03\times10^{-11}$ m², so there are about $3.3\times10^9$ of them. The flow is slowest in the narrowest vessels because there are so many.

</details>

**Exercise 2.** Show that the two-dimensional field $u = 3x + y$, $v = 2x - 3y$ satisfies the incompressible continuity equation, and find its stream function.

<details>
<summary>Answer</summary>

$\partial u/\partial x + \partial v/\partial y = 3 - 3 = 0$. From $\partial\psi/\partial y = 3x + y$ follows $\psi = 3xy + \frac12 y^2 + f(x)$. Then $v = -\partial\psi/\partial x = -3y - f'(x)$ must equal $2x - 3y$, so $f' = -2x$ and $f = -x^2$. The stream function is $\psi = 3xy + \frac12 y^2 - x^2$, up to a constant.

</details>

**Exercise 3.** A steady, incompressible, two-dimensional flow is purely radial, $v_r(r)$. Find $v_r$ from the cylindrical form and relate the constant to the flow rate $Q$ per unit depth. What changes for a spherical point source?

<details>
<summary>Answer</summary>

$\frac{1}{r}\frac{d(r v_r)}{dr} = 0$ gives $v_r = C/r$. The flow through a circle is $2\pi r v_r = 2\pi C = Q$, so $v_r = Q/(2\pi r)$. In spherical coordinates $\frac{d(r^2 v_r)}{dr} = 0$, and the flow through a sphere gives $v_r = Q/(4\pi r^2)$. Both are singular at the origin, where the source sits.

</details>

**Exercise 4.** Air in a duct of constant area is heated from 300 K to 600 K at nearly constant pressure. It enters at 10 m/s. At what speed does it leave? Is this flow incompressible?

<details>
<summary>Answer</summary>

At constant pressure the density is proportional to $1/T$, so it halves. With $\rho u$ constant the speed doubles to 20 m/s. The Mach number is below 0.06, yet the flow is not incompressible: each parcel expands as it warms, so $D\rho/Dt \ne 0$ and $\nabla\cdot\mathbf{v} > 0$. Low speed rules out density changes caused by motion, not those caused by heat.

</details>

## References

- G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
- P. K. Kundu, I. M. Cohen, D. R. Dowling, *Fluid Mechanics*, 6th ed., Academic Press, 2016.
- R. Aris, *Vectors, Tensors, and the Basic Equations of Fluid Mechanics*, Prentice-Hall, 1962.
