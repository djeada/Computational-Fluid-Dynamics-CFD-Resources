# Flow Kinematics

Smoke rises from a chimney in a shifting wind. The plume has a shape. Is that shape the path the smoke has taken? Is it the direction in which the wind is blowing? In general it is neither. And while the smoke drifts, each small puff is stretched into a streak and turned. How much of that is stretching, and how much is turning?

Kinematics answers such questions from the velocity field alone, without asking for forces. It provides the lines used to draw flows, and the two quantities, strain rate and vorticity, from which the laws of motion are later built. It assumes that you know the velocity field $\vec{v}(\vec{x}, t)$ and the material derivative $D/Dt$ from the note on [Eulerian and Lagrangian descriptions](eulerian_lagrangian_flows.md).

## Three Kinds of Lines

A **streamline** is a curve that points along the velocity everywhere, at one frozen instant. In two dimensions it satisfies

$$
\frac{dy}{dx} = \frac{v}{u}
$$

with $t$ held fixed. No fluid crosses a streamline at that instant.

A **pathline** is the route of one parcel, the solution of $d\vec{X}/dt = \vec{v}(\vec{X}, t)$. It is what a long-exposure photograph of a spark shows.

A **streakline** joins all the parcels that have passed through one point, such as the mouth of a chimney. Smoke and dye show streaklines.

If the flow is steady, the three are the same. Every parcel that leaves the chimney follows the parcel before it, and all of them follow the fixed streamline. If the flow is unsteady, they can differ completely.

**Example.** Let the wind blow with a steady $U = 2\ \text{m/s}$ in the $x$ direction, and let it swing sideways with $v = V\cos\omega t$, where $V = 2\ \text{m/s}$ and the period is $10\ \text{s}$, so $\omega = 0.628\ \text{s}^{-1}$. The source is at the origin.

At a fixed instant the wind has the same direction everywhere, so the streamlines are straight lines with slope $\cos\omega t$.

The puff released at $t = 0$ is at $x = Ut$, $y = (V/\omega)\sin\omega t$. Its path is a sine wave with an amplitude of $V/\omega = 3.2\ \text{m}$ and a length of $20\ \text{m}$.

The smoke seen at time $t$ consists of puffs released at all earlier times $s$. Each has drifted from $s$ to $t$:

$$
x = U(t - s),
\qquad y = \frac{V}{\omega}\left(\sin\omega t - \sin\omega s\right)
$$

![Streamline, pathline and streakline through the same source at the same instant](../../../scripts/plots/eulerian_lagrangian_flows/streamlines_pathlines_streaklines.png)

The figure shows all three after $12.5\ \text{s}$. At this moment the wind blows straight along $x$, and the streamline is flat. The smoke stands up to $6.4\ \text{m}$ above it. The first puff is now at the far right end, where its path and the smoke meet. At the source itself the smoke leaves along the streamline, as it must. Everywhere else the three lines have little to do with each other.

The practical lesson is to know which line you are looking at. Dye in a water tunnel gives streaklines, while a CFD program draws streamlines. In an unsteady flow, such as the wake of a cylinder, comparing the two directly is a mistake. The [pathline simulation](../../../scripts/simulations/steady_and_unsteady_pathlines_with_vortex_shedding/) shows this case.

## What Happens to a Small Piece of Fluid

Draw a small square in the fluid and let it go. It is carried along, but its corners move at slightly different speeds, so it also changes. Close to its centre, at a small distance $(\Delta x, \Delta y)$, the velocity relative to the centre is

```math
\begin{pmatrix} \Delta u \\ \Delta v \end{pmatrix} =
\begin{pmatrix} \partial u/\partial x & \partial u/\partial y \\ \partial v/\partial x & \partial v/\partial y \end{pmatrix}
\begin{pmatrix} \Delta x \\ \Delta y \end{pmatrix}
```

These four numbers, nine in three dimensions, form the **velocity gradient tensor** $\nabla\vec{v}$. They contain everything that happens to the shape of the square.

Any square matrix is the sum of a symmetric and an antisymmetric one:

$$
\frac{\partial u_i}{\partial x_j} = S_{ij} + W_{ij},
\qquad
S_{ij} = \frac12\left(\frac{\partial u_i}{\partial x_j} +
\frac{\partial u_j}{\partial x_i}\right),
\qquad
W_{ij} = \frac12\left(\frac{\partial u_i}{\partial x_j} -
\frac{\partial u_j}{\partial x_i}\right)
$$

The point of the split is that the two parts do different things.

![A square of fluid under strain, under rotation and under shear](../../../scripts/plots/eulerian_lagrangian_flows/fluid_element.png)

**The symmetric part stretches.** $S_{ij}$ is the **strain-rate tensor**. In the first panel $\partial u/\partial x = 0.5\ \text{s}^{-1}$ and $\partial v/\partial y = -0.5\ \text{s}^{-1}$. Lengths along $x$ grow at a rate of 50% per second, and those along $y$ shrink at the same rate. After $0.9\ \text{s}$ the square is $e^{0.45} = 1.57$ times as long and $0.64$ times as high. A symmetric matrix always has perpendicular axes along which it only stretches or shrinks. For these axes, here $x$ and $y$, there is no turning at all.

**The antisymmetric part turns.** In the second panel the corners circle the centre, and the square keeps its shape. In two dimensions $W$ contains a single number, $\frac12(\partial v/\partial x - \partial u/\partial y)$, which is the angular velocity.

**Shear does both.** In the third panel only $\partial u/\partial y = 1\ \text{s}^{-1}$ is different from zero, as in the flow next to a wall. Half of it is strain, along the diagonals, and half is clockwise rotation at $0.5\ \text{rad/s}$. Look at the diagonals of the square: one has grown and the other has shrunk, and both have turned clockwise.

Only the strain costs force. A fluid that turns like a rigid body has no layers sliding over each other. This is why the viscous stress in the [Navier–Stokes equations](../governing_equations/navier_stokes.md) contains $S_{ij}$, as $2\mu S_{ij}$, and not $W_{ij}$.

### Change of Volume

The diagonal elements of $S$ stretch the three sides of a small box. Its volume changes at the relative rate

$$
\frac{1}{\mathcal{V}} \frac{D\mathcal{V}}{Dt} = \frac{\partial u}{\partial x} +
\frac{\partial v}{\partial y} + \frac{\partial w}{\partial z} = \nabla\cdot\vec{v}
$$

This gives the divergence its meaning: it is the rate at which parcels expand. An incompressible flow has $\nabla\cdot\vec{v} = 0$, and what is gained in one direction is lost in another, as in the first panel, where $1.57 \times 0.64 = 1.00$.

## Vorticity

Twice the angular velocity of a parcel is the **vorticity**,

$$
\vec{\omega} = \nabla\times\vec{v},
\qquad \text{in two dimensions}
\qquad \omega_z = \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y}
$$

It measures how fast a parcel spins about itself. That is not the same as moving on a curved path. Imagine a small paddle wheel with two crossed blades floating in the flow.

![Paddles carried around a rigidly rotating fluid and around a free vortex](../../../scripts/plots/eulerian_lagrangian_flows/vorticity_paddles.png)

On the left the fluid rotates like a solid disk, $v_\theta = \Omega r$, as coffee does after steady stirring. The paddle always shows the same blade, marked in red, to the centre. In one trip around it also turns once about itself. The vorticity is $2\Omega$ everywhere.

On the right is a **free vortex**, $v_\theta = \Gamma/(2\pi r)$, close to the flow around the drain of a bathtub. The paddle travels in the same circle, but the red blade stays horizontal. Being carried around turns it one way. The fluid, however, moves faster on the side near the centre than on the far side, and that turns it the other way. The two effects cancel exactly. In polar coordinates

$$
\omega_z = \frac{1}{r} \frac{d(r v_\theta)}{dr}
$$

which is $2\Omega$ for the first flow and zero for the second, since $rv_\theta$ is constant.

The reverse also occurs. In a straight shear flow $u = \dot\gamma y$ no streamline is curved, and still $\omega_z = -\dot\gamma$ everywhere.

**Example.** In the air $1\ \text{mm}$ above a wing the speed may rise from zero to $10\ \text{m/s}$. The vorticity there has a magnitude of about $10/10^{-3} = 10^4\ \text{s}^{-1}$, and parcels spin at half that rate, nearly 800 turns per second. A tornado with winds of $80\ \text{m/s}$ at a radius of $50\ \text{m}$, rotating like a solid inside it, has a vorticity of only $2 \times 80/50 = 3.2\ \text{s}^{-1}$. Vorticity is large where the velocity changes over a short distance, not where the motion looks most impressive.

A flow without vorticity is called **irrotational**. Its velocity can be written as the gradient of a potential, which turns the equations into a much simpler one. This is the subject of [potential flow](../inviscid_flow/potential_flow.md). The idea is useful because in a fluid of constant density vorticity enters a uniform stream only at solid surfaces. Outside the boundary layer and the wake, the flow stays irrotational.

The total vorticity inside a closed loop equals the **circulation**, the sum of the velocity along the loop:

```math
\Gamma = \oint \vec{v}\cdot d\vec{l} = \int \omega_z\, dA
```

The free vortex seems to break this rule, as its vorticity is zero and its circulation is not. All its vorticity sits in the point at the centre, where the formula for the speed blows up. In a real vortex, viscosity spreads it over a core of finite size, in which the fluid turns almost like a solid.

## Limits

The split into strain and rotation is exact at a point, and approximate for a piece of finite size. It holds as long as the velocity varies linearly across the piece. In a boundary layer one millimetre thick, that means pieces of a few hundredths of a millimetre.

It also describes rates at one instant. Over a long time, strain and rotation act on a shape that they have already changed, and even a simple field can draw a blob out into an endlessly folded thread.

On a computer, all the derivatives are taken from values on a mesh. A vortex that is only three or four cells wide has a strongly underestimated peak vorticity. Plots of vorticity are therefore a good test of a mesh, and a poor source of absolute numbers unless the mesh has been refined.

## Related Scripts

- [Eulerian and Lagrangian Flow Descriptions](../../../scripts/plots/eulerian_lagrangian_flows/): contrasts the Eulerian and Lagrangian descriptions of fluid motion using the time-dependent Double Gyre flow.
- [Steady and Unsteady Pathlines Around a Cylinder with Vortex Shedding](../../../scripts/simulations/steady_and_unsteady_pathlines_with_vortex_shedding/): compares streamlines and particle pathlines for steady potential flow past a cylinder with circulation and for an unsteady version of the same flow with a kinematic vortex-shedding model.
- [Decaying 2D Turbulence](../../../scripts/simulations/decaying_2d_turbulence/): simulates freely decaying two-dimensional turbulence in a doubly periodic box and animates how a random vorticity field organises itself into coherent vortices that merge into ever larger ones.
- [Double Gyre Chaotic Mixing](../../../scripts/simulations/double_gyre_chaotic_mixing/): advects 720 000 passive dye tracers through the time-periodic double gyre and animates how the flow stretches and folds them into ever finer filaments.
- [Leapfrogging Vortex Pairs](../../../scripts/simulations/point_vortex_leapfrogging/): simulates two coaxial vortex pairs, four point vortices in all, that leapfrog: the rear pair contracts, speeds up and slips through the front pair, which widens and slows down, and then the two swap roles again and again.

## Exercises

**Exercise 1.** For the steady field $u = x^2$, $v = -2xy$, check that it is incompressible, and find the acceleration of the parcel at $(1, 2)$ and the vorticity there.

<details>
<summary>Answer</summary>

$\partial u/\partial x + \partial v/\partial y = 2x - 2x = 0$, so it is incompressible.

The field is steady, so only the convective part of the acceleration is left:

```math
a_x = u\frac{\partial u}{\partial x} + v\frac{\partial u}{\partial y} = 2x^3,
\qquad
a_y = u\frac{\partial v}{\partial x} + v\frac{\partial v}{\partial y} = x^2(-2y) + (-2xy)(-2x) = 2x^2y
```

At $(1, 2)$ this is $(2, 4)$. The vorticity is $\partial v/\partial x - \partial u/\partial y = -2y = -4$.

</details>

**Exercise 2.** Consider $u = 1$, $v = t$. Find the streamlines at time $t$, and the path of the parcel that is at the origin when $t = 0$.

<details>
<summary>Answer</summary>

At a fixed time $dy/dx = t$, so the streamlines are straight lines with slope $t$. The path follows from $x = t$ and $y = t^2/2$, which gives the parabola $y = x^2/2$. At each moment the path is tangent to the streamline through the parcel's position, although the two curves are different.

</details>

**Exercise 3.** For the shear flow $u = \dot\gamma y$, write down $S$, $W$ and the vorticity. In which direction is the fluid stretched the fastest, and at what rate?

<details>
<summary>Answer</summary>

$S_{xy} = S_{yx} = \dot\gamma/2$ with zeros on the diagonal, $W_{xy} = \dot\gamma/2 = -W_{yx}$, and $\omega_z = -\dot\gamma$, a clockwise spin at the angular velocity $\dot\gamma/2$.

The eigenvalues of $S$ are $\pm\dot\gamma/2$, with eigenvectors along the diagonals $(1, 1)$ and $(1, -1)$. The fluid is stretched the fastest at $45^\circ$ to the flow, at the rate $\dot\gamma/2$, and compressed at the same rate at right angles to that.

</details>

**Exercise 4.** A simple model of a real vortex rotates like a solid inside the radius $a$ and like a free vortex outside: $v_\theta = \Omega r$ for $r < a$ and $v_\theta = \Omega a^2/r$ for $r > a$. Find the circulation around a circle of radius $r$ in both regions and check it against the vorticity inside. For the tornado of the example, how strong is the wind $500\ \text{m}$ from the centre?

<details>
<summary>Answer</summary>

The circulation is $2\pi r v_\theta$. Inside it is $2\pi\Omega r^2$, which equals the vorticity $2\Omega$ times the area $\pi r^2$. Outside it is $2\pi\Omega a^2$ for every $r$, as there is no further vorticity to add.

At ten times the core radius the speed is a tenth of the maximum, $8$ m/s.

</details>

## References

- P. K. Kundu, I. M. Cohen, D. R. Dowling, *Fluid Mechanics*, 6th ed., Academic Press, 2016.
- R. L. Panton, *Incompressible Flow*, 4th ed., Wiley, 2013.
- R. Aris, *Vectors, Tensors, and the Basic Equations of Fluid Mechanics*, Prentice-Hall, 1962.
