# Potential Flow Theory

Air approaches a wing in a smooth, uniform stream. Before it arrives, no parcel of it is rotating. Pressure cannot set it spinning, because pressure on a small ball of fluid acts through the centre. Only friction could, and friction is confined to a thin layer at the surface. So outside that layer the air stays free of rotation all the way around the wing.

This simple observation reduces the nonlinear equations of motion to a single linear one, the same that governs electrostatics and steady heat conduction. Solutions can then be added together. From a uniform stream, a source, a vortex and little else one can assemble the flow around a cylinder, around a spinning ball, and around an airfoil, and find the lift.

## One Function Instead of Three

The rotation of a fluid is measured by the **vorticity** $\boldsymbol\omega = \nabla\times\mathbf{v}$, twice the local angular velocity. Where it vanishes the flow is **irrotational**, and vector calculus then guarantees that the velocity is the gradient of a scalar, the **velocity potential** $\phi$:

$$
\mathbf{v} = \nabla\phi
$$

Insert this into the [continuity equation](../governing_equations/continuity.md) for constant density, $\nabla\cdot\mathbf{v} = 0$:

$$
\nabla^2\phi = 0
$$

This is **Laplace's equation**. It is linear, so if $\phi_1$ and $\phi_2$ are solutions, any combination of them is one too. There is no time in it: the flow responds to its boundaries at once, everywhere.

What has happened to Newton's law? It has already been used, to argue that the flow remains irrotational. (*Kelvin's theorem* states it exactly. In a fluid without friction, whose density depends only on pressure, the circulation around any closed loop that moves with the fluid never changes.) The momentum equation then only has to deliver the pressure. With $\boldsymbol\omega = 0$ the convective term is $(\mathbf{v}\cdot\nabla)\mathbf{v} = \nabla(\frac12V^2)$, and for steady flow

$$
\nabla\left(\frac{p}{\rho} + \tfrac12V^2 + gz\right) = 0
$$

which is [Bernoulli's equation](./bernoulli.md) with one constant for the entire flow. So the recipe is: solve Laplace's equation for the velocity, then read off the pressure.

At a solid wall the fluid may not pass through, $\partial\phi/\partial n = 0$. That is the only condition Laplace's equation can take. The fluid will slide along the wall, and this is the price of the simplification.

## Building Blocks

In two dimensions there is also the stream function $\psi$ with $u = \partial\psi/\partial y$ and $v = -\partial\psi/\partial x$, whose contours are the streamlines. Comparing with $u = \partial\phi/\partial x$ and $v = \partial\phi/\partial y$,

$$
\frac{\partial\phi}{\partial x} = \frac{\partial\psi}{\partial y},
\qquad \frac{\partial\phi}{\partial y} = -\frac{\partial\psi}{\partial x}
$$

These are the Cauchy–Riemann equations. They say that $\phi + i\psi$ is a differentiable function of the complex number $z = x + iy$. We call it the **complex potential** $F(z)$, and its derivative is the velocity:

$$
F = \phi + i\psi,
\qquad \frac{dF}{dz} = u - iv
$$

Mind the minus sign. The reward for this step is large: *every* differentiable function of $z$ is a possible flow. Four of them are enough for this note.

| Flow | $F(z)$ | velocity | $\psi$ |
| --- | --- | --- | --- |
| uniform stream | $Uz$ | $u = U$ | $Uy$ |
| source of strength $m$ | $\frac{m}{2\pi}\ln z$ | $v_r = \frac{m}{2\pi r}$ | $\frac{m}{2\pi}\theta$ |
| vortex of circulation $\Gamma$ | $-\frac{i\Gamma}{2\pi}\ln z$ | $v_\theta = \frac{\Gamma}{2\pi r}$ | $-\frac{\Gamma}{2\pi}\ln r$ |
| doublet | $\frac{\kappa}{z}$ | falls off as $\frac{1}{r^2}$ | $-\frac{\kappa\sin\theta}{r}$ |

![Streamlines of a uniform stream, a source, a vortex and a doublet](../../../scripts/algorithms/potential_flow_superposition/potential_elementary_flows.png)

The strength $m$ is the volume flowing out per unit depth and time; if negative, it is a sink. The **circulation** $\Gamma = \oint\mathbf{v}\cdot d\mathbf{s}$ is counted positive counterclockwise. The doublet is what remains of a source and a sink that are moved together while their strength grows.

The vortex looks like the very opposite of an irrotational flow. But the parcels only travel in circles; they do not spin. A small paddle wheel would keep pointing in the same direction, like a cabin on a Ferris wheel. All the vorticity is concentrated in the single point at the centre.

## A Cylinder

Put a doublet into a uniform stream, with a strength chosen as $\kappa = Ua^2$:

$$
F(z) = U\left(z + \frac{a^2}{z}\right)
$$

On the circle $z = ae^{i\theta}$ this is $F = 2Ua\cos\theta$, which is real. So $\psi = 0$ all along the circle: it is a streamline, no fluid crosses it, and we may regard it as a solid cylinder of radius $a$. Differentiate to find the speed on its surface:

```math
\frac{dF}{dz} = U\left(1 - e^{-2i\theta}\right) = 2iU\sin\theta\, e^{-i\theta}
\qquad\Longrightarrow
\qquad |V| = 2U|\sin\theta|
```

The fluid stops at the front and at the back, and passes the top at twice the speed of the stream, whatever the size of the cylinder. Bernoulli's equation gives the pressure,

$$
C_p = \frac{p - p_\infty}{\frac12\rho U^2} = 1 - 4\sin^2\theta
$$

**Example.** Wind at $10\ \text{m/s}$ blows across a round tank. The dynamic pressure is $\frac12(1.225)(100) = 61\ \text{Pa}$. At the sides, $\theta = 90^\circ$, the pressure is $3 \times 61 = 184\ \text{Pa}$ below that of the free stream. It is zero, relative to the stream, at $30^\circ$ from the front. That is where to drill the static holes of a cylindrical probe.

### No Drag

$C_p$ is the same at $\theta$ and at $180^\circ - \theta$. The pressure at the back pushes forward as strongly as the pressure at the front pushes back, so the drag is zero. This holds for every body, not only for the cylinder, and is known as **d'Alembert's paradox**. In reality the flow around a cylinder follows the theory over the front only. Near the sides the boundary layer runs into rising pressure and [separates](../viscous_flow/boundary_layers.md), behind it lies a broad wake at low pressure, and the drag coefficient is about $1$ instead of $0$.

### Adding Circulation

A vortex at the centre flows along the circle, so it can be added without disturbing the boundary:

$$
F(z) = U\left(z + \frac{a^2}{z}\right) - \frac{i\Gamma}{2\pi}\ln z,
\qquad v_\theta = -2U\sin\theta + \frac{\Gamma}{2\pi a} \quad \text{at } r = a
$$

![Flow past a cylinder for three values of the circulation, with the stagnation points marked](../../../scripts/algorithms/potential_flow_superposition/potential_cylinder.png)

Clockwise circulation, $\Gamma < 0$, helps the flow over the top and opposes it below. The stagnation points, where $\sin\theta = \Gamma/(4\pi Ua)$, slide down the lower side. At $\Gamma = -4\pi Ua$ they meet at the bottom, and for more circulation they leave the surface. Above the cylinder the streamlines crowd together. The flow there is faster, the pressure is lower, and the cylinder is pulled upward.

How strongly? With $K = \Gamma/(2\pi a)$, the pressure is $p = \text{const} - \frac12\rho(K - 2U\sin\theta)^2$. The vertical force per unit length is $`-\int_0^{2\pi}p\sin\theta\,a\,d\theta`$, and only the cross term $2\rho UK\sin\theta$ in $p$ survives the integration:

```math
F_y = -2\rho UKa\int_0^{2\pi}\sin^2\theta\, d\theta = -2\pi\rho UKa = -\rho U\Gamma
```

The radius has dropped out. The **Kutta–Joukowski theorem** says that this result does not depend on the shape either: any body with circulation $\Gamma$ in a stream $U$ feels a force of magnitude

$$
L = \rho U|\Gamma|
$$

per unit span, at right angles to the stream. The minus sign shows that a clockwise circulation in a stream from left to right lifts. Many books count clockwise as positive and write $L = \rho U\Gamma$.

For any body the force can be found from **Blasius's theorem**, a contour integral around it,

$$
F_x - iF_y = \frac{i\rho}{2}\oint\left(\frac{dF}{dz}\right)^2dz
$$

Far away every flow around a closed body looks like $dF/dz = U - \frac{i\Gamma}{2\pi z} + \dots$. The square contains the term $-\frac{iU\Gamma}{\pi z}$, whose contour integral is $2\pi i$ times its coefficient, $2U\Gamma$. So $F_x - iF_y = i\rho U\Gamma$: no drag, and the lift above.

## An Airfoil

A differentiable function can also be used as a map that bends one picture into another and carries the streamlines along. The **Joukowski map**

$$
z = \zeta + \frac{b^2}{\zeta}
$$

turns a circle around the origin of radius $b$ into a flat plate of length $4b$. Shift the circle a little to the left, but let it still pass through $\zeta = b$, and the plate becomes a rounded shape with a sharp trailing edge. Shift it up as well, and the shape is curved. The flow around the circle is known, so the flow around the airfoil is too.

But which one? The circulation is still free. For most values the air has to go round the sharp trailing edge, where the speed would be infinite. In a real fluid, friction does not allow that. The flow leaves the edge smoothly instead, and there is only one value of $\Gamma$ for which it does. This is the **Kutta condition**: the one point where viscosity enters the theory, as a rule rather than an equation.

![Flow around an airfoil without circulation and with the Kutta condition, and the pressure on its surface](../../../scripts/algorithms/potential_flow_superposition/potential_joukowski_airfoil.png)

Compare the trailing edge in the first two panels. Without circulation the air curls around it from below and stops on the upper side. With the right circulation both streams leave the edge together, and the whole flow is deflected downward. The third panel shows the pressure, with suction plotted upward. The area between the curves is the lift.

On the circle, of radius $R$, the condition demands a stagnation point at $\zeta = b$. If the line from the centre to that point slopes down by the angle $\beta$, and the stream arrives at the angle of attack $\alpha$, then

$$
\Gamma = -4\pi UR\sin(\alpha + \beta),
\qquad C_L = \frac{L}{\frac12\rho U^2c} = 8\pi \frac{R}{c}\sin(\alpha + \beta)
$$

with $c$ the chord. For the airfoil in the figure, $\alpha = 6^\circ$, $\beta = 4.16^\circ$, $`R = 1.103\,b`$ and $`c = 4.034\,b`$, so $C_L = 1.21$. For a thin plate $R/c = \frac14$ and $C_L = 2\pi\sin\alpha$. Lift grows by about $0.11$ per degree, a number that real airfoils follow to within some ten percent, until they stall at around $12^\circ$ to $16^\circ$.

**Example.** A section of $1\ \text{m}$ chord at this angle flies at $50\ \text{m/s}$ near the ground. The dynamic pressure is $1531\ \text{Pa}$ and the lift is $1.21 \times 1531 = 1856\ \text{N}$ per metre of span. The circulation is $L/(\rho U) = 30.3\ \text{m}^2/\text{s}$.

Where does it come from, if circulation cannot change? When the wing starts, the air does go round the edge for a moment, and a vortex rolls up and is left behind at the runway. Its circulation is equal and opposite to that of the wing. The total is still zero.

## Walls and Panels

A wall can be imitated by a mirror. A source near a wall needs an image of the *same* sign behind it, so that the two flows meet and turn along the wall. A vortex needs one of the *opposite* sign. A wing near the ground, seen this way, flies together with its reflection, and this explains why its lift increases as it comes in to land.

For arbitrary shapes, computers do what we did by hand. A **panel method** covers the surface with many small sources and vortices of unknown strength and requires zero normal velocity at each panel. That gives a linear system, usually solved in a fraction of a second. Codes such as XFOIL add a boundary layer to it.

The theory describes the flow outside the boundary layer, as long as that layer stays attached, and at Mach numbers below about $0.3$. It tells you the lift and the pressure distribution. It knows nothing of friction, separation, stall or the drag of a blunt body.

## Related Scripts

- [Potential Flow by Superposition and Conformal Mapping](../../../scripts/algorithms/potential_flow_superposition/): Builds plane potential flows from a uniform stream, a source, a vortex and a doublet, and maps the flow past a cylinder onto a Joukowski airfoil.
- [Thin-Airfoil Theory, Panel Method and Drag Polar](../../../scripts/algorithms/airplane_thin_airfoil_and_polar/): computes the lift of a NACA 4-digit airfoil with thin-airfoil theory and with a Hess–Smith panel method, then turns the section result into a finite-wing lift curve, a parabolic drag polar and the power-required curve of a light aircraft.
- [Double Gyre Chaotic Mixing](../../../scripts/simulations/double_gyre_chaotic_mixing/): advects 720 000 passive dye tracers through the time-periodic double gyre and animates how the flow stretches and folds them into ever finer filaments.
- [Laplace Equation Maze Solver](../../../scripts/simulations/laplace_equation_maze_solver/): solves a randomly generated maze by computing a potential that satisfies Laplace's equation in the maze passages and then following the potential uphill from the entrance to the exit.
- [Leapfrogging Vortex Pairs](../../../scripts/simulations/point_vortex_leapfrogging/): simulates two coaxial vortex pairs, four point vortices in all, that leapfrog: the rear pair contracts, speeds up and slips through the front pair, which widens and slows down, and then the two swap roles again and again.
- [Steady and Unsteady Pathlines Around a Cylinder with Vortex Shedding](../../../scripts/simulations/steady_and_unsteady_pathlines_with_vortex_shedding/): compares streamlines and particle pathlines for steady potential flow past a cylinder with circulation and for an unsteady version of the same flow with a kinematic vortex-shedding model.

## Exercises

**Exercise 1.** Add a source of strength $m = 2$ m²/s at the origin to a stream of 5 m/s along $x$. Find the stagnation point and the width far downstream of the region filled by fluid from the source.

<details>
<summary>Answer</summary>

On the negative $x$ axis $u = U + m/(2\pi x) = 0$ at $x = -m/(2\pi U) = -0.0637$ m. Far downstream the source fluid moves at speed $U$, so it fills a width of $m/U = 0.4$ m. The dividing streamline can be taken as a solid, half-infinite body with a rounded nose.

</details>

**Exercise 2.** Show that the circulation around any circle centred on a vortex is $\Gamma$ although the vorticity is zero for $r > 0$.

<details>
<summary>Answer</summary>

$`\oint v_\theta r\,d\theta = \frac{\Gamma}{2\pi r}\,2\pi r = \Gamma`$ for every $r$. The vorticity is $\frac1r\frac{d(rv_\theta)}{dr} = 0$ since $rv_\theta$ is constant. By Stokes's theorem the circulation must then come from the centre, where the vorticity is infinitely concentrated.

</details>

**Exercise 3.** A cylinder of radius 0.5 m in a 10 m/s stream of air ($\rho = 1.225$ kg/m³) carries a circulation $\Gamma = +20$ m²/s. Find the stagnation points and the size and direction of the force. How large is $C_p$ at the bottom?

<details>
<summary>Answer</summary>

$\sin\theta = 20/(4\pi \times 10 \times 0.5) = 0.318$, so $\theta = 18.6^\circ$ and $161.4^\circ$. The force is $1.225 \times 10 \times 20 = 245$ N per metre. Counterclockwise circulation speeds up the flow below, so the force points down. At $\theta = 270^\circ$ the speed is $20 + 6.37 = 26.4$ m/s and $C_p = 1 - 2.637^2 = -5.95$.

</details>

**Exercise 4.** A vortex of circulation $\Gamma$ sits at a height $h$ above a flat floor. With what velocity does it move? What does this say about the wake of a landing airliner, with $\Gamma = 400$ m²/s and a distance of 50 m between its two vortices?

<details>
<summary>Answer</summary>

The floor is replaced by an image of circulation $-\Gamma$ at depth $h$. A vortex does not move itself, but the image, a distance $2h$ away, moves it parallel to the floor at $\Gamma/(4\pi h)$. The two wake vortices move each other in the same way: at the distance 50 m they sink together at $400/(2\pi \times 50) = 1.27$ m/s. Near the ground their images drive them apart, and they may drift onto a parallel runway.

</details>

## References

- L. M. Milne-Thomson, *Theoretical Hydrodynamics*, 5th ed., Macmillan, 1968.
- J. Katz, A. Plotkin, *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press, 2001.
- G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
- D. J. Acheson, *Elementary Fluid Dynamics*, Oxford University Press, 1990.
