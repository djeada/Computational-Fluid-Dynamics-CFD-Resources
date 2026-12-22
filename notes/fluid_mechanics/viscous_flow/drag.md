# Understanding Drag

A thin round wire and a wing section ten times as thick can have the same drag. The wire is a small obstacle but leaves a broad, churning wake; the wing is a large one but lets the air close smoothly behind it. Drag is decided less by how a body meets the flow than by how the flow leaves it.

This note explains where the resistance of a moving body comes from, how it is measured by a single number, why that number depends on size and speed, and what can be done about it.

## Two Ways to Hold a Body Back

A fluid can touch a body in only two ways. It presses at right angles to the surface, and it rubs along it. Adding up the components of both that point downstream, with $\theta$ the angle between the outward normal and the upstream direction, gives the drag

```math
D = \int_S (p - p_\infty)\cos\theta\, dS + \int_S \tau_w\sin\theta\, dS
```

The first part is **pressure drag**, or form drag. A theory without friction makes it exactly zero ([d'Alembert's paradox](../inviscid_flow/potential_flow.md)), because the pressure recovers fully at the back. In a real flow the [boundary layer](./boundary_layers.md) separates somewhere, the pressure behind that point stays low, and the body is sucked backward. The second part is **friction drag**. It comes from the velocity gradient at the wall and exists even on a perfectly smooth plate.

A plate parallel to the stream has friction only. The same plate held across the stream has pressure drag only, and about a hundred times as much. All other bodies lie between.

A wing has a third contribution. It pushes air down to stay up, and the air at its tips curls into vortices that carry away energy. This **induced drag** is also felt as pressure. Its coefficient is $C_L^2/(\pi eA_R)$, with $C_L$ the lift coefficient, $A_R$ the ratio of span to mean chord and $e$ a factor slightly below one. Ships have a fourth: they make [waves](../../../scripts/plots/froude_number/).

## The Drag Coefficient

What does the drag of a body depend on? On its size $D_0$, its speed $V$ and the fluid's density $\rho$ and viscosity $\mu$. Five quantities (with the force), three units: two dimensionless numbers are left. The customary choice is

```math
D = C_d\,\tfrac12\rho V^2A,
\qquad C_d = C_d(Re),
\qquad Re = \frac{\rho VD_0}{\mu}
```

Here $A$ is a reference area, normally the frontal area. (For wings it is the area seen from above. A coefficient without its area means nothing.) The factor $\frac12\rho V^2$ is the pressure of the fluid brought to rest, so $C_d$ says how the average suction and pressure on the body compare with that. For blunt bodies it is of order one:

| Body | $C_d$, on frontal area |
| --- | --: |
| flat disc across the flow | $1.2$ |
| long cylinder across the flow, below the drag crisis | $1.2$ |
| cube, face on | $1.05$ |
| smooth sphere, below the drag crisis | $0.4$ to $0.5$ |
| passenger car | $0.25$ to $0.35$ |
| streamlined strut | $0.05$ to $0.1$ |

**Example.** A car with $C_d = 0.30$ and $A = 2.2\ \text{m}^2$ drives at $30\ \text{m/s}$ ($108\ \text{km/h}$) in air of $1.225\ \text{kg/m}^3$. The dynamic pressure is $\frac12 \times 1.225 \times 900 = 551\ \text{Pa}$, and

$$
D = 0.30 \times 551 \times 2.2 = 364\ \text{N},
\qquad P = DV = 10.9\ \text{kW}
$$

That is a pull equal to the weight of $37\ \text{kg}$. At $40\ \text{m/s}$ the force is $647\ \text{N}$ and the power $25.9\ \text{kW}$. A third more speed needs $2.4$ times the power, because power goes with $V^3$. Over a given distance the energy goes with the force, so it rises by $`78\%`$.

## The Sphere: One Body, Three Kinds of Flow

For the car we treated $C_d$ as a constant. The sphere shows how far one can trust that.

![Drag coefficient of a smooth sphere against Reynolds number, with Stokes's law and the drag crisis](../../../scripts/plots/sphere_drag_and_streamlining/drag_sphere.png)

The curve is a correlation fitted to measurements by Morrison, good up to $Re = 10^6$. Read it from left to right.

**Creeping flow**, $Re < 1$. Inertia plays no part, and Stokes found the exact solution of the remaining equations in 1851:

```math
D = 3\pi\mu D_0V
\qquad\Longrightarrow
\qquad C_d = \frac{3\pi\mu D_0V}{\frac12\rho V^2\,\pi D_0^2/4} = \frac{24}{Re}
```

A third of this force is pressure and two thirds friction. It is proportional to the speed, not to its square, and the density does not appear. The huge values of $C_d$ on the left are an artefact of dividing by $\rho V^2$, which means little here.

**The plateau**, $10^3 < Re < 2\times10^5$. The flow separates near the widest point and leaves a wake as broad as the sphere. The pressure in it does not care about viscosity, so $C_d$ hardly changes. Here $D \propto V^2$ is a good rule.

**The drag crisis**, near $Re = 3\times10^5$. The boundary layer turns turbulent before it separates. Mixing keeps it supplied with momentum, it stays attached farther around the back, and the wake shrinks. The coefficient falls by a factor of four to five. In that range a sphere can have *less* drag at higher speed.

Rough surfaces trigger the change earlier. A golf ball of $43\ \text{mm}$ leaves the tee at $70\ \text{m/s}$ with $Re = 2\times10^5$. Smooth, it would still be on the plateau with $C_d$ about $0.4$ to $0.5$. With dimples it is already past its crisis, at about $0.25$, and flies nearly twice as far.

### Air Against Water

A ball of $100\ \text{mm}$ moves through air at $15\ \text{m/s}$. Then $Re = 15 \times 0.1/(1.5\times10^{-5}) = 10^5$, the curve gives $C_d = 0.42$, and with $A = 0.00785\ \text{m}^2$

$$
D = 0.425 \times \tfrac12 \times 1.225 \times 15^2 \times 0.00785 = 0.46\ \text{N}
$$

Now pull it through water at $5\ \text{m/s}$. It is tempting to keep $C_d$ and just change the density, which would give $42\ \text{N}$. But water has a much smaller kinematic viscosity, $10^{-6}\ \text{m}^2/\text{s}$, so $Re = 5\times10^5$. That is beyond the crisis, where the curve gives $C_d = 0.088$ and

$$
D = 0.088 \times \tfrac12 \times 998 \times 5^2 \times 0.00785 = 8.6\ \text{N}
$$

The shortcut was wrong by a factor of five. Always find $Re$ first, then $C_d$. Close to the crisis even that is uncertain, because small roughness or a gusty stream moves it.

## Falling at Constant Speed

A falling body accelerates until its drag equals its weight less its buoyancy. For a sphere of density $\rho_p$,

```math
C_d\,\tfrac12\rho v_t^2\, \frac{\pi D_0^2}{4} = (\rho_p - \rho)g\, \frac{\pi D_0^3}{6}
```

With $C_d = 24/Re$ this can be solved directly:

```math
v_t = \frac{(\rho_p - \rho)\,g\,D_0^2}{18\mu}
```

A cloud droplet of $50\ \mu\text{m}$ in air ($\rho = 1.2\ \text{kg/m}^3$, $\mu = 1.81\times10^{-5}\ \text{Pa s}$) falls at $996.8 \times 9.81 \times (5\times10^{-5})^2/(18 \times 1.81\times10^{-5}) = 0.075\ \text{m/s}$. Its Reynolds number is $0.25$, so Stokes's law was allowed. A cloud stays up because the slightest updraught is faster than that.

![Falling speed of water drops in air from Stokes's law and from the full drag curve](../../../scripts/plots/sphere_drag_and_streamlining/drag_falling_drops.png)

Beyond $0.1\ \text{mm}$ the two curves part. For a raindrop of $1\ \text{mm}$ Stokes would give $30\ \text{m/s}$; the full curve gives $4.0\ \text{m/s}$, close to what is measured. On the right the slope drops from $2$ to about $\frac12$, the sign of a constant $C_d$. Drops above two millimetres flatten as they fall and are slower than the calculation for a sphere.

## Reducing Drag

For a blunt body nearly all the drag is in the wake, so the thing to do is to close it: a long, gently tapered tail in which the pressure rises slowly enough for the boundary layer to follow. The tail adds surface and therefore friction. There must be a best length. Hoerner's formula for streamlined sections of thickness $t$ and length $c$ puts numbers on it. With $C_f$ the friction coefficient of a flat plate,

$$
C_d = 2C_f\left[\frac{c}{t} + 2 + 60\left(\frac{t}{c}\right)^3\right]
\qquad \text{on the frontal area}
$$

The first two terms are friction, on two sides and with the air slightly speeded up, the last is pressure drag.

![Friction, pressure and total drag of a streamlined section against its relative thickness](../../../scripts/plots/sphere_drag_and_streamlining/drag_streamlining.png)

Setting the derivative to zero gives $t/c = (1/180)^{1/4} = 0.27$. For $C_f = 0.004$ the minimum is $C_d = 0.055$. A round rod of the same thickness has $1.2$, more than twenty times as much, which is the wire of the opening paragraph. The minimum is flat, so there is no need to hit it exactly. The formula holds for turbulent boundary layers and up to about $t/c = 0.5$; beyond that the flow separates and the real drag rises much faster.

Cars cannot have such tails. They separate at a sharp rear edge and work on the details: a slight inward taper, a smooth floor, covered wheels. Cyclists cannot be streamlined either, and reduce $C_dA$ by crouching from about $0.4$ to $0.25\ \text{m}^2$. For long bodies such as ships, trains and airliners, friction is a large part of the total, and there it pays to keep the boundary layer laminar or the surface clean.

### When a Constant Coefficient Is Not Enough

$C_d$ is safe to treat as constant for a body with sharp edges, where the separation point is fixed, once $Re$ exceeds about $10^4$. It is not safe near the drag crisis, for creeping flow, or for anything mainly slowed by friction. Above Mach $0.7$ or so shock waves appear and $C_d$ rises steeply. Close to the ground, to a wall or behind another vehicle, the value measured in free air does not apply. And during acceleration a body must also set the surrounding fluid in motion, an extra inertia called [added mass](../specialized_topics/fluid_structure_interaction.md).

## Related Scripts

- [Drag of a Sphere, Falling Drops and Streamlining](../../../scripts/plots/sphere_drag_and_streamlining/): Plots the drag coefficient of a sphere from a published correlation, the falling speed of water drops that follows from it, and the thickness at which a streamlined body has the least drag.
- [Blasius and Falkner–Skan Boundary Layers](../../../scripts/algorithms/blasius_falkner_skan/): Solves the laminar boundary-layer equations by similarity: the flat plate (Blasius) and outer flows with a pressure gradient (Falkner–Skan), up to the point of separation.
- [Turbulent Boundary Layer Velocity Profile](../../../scripts/plots/boundary_layer_velocity_profile/): plots the one-seventh power-law velocity profile of a turbulent boundary layer in normalised form, $u/U_\infty$ against $y/\delta$.
- [Drag Coefficient Prediction](../../../scripts/plots/drag_coefficient_prediction/): compares two synthetic drag-coefficient surrogates with held-out CFD values in a parity plot and an error plot, and shows that a high $R^2$ can hide errors of ten drag counts.
- [Flow Separation in a Boundary Layer](../../../scripts/plots/flow_separation_boundary_layer/): draws a schematic of boundary-layer separation: an attached layer that thickens downstream, a separation point, and a recirculation region under the separated shear layer.
- [Laminar vs. Turbulent Boundary Layer Profiles](../../../scripts/plots/laminar_vs_turbulent_boundary_layer/): plots normalised laminar and turbulent boundary-layer velocity profiles on the same axes to show how much fuller the turbulent profile is.
- [Ship Hull in Water](../../../scripts/plots/ship_hull_in_water/): draws a side view of a ship hull and the waves it makes at three Froude numbers $Fr = U/\sqrt{gL}$.
- [Eulerian Cylinder Flow](../../../scripts/simulations/eulerian_cylinder_flow/): simulates 2D incompressible, inviscid flow past a circular cylinder on a fixed Eulerian grid and animates a dye tracer with Matplotlib.

## Exercises

**Exercise 1.** A skydiver of 80 kg falls belly-down with $C_dA = 0.7$ m² in air of 1.225 kg/m³. Find the terminal velocity. After opening a parachute of 8 m diameter with $C_d = 1.3$, how fast does she land?

<details>
<summary>Answer</summary>

$v_t = \sqrt{2mg/(\rho C_dA)} = \sqrt{2 \times 80 \times 9.81/(1.225 \times 0.7)} = 42.8$ m/s. The parachute has $C_dA = 1.3 \times 50.3 = 65.3$ m², so $v_t = 4.43$ m/s, the speed of a jump from 1.0 m.

</details>

**Exercise 2.** A cyclist with $C_dA = 0.32$ m² rides at 10 m/s. Find the power needed against the air ($\rho = 1.225$ kg/m³) in still air and against a headwind of 5 m/s at the same road speed.

<details>
<summary>Answer</summary>

Still air: $D = 0.32 \times 61.25 = 19.6$ N and $P = 196$ W. With the headwind the air speed is 15 m/s and $D = 44.1$ N, but the bicycle still moves at 10 m/s over the road: $P = 441$ W. The force depends on the speed through the air, the power on force times speed over the ground.

</details>

**Exercise 3.** A steel ball ($\rho_p = 7850$ kg/m³) of 2 mm falls through glycerine ($\rho = 1260$ kg/m³) at 1.4 cm/s in steady motion. Find the viscosity and check the assumption you made.

<details>
<summary>Answer</summary>

Stokes: $\mu = (\rho_p - \rho)gD_0^2/(18v_t) = 6590 \times 9.81 \times 4\times10^{-6}/(18 \times 0.014) = 1.03$ Pa s. Then $Re = 1260 \times 0.014 \times 0.002/1.03 = 0.034$, far below 1, so Stokes's law holds. This is a common way to measure viscosity. The container must be much wider than the ball.

</details>

**Exercise 4.** A model car at scale 1:4 is tested in a wind tunnel. The real car drives at 30 m/s. What tunnel speed gives the same Reynolds number, and why is this not done? What is done instead?

<details>
<summary>Answer</summary>

$4 \times 30 = 120$ m/s, which is Mach 0.35 and, over the roof of the model, considerably more. Compressibility would spoil the comparison. Tests are run at lower $Re$ instead, above the value at which $C_d$ stops changing, and with trip strips that make the boundary layer turbulent as on the full-size car.

</details>

## References

- S. F. Hoerner, *Fluid-Dynamic Drag*, published by the author, 1965.
- F. M. White, *Fluid Mechanics*, 8th ed., McGraw-Hill Education, 2016.
- F. A. Morrison, "Data Correlation for Drag Coefficient for Sphere", Michigan Technological University, 2013.
- R. Clift, J. R. Grace, M. E. Weber, *Bubbles, Drops, and Particles*, Academic Press, 1978.
- H. Schlichting, K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017.
