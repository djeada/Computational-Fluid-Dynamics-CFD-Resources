# Introduction to the Lattice Boltzmann Method

Most flow solvers start from the Navier–Stokes equations and replace derivatives by differences. The **lattice Boltzmann method** (LBM) does something that looks like a game. Every node of a square grid holds nine numbers. In each time step the numbers at a node are mixed a little, and then each one moves to a neighbouring node. There is no pressure equation, no velocity gradient, and nowhere in the rule does the word viscosity appear. Yet the sums of these numbers behave like a viscous fluid.

![Velocity profiles in a channel started from rest, computed by moving and mixing populations, on the exact curves](../../../scripts/algorithms/lbm_poiseuille_validation/lbm_channel_startup.png)

Here such a rule was applied to a channel only 16 nodes wide, with the fluid at rest at the start and pushed by a constant force. The dots are sums over the nine numbers. The curves are the exact solution of the Navier–Stokes equations. They differ by at most 0.2% of the final centreline speed.

This note explains why this works, which equations are really being solved, and when the method is a good choice.

## Nine Numbers at a Node

The numbers are called **populations**. Population $f_i$ is the mass at the node that travels with velocity $\mathbf{c}_i$. In two dimensions the usual set, called D2Q9, has one population at rest, four that move to the nearest neighbours in one time step, and four that move to the diagonal neighbours. Number them as in this figure:

![The nine velocities of D2Q9, the nineteen of D3Q19, and the streaming and bounce-back steps](../../../scripts/plots/lattice_velocity_sets/lattice_velocity_sets.png)

Lengths are measured in grid spacings and times in time steps, so the velocities are simply $(1, 0)$, $(1, 1)$ and so on. Adding the populations gives the density, and adding them with their velocities gives the momentum:

```math
\rho = \sum_i f_i,
\qquad \rho\mathbf{u} = \sum_i \mathbf{c}_i f_i
```

**Example.** A node holds $f = (0.40, 0.12, 0.10, 0.08, 0.10, 0.03, 0.02, 0.02, 0.03)$. The sum is $\rho = 0.90$. Populations 1, 5 and 8 move right, and 3, 6 and 7 move left, so

$$
\rho u_x = (0.12 + 0.03 + 0.03) - (0.08 + 0.02 + 0.02) = 0.06
$$

and $u_x = 0.06/0.90 = 0.067$. The vertical momentum cancels.

**Mixing.** For every density and velocity there is a preferred way to divide the mass over the nine directions, the equilibrium $f_i^{\mathrm{eq}}(\rho, \mathbf{u})$. For this node it is $(0.3973, 0.1213, 0.0993, 0.0813, 0.0993, 0.0303, 0.0203, 0.0203, 0.0303)$. The collision step moves every population a fraction $1/\tau$ of the way towards it. With the *relaxation time* $\tau = 0.8$ the fraction is $1.25$, a slight overshoot: population 0 goes from $0.4000$ to $0.3967$ and population 1 from $0.1200$ to $0.1217$. Density and momentum do not change.

**Moving.** Then each population is copied to the node it points at. The two steps together are the **lattice Boltzmann equation**,

```math
f_i(\mathbf{x} + \mathbf{c}_i \Delta t, t + \Delta t) = f_i(\mathbf{x}, t) -
\frac{\Delta t}{\tau}\left[f_i(\mathbf{x}, t) - f_i^{\mathrm{eq}}(\rho,
\mathbf{u})\right]
```

That is the whole method, apart from walls. [The algorithm note](lattice_boltzmann_algorithm.md) works through complete steps by hand.

## Why It Gives a Fluid

The populations are a caricature of a gas. A real gas is a swarm of molecules that fly freely, collide, and by colliding forget where they came from. Mass and momentum survive the collisions; the details of the individual velocities do not. Whatever the molecules are like, conservation of mass and momentum plus this loss of memory lead to the equations of a viscous fluid. A lattice gas with only nine velocities has the same two ingredients.

Viscosity is what is left of the free flight. A population that has just arrived carries the momentum of the node it left. If the neighbouring layer moves faster, the arriving population brings extra momentum with it. This exchange between layers is friction. The more slowly the mixing erases the memory, the larger the friction. In the lattice the result is

$$
\nu = c_s^2\left(\tau - \frac{\Delta t}{2}\right),
\qquad c_s = \frac{1}{\sqrt{3}} \frac{\Delta x}{\Delta t}
$$

so the user chooses the viscosity through $\tau$. For the node above, $\nu = (0.8 - 0.5)/3 = 0.1$ in lattice units. The next notes derive this formula.

### When Is a Gas a Fluid?

The argument needs many collisions within the size of the flow. The mean distance between collisions is the **mean free path**. For hard spheres of diameter $d$ at pressure $p$ and temperature $T$,

```math
\lambda = \frac{k_B T}{\sqrt{2}\,\pi d^2 p}
```

Nitrogen ($d = 0.37\ \text{nm}$) at $293\ \text{K}$ and one atmosphere has $\lambda = 66\ \text{nm}$. Its molecules fly at a mean speed of $471\ \text{m/s}$, so a collision happens every $1.4\times10^{-10}\ \text{s}$. The ratio of the mean free path to the size $L$ of the flow is the **Knudsen number**

$$
\mathrm{Kn} = \frac{\lambda}{L}
$$

![Knudsen number against the size of the flow at three pressures, with the ranges of the usual descriptions](../../../scripts/algorithms/kinetic_gas_relaxation/knudsen_numbers.png)

Below $\mathrm{Kn} \approx 0.01$ the Navier–Stokes equations with no-slip walls hold. Up to about $0.1$ they can be saved by letting the gas slip along the walls. Beyond that the gas needs the Boltzmann equation, and above about 10 its molecules hit the walls more often than each other. The limits are conventions, not sharp edges. Air in a 5 mm pipe has $\mathrm{Kn} = 1.3\times10^{-5}$; in a 1 µm channel it is $0.066$; under the head of a hard disk, a few nanometres above the platter, it exceeds 10.

The standard LBM borrows the language of molecules but works only at the small-Kn end. Its nine velocities are chosen to give the Navier–Stokes equations and nothing more. This has a pleasant consequence: it can simulate water just as well as air, although water is not a dilute gas at all. It also has a sober one: it is not a tool for rarefied gases.

## What Is Actually Solved

The sums over the populations obey, up to small errors,

$$
\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho \mathbf{u}) = 0,
\qquad \frac{\partial (\rho \mathbf{u})}{\partial t} + \nabla \cdot
(\rho \mathbf{u}\mathbf{u}) = -\nabla p + \nabla \cdot
\left[\rho\nu\left(\nabla\mathbf{u} + (\nabla\mathbf{u})^T\right)\right] + \mathbf{F}
$$

$$
p = c_s^2 \rho
$$

where $\mathbf{F}$ is a body force. The last equation is the important difference from an incompressible solver. Pressure is not an unknown that must be found from a global [Poisson equation](../fvm/pressure_velocity_coupling.md). It is the density in other units. The fluid is slightly compressible, and pressure travels through it as sound with speed $c_s$.

An incompressible flow is approached when the fluid moves much more slowly than sound. The pressure differences in a flow are of order $\rho U^2$, so the density varies by

$$
\frac{\delta\rho}{\rho} \sim \frac{U^2}{c_s^2} = \mathrm{Ma}^2
$$

At $U = 0.1$ lattice spacings per step the Mach number is $0.1\sqrt3 = 0.17$ and the density varies by about 3%. The lattice Mach number has nothing to do with the Mach number of the real flow. It is an accuracy setting, like a time step.

There are four sources of error, treated in the later notes:

- the grid, with an error proportional to $\Delta x^2$;
- compressibility, proportional to $\mathrm{Ma}^2$;
- the limited set of velocities, which disturbs the viscous stress by a term of order $\mathrm{Ma}^3$;
- the walls, which are second-order accurate when they run along the lattice and only first-order accurate when a curved surface becomes a staircase.

## What You Gain and What You Pay

The collision needs only the numbers at one node, and the streaming only copies numbers to neighbours. Nothing global has to be solved. Such a program is short, and it divides well over many processors or the cores of a graphics card. An obstacle is a set of nodes marked as solid, so a complicated shape such as a porous rock takes no more meshing than a cylinder:

![Speed and vorticity in the wake of a cylinder computed with the lattice Boltzmann method](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/lattice_boltzmann_cylinder_flow.png)

The price is a rigid link between space and time. Populations must land exactly on nodes, so the grid is uniform and the time step is fixed by the grid spacing and the chosen lattice velocity.

A thin boundary layer shows what this costs. In [the boundary-layer note](../../fluid_mechanics/viscous_flow/boundary_layers.md), air at $30\ \text{m/s}$ over a car needs a first point $12\ \mu\text{m}$ from the wall, inside a layer $20\ \text{mm}$ thick. A finite-volume mesh does it with about 32 flat cells stacked across the layer. A uniform lattice needs $20\ \text{mm}/12\ \mu\text{m} \approx 1700$ nodes across the layer, and the same spacing along the wall.

|  | Lattice Boltzmann | Incompressible finite volumes |
| --- | --- | --- |
| Pressure | read off the density | global linear solve in every step |
| Time step | tied to the grid; steady flows take thousands of steps | free; steady solutions can be sought directly |
| Grid | uniform squares or cubes, refined only in blocks | any shape, stretched along walls |
| Geometry | solid nodes, staircase unless corrected | body-fitted mesh that has to be made |
| Memory per point | 9 numbers in 2D, 19 or 27 in 3D | a few fields, plus matrices |
| Parallel work | nearest neighbours only | the pressure solve couples everything |

The method is therefore at its best for unsteady flow at low speed through complicated or moving geometry: porous media, suspensions, drops and bubbles, blood vessels. It is a poor choice for steady flow over smooth bodies at high Reynolds number, and for supersonic flow. The standard version also carries no temperature.

## Related Scripts

- [LBM Poiseuille Validation](../../../scripts/algorithms/lbm_poiseuille_validation/): computes the start-up and the steady flow in a channel and compares both with exact solutions.
- [Lattice Velocity Sets](../../../scripts/plots/lattice_velocity_sets/): draws the velocity sets, one streaming step and the reflection at a wall.
- [Kinetic Gas Relaxation](../../../scripts/algorithms/kinetic_gas_relaxation/): computes the Knudsen chart and the kinetic theory used in the next two notes.
- [Lattice Boltzmann Cylinder Flow Simulation](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/): animates the flow past a circular cylinder.

## Exercises

**Exercise 1.** A node holds $f = (0.44, 0.10, 0.12, 0.12, 0.10, 0.03, 0.03, 0.03, 0.03)$. Find $\rho$ and $\mathbf{u}$. In which direction does the fluid move?

<details>
<summary>Answer</summary>

The populations add up to $\rho = 1.00$. Horizontally, $`\rho u_x = (0.10 + 0.03 + 0.03) - (0.12 + 0.03 + 0.03) = -0.02`$. Vertically, directions 2, 5 and 6 point up and 4, 7 and 8 down: $`\rho u_y = (0.12 + 0.03 + 0.03) - (0.10 + 0.03 + 0.03) = 0.02`$. The fluid moves up and to the left at 45 degrees, with speed $0.028$.

</details>

**Exercise 2.** For argon (molar mass 39.948 g/mol) at $T = 293.15$ K, compute the mean thermal speed $\bar{v} = \sqrt{8 k_B T/(\pi m)}$. Taking a hard-sphere diameter $d = 0.36$ nm and $p = 101325$ Pa, compute the mean free path $\lambda$ and the mean collision time $\lambda/\bar{v}$.

<details>
<summary>Answer</summary>

The molecular mass is $m = 39.948 \times 1.6605 \times 10^{-27} \approx 6.63 \times 10^{-26}$ kg.

- $\bar{v} = \sqrt{8 \times 1.380649 \times 10^{-23} \times 293.15 / (\pi \times 6.63 \times 10^{-26})} \approx 394$ m/s.
- $`\lambda = k_B T/(\sqrt{2}\,\pi d^2 p) \approx 6.9 \times 10^{-8}`$ m, about 69 nm.
- Collision time $\approx 6.9 \times 10^{-8} / 394 \approx 1.8 \times 10^{-10}$ s.

Both are many orders of magnitude below engineering length and time scales.

</details>

**Exercise 3.** Argon at atmospheric pressure flows through a microchannel of height 50 µm. Using $\lambda$ from Exercise 2, compute the Knudsen number and decide whether the continuum description applies.

<details>
<summary>Answer</summary>

$\mathrm{Kn} = 6.9 \times 10^{-8} / 5 \times 10^{-5} \approx 1.4 \times 10^{-3}$. This is below 0.01, so the Navier–Stokes equations with no-slip walls apply. A standard LBM is also appropriate, because it is built to recover the Navier–Stokes equations in this small-Kn limit.

</details>

**Exercise 4.** Writing the viscosity as $\nu = c_s\lambda_{\mathrm{eff}}$ defines an effective mean free path. Show that the corresponding Knudsen number is $\mathrm{Ma}/\mathrm{Re}$, and evaluate it for the cylinder script, which has $U = 0.06$, $D = 60$ and $\nu = 0.00514$ in lattice units.

<details>
<summary>Answer</summary>

$`\mathrm{Kn} = \lambda_{\mathrm{eff}}/D = \nu/(c_s D) = \frac{U}{c_s}\cdot\frac{\nu}{UD} = \mathrm{Ma}/\mathrm{Re}`$. For the script $\mathrm{Ma} = 0.06\sqrt3 = 0.104$ and $`\mathrm{Re} = 0.06\times60/0.00514 = 700`$, so $`\mathrm{Kn} = 1.5\times10^{-4}`$. The effective mean free path is $0.0089$ lattice spacings. It is a numerical quantity set by $\tau$, and it is far smaller than the spacing itself. That is allowed because the scheme needs to be accurate only for the sums, not for the flight of the populations.

</details>

**Exercise 5.** A pressure-based solver finds $p$ from $`\nabla^2 p = -\rho\,\partial_i u_j\,\partial_j u_i`$ (sum over $i$ and $j$). Derive this from the incompressible momentum equation, and check it for a fluid rotating like a solid body, $\mathbf{u} = (-\Omega y, \Omega x)$, where $p = p_0 + \rho\Omega^2(x^2 + y^2)/2$.

<details>
<summary>Answer</summary>

Take the divergence of $`\partial_t\mathbf{u} + (\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p/\rho + \nu\nabla^2\mathbf{u}`$. Since $\nabla\cdot\mathbf{u} = 0$ at all times, the first and the last term vanish. In the convective term

```math
\partial_i\left(u_j\,\partial_j u_i\right) = \partial_i u_j\,\partial_j u_i + u_j\,\partial_j\left(\partial_i u_i\right) = \partial_i u_j\,\partial_j u_i
```

which gives the equation. For the rotation the only non-zero gradients are $`\partial_y u_x = -\Omega`$ and $`\partial_x u_y = \Omega`$, so the right-hand side is $`-\rho\cdot2\cdot(-\Omega^2) = 2\rho\Omega^2`$. Directly, $`\nabla^2\left[\rho\Omega^2(x^2 + y^2)/2\right] = 2\rho\Omega^2`$. LBM never solves this equation. Sound waves establish the pressure instead.

</details>

## References

- T. Krüger, H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva and E. M. Viggen, *The Lattice Boltzmann Method: Principles and Practice*, Springer, 2017.
- S. Succi, *The Lattice Boltzmann Equation for Fluid Dynamics and Beyond*, Oxford University Press, 2001.
- S. Succi, *The Lattice Boltzmann Equation: For Complex States of Flowing Matter*, Oxford University Press, 2018.
- S. Chen and G. D. Doolen, "Lattice Boltzmann method for fluid flows", *Annual Review of Fluid Mechanics* 30, 329–364, 1998.
- G. A. Bird, *Molecular Gas Dynamics and the Direct Simulation of Gas Flows*, Oxford University Press, 1994.
- J. H. Ferziger, M. Perić and R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
