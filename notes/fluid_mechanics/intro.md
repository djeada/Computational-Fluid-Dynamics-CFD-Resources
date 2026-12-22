# Introduction to Fluid Mechanics

A cubic centimetre of the air in front of you holds about $2.5\times10^{19}$ molecules. Each flies at several hundred metres per second and hits another several billion times a second. Nobody could follow them all. Yet the wind on your face, the lift of a wing and the pressure in a pipe can be calculated, often to within a few percent, from equations that never mention a molecule.

Fluid mechanics rests on this simplification. It replaces the crowd by a smooth substance that has a density, a pressure and a velocity at every point. This note explains what makes a substance a fluid, why the simplification works and when it stops working, and which laws the smooth substance obeys. The other notes in this section take it from there.

## What Makes Something a Fluid?

Push sideways on the top of a rubber block that is glued to a table. It leans over by some angle and stops. The rubber pushes back harder the further it is deformed, until the two forces balance. When you let go, it springs back.

Now put a layer of honey between the table and a flat plate, and push the plate sideways with the same steady force. The honey does not lean over and stop. The plate keeps moving for as long as you push, and stays where it is when you let go.

![A solid under a steady shear stress takes a fixed angle and springs back; a fluid keeps deforming at a fixed rate](../../scripts/plots/microscopic_view/solid_fluid_shear.png)

This is the definition. A force along a surface, divided by the area, is called a **shear stress**, written $\tau$. A solid answers a shear stress with a certain *deformation*. A **fluid** answers it with a certain *rate* of deformation, however small the stress is. Compare the two curves in the shaded part of the figure: one is level, the other climbs steadily.

Two consequences follow. A fluid at rest can carry no shear stress at all, because if it did it would be moving. The only force it exerts on a surface is then a push at right angles to it, the **pressure**. And the property that matters for a moving fluid is how much stress a given rate of deformation costs. That is its [viscosity](./fluid_properties/viscosity.md).

Liquids and gases both fit the definition. They differ in how close their molecules sit. In a liquid the molecules touch, so it has a definite volume and a surface. In a gas they are about ten diameters apart, so it fills any container and is easy to compress. The equations of motion are the same for both.

## From Molecules to a Continuum

![Left, molecules with random individual velocities; right, the smooth average velocity field](../../scripts/plots/microscopic_view/microscopic_view.png)

The two panels show the same flow. On the left each dot has its own velocity, mostly random and three times as large as the flow itself. On the right the random parts have been averaged away, and only the common motion is left.

What does it mean, then, to speak of the density *at a point*? Draw a small box around the point, count the molecules in it, multiply by the mass of one, and divide by the volume. The answer depends on the size of the box, and the interesting question is how.

Air at atmospheric pressure and 20 °C behaves as an ideal gas, so the number of molecules per cubic metre is

$$
n = \frac{p}{k_B T} = \frac{101325}{1.381\times10^{-23} \times 293.15} = 2.50\times10^{25}\ \text{m}^{-3}
$$

where $k_B$ is Boltzmann's constant. A box of side $L$ holds $N = nL^3$ of them on average. The molecules wander in and out independently, so the actual count scatters about $N$ by roughly $\sqrt{N}$, as any count of independent events does. The relative scatter is $1/\sqrt{N}$.

| side of the box | molecules inside | relative scatter |
| --- | --: | --: |
| $10\ \text{nm}$ | $25$ | $`20\%`$ |
| $100\ \text{nm}$ | $2.5\times10^4$ | $`0.6\%`$ |
| $1\ \mu\text{m}$ | $2.5\times10^7$ | $`0.02\%`$ |

![Density measured in boxes of growing size: scatter below a tenth of a micrometre, a flat plateau, then a drift at the scale of the flow](../../scripts/plots/microscopic_view/density_averaging.png)

The figure repeats the count for boxes from three nanometres to a centimetre, in air whose density varies over a distance of one millimetre. On the left the box is too small, and the result is noise. On the right it is as large as the flow, and it averages over real differences. In between lies a plateau about three decades wide, on which the answer does not depend on the box. That plateau is what we mean by the density at a point. Velocity, temperature and pressure are defined in the same way.

Treating these averages as smooth functions of position and time is the **continuum hypothesis**. Everything in the notes that follows depends on it.

### Where the Hypothesis Fails

The averages also have to be *local*: a molecule should collide many times before it travels far enough to notice that the flow has changed. The distance between collisions is the **mean free path**. For molecules that behave like hard spheres of diameter $d$ it is

```math
\lambda = \frac{1}{\sqrt{2}\, \pi d^2 n}
```

With $d = 3.7\times10^{-10}\ \text{m}$ for air this gives $\lambda = 66\ \text{nm}$. The ratio of $\lambda$ to the size $L$ of the flow is the **Knudsen number**, $Kn = \lambda/L$.

| $Kn$ | regime |
| --- | --- |
| below $0.01$ | continuum, the usual equations and no slip at walls |
| $0.01$ to $0.1$ | the usual equations, but the gas slips along walls |
| $0.1$ to $10$ | transition, needs the [Boltzmann equation](../numerical/lattice_boltzmann/boltzmann_equation.md) |
| above $10$ | molecules hit walls far more often than each other |

For air flowing round a four-metre car $Kn = 1.6\times10^{-8}$, and there is nothing to worry about. In a channel one micrometre wide in a silicon chip, $Kn = 0.066$, and the gas slips measurably at the walls. The same happens when the gas is thin. At an altitude of 100 km the pressure is about $0.032\ \text{Pa}$ and the temperature $195\ \text{K}$. The mean free path is then $14\ \text{cm}$, and for a five-metre spacecraft $Kn = 0.03$.

## The Laws

A continuum obeys the same mechanics as everything else. It only takes some care to state the laws for something that has no separate parts. The device is the **fluid parcel**: a piece of fluid small enough to have one velocity and one pressure, and large enough to hold very many molecules. Any box on the plateau of the figure will do.

### Mass Is Conserved

Fluid that flows into a fixed region and does not flow out again must pile up there. For each unit of volume this reads

$$
\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho \vec{v}) = 0
$$

where $\rho$ is the density, $\vec{v}$ the velocity, and the divergence $\nabla\cdot(\rho\vec v)$ is the net outflow of mass. If the density of each parcel stays constant, this reduces to $\nabla\cdot\vec{v} = 0$: as much volume flows in as out. The derivation is in the note on the [continuity equation](./governing_equations/continuity.md).

### Force Equals Mass Times Acceleration

Take a small box of fluid with sides $\Delta x$, $\Delta y$, $\Delta z$. The pressure pushes on its left face with a force $`p(x)\,\Delta y\Delta z`$ to the right, and on its right face with $`p(x+\Delta x)\,\Delta y\Delta z`$ to the left. The net force in the $x$ direction is

```math
\left[p(x) - p(x + \Delta x)\right] \Delta y \Delta z \approx -
\frac{\partial p}{\partial x}\, \Delta x \Delta y \Delta z
```

Per unit volume that is $-\partial p/\partial x$. Notice what does the pushing. A high pressure by itself moves nothing, because it squeezes the parcel equally from all sides. Only a *difference* in pressure does.

Add the weight and the friction between neighbouring parcels, and Newton's second law per unit volume becomes, for a fluid of constant density and viscosity $\mu$,

$$
\rho \frac{D\vec{v}}{Dt} = -\nabla p + \rho \vec{g} + \mu \nabla^2 \vec{v}
$$

This is the [Navier–Stokes equation](./governing_equations/navier_stokes.md). The derivative $D/Dt$ on the left is taken while moving with the parcel, and the note on [Eulerian and Lagrangian descriptions](./flow_kinematics/eulerian_lagrangian_flows.md) explains it.

**Example.** On a weather map the pressure falls by $5\ \text{hPa}$ over $500\ \text{km}$. How quickly does this start a wind? The gradient is $500/(5\times10^5) = 10^{-3}\ \text{Pa/m}$. With $\rho = 1.2\ \text{kg/m}^3$,

$$
\frac{dv}{dt} = \frac{1}{\rho}\left|
\frac{dp}{dx}\right| = \frac{10^{-3}}{1.2} = 8.3\times10^{-4}\ \text{m/s}^2
$$

After one hour the air moves at $3.0\ \text{m/s}$, a light breeze. The pressure has changed by only half a percent over the whole distance, but it acts on every parcel, all the time. (Over several hours the rotation of the Earth turns the wind until it blows along the lines of equal pressure, and the simple estimate no longer applies.)

If nothing moves, only the pressure and the weight are left. They must cancel, so the pressure grows with depth. That case has a note of its own, [hydrostatics](./fluid_statics/hydrostatics.md).

### Energy Is Conserved

When a gas is compressed strongly or a flow is heated, the temperature is a further unknown. The [energy equation](./governing_equations/energy.md) keeps track of it, and an [equation of state](./governing_equations/equation_of_state.md) such as the ideal-gas law ties pressure, density and temperature together.

## Which Terms Matter?

The full equations are hard to solve, and in most problems they need not be solved in full. Much of the skill in fluid mechanics lies in knowing what can be left out. Four questions settle most of it.

*Does the density change?* In a gas it changes noticeably when the speed exceeds about a third of the speed of sound, a [Mach number](./fluid_properties/pressure_and_compressibility.md) of $0.3$. Below that even air can be treated as incompressible. Whether to do so is a statement about the flow, not about the fluid.

*Does friction matter?* The [Reynolds number](./dimensions.md) $Re = \rho V L/\mu$ compares the inertia of the fluid with viscous friction. When it is small, friction is felt everywhere. When it is large, friction is confined to thin [boundary layers](./viscous_flow/boundary_layers.md), and the rest of the flow can be treated as [inviscid](./inviscid_flow/potential_flow.md).

*Is the flow smooth?* At a low Reynolds number, layers slide over each other in an orderly way, and the flow is **laminar**. At a high one, small disturbances grow, and the flow becomes **turbulent**: irregular, full of eddies, and much better at mixing. Turbulent flows are usually described by [averages](./turbulence/reynolds_decomposition.md).

*Does it change with time?* In a **steady** flow the velocity at each fixed point stays the same, although parcels passing through may speed up and slow down.

For a cyclist at $10\ \text{m/s}$ the answers are quick. The Mach number is $10/343 = 0.03$, so the density is constant. With a body width of about half a metre and $\nu = \mu/\rho = 1.5\times10^{-5}\ \text{m}^2/\text{s}$, the Reynolds number is $10\times0.5/1.5\times10^{-5} = 3.3\times10^5$. Friction acts only close to the surface, and the wake behind the rider is turbulent. On average the flow is steady.

## Where the Subject Came From

Newton proposed in 1687 that the friction between layers is proportional to the rate at which they slide. Daniel Bernoulli connected speed and pressure in 1738, and Euler wrote the equations of frictionless flow in 1757. Navier in 1822 and Stokes in 1845 added friction. The equations have hardly changed since. Reynolds showed in 1883 when the flow in a pipe turns turbulent, and Prandtl explained in 1904 how a small viscosity can have large effects.

The equations are still not solved in general. It is not even known whether smooth solutions always exist in three dimensions. In practice they are solved numerically, and that is the business of [CFD](../numerical/cfd/intro.md).

A good order for reading on is [fluid properties](./fluid_properties/README.md), [statics](./fluid_statics/README.md), [kinematics](./flow_kinematics/README.md), and then the [governing equations](./governing_equations/README.md). The forces that fluids exert on structures are treated separately under [fluid loading](../applied_mechanics/fluid_loading/README.md).

## Related Scripts

- [Microscopic vs. Macroscopic View of a Fluid](../../scripts/plots/microscopic_view/): shows when a crowd of molecules can be treated as a continuous fluid, by counting the molecules of air in boxes of growing size.

## Exercises

**Exercise 1.** Classify each of these as compressible or incompressible and as laminar or turbulent, and give a reason: (a) honey poured from a spoon, (b) the air around an airliner cruising at $Ma \approx 0.8$, (c) water leaving a garden hose of $15\ \text{mm}$ diameter at $2\ \text{m/s}$.

<details>
<summary>Answer</summary>

(a) Incompressible and laminar. Honey is a liquid, and its high viscosity keeps the Reynolds number small.

(b) Compressible and turbulent. The Mach number is well above $0.3$, and the Reynolds number is of order $10^7$ or more.

(c) Incompressible and turbulent. With $\nu = 10^{-6}$ m²/s, $Re = 2 \times 0.015/10^{-6} = 3\times10^4$, far above the value of about $2300$ at which pipe flow stops being laminar.

</details>

**Exercise 2.** A vacuum pipe of diameter $10\ \text{cm}$ contains air at $20$ °C and a pressure of $1\ \text{Pa}$. Can the flow in it be computed with the Navier–Stokes equations?

<details>
<summary>Answer</summary>

The mean free path is proportional to $1/n$, and therefore to $1/p$: $\lambda = 66\ \text{nm} \times 101325/1 = 6.7$ mm. The Knudsen number is $6.7/100 = 0.067$. This is the slip regime. The equations still hold in the interior, but the condition that the gas sticks to the wall has to be replaced by one that allows it to slip.

</details>

**Exercise 3.** How large must a box of air at 1 atm and $20$ °C be for its density to be defined to within $`1\%`$? Compare it with the mean free path.

<details>
<summary>Answer</summary>

A scatter of $1/\sqrt{N} = 0.01$ needs $N = 10^4$ molecules. The side is $L = (N/n)^{1/3} = (10^4/2.50\times10^{25})^{1/3} = 7.4\times10^{-8}$ m, or $74$ nm. This is close to the mean free path of $66$ nm. In air at normal pressure, both conditions for a continuum fail at about the same size.

</details>

**Exercise 4.** A gas has the same density everywhere, and it falls with time as $\rho(t) = \rho_0 e^{-t/\tau}$. Find $\nabla\cdot\vec{v}$ and explain its sign.

<details>
<summary>Answer</summary>

Expand the divergence in the mass equation: $\partial\rho/\partial t + \vec{v}\cdot\nabla\rho + \rho\nabla\cdot\vec{v} = 0$. Since $\nabla\rho = 0$,

```math
\nabla\cdot\vec{v} = -\frac{1}{\rho}\frac{\partial\rho}{\partial t} = \frac{1}{\tau}
```

The divergence is positive, so the gas expands everywhere. The same mass spreads over a growing volume, which is why the density falls.

</details>

## References

- G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
- P. K. Kundu, I. M. Cohen, D. R. Dowling, *Fluid Mechanics*, 6th ed., Academic Press, 2016.
- F. M. White, *Fluid Mechanics*, 8th ed., McGraw-Hill Education, 2016.
- D. J. Acheson, *Elementary Fluid Dynamics*, Oxford University Press, 1990.
