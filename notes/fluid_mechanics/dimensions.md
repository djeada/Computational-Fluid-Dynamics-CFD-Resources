# Dimensional Analysis and Dimensionless Numbers

In 1950 G. I. Taylor published an estimate of the energy of the first atomic bomb, the Trinity test of 1945. All he needed were published photographs that showed how large the fireball was at a few known times, and the fact that both sides of an equation must have the same units.

Units carry more information than they seem to. They reduce the number of quantities an answer can depend on, sometimes to a single one. They tell an engineer how to test a ship with a model of the size of a rowing boat. And they lead to a small set of pure numbers, the Reynolds number first among them, that say which forces matter in a flow and which can be forgotten. This note shows how all of this works.

## Why Units Constrain Physics

Lengths can be measured in metres or feet. Nature does not know which, so no law may depend on the choice. If a formula reads $A = B + C$, then all three terms must change by the same factor when the unit is changed. They must have the same **dimension**. An equation that does not pass this test is wrong, whatever its derivation.

In mechanics three dimensions suffice: mass $M$, length $L$ and time $T$. With heat, temperature $\Theta$ is added. Square brackets mean "the dimension of":

| quantity | dimension |
| --- | --- |
| speed $V$ | $L T^{-1}$ |
| force $F$ | $M L T^{-2}$ |
| pressure $p$, stress $\tau$ | $M L^{-1} T^{-2}$ |
| energy $E$ | $M L^2 T^{-2}$ |
| density $\rho$ | $M L^{-3}$ |
| dynamic viscosity $\mu$ | $M L^{-1} T^{-1}$ |
| kinematic viscosity $\nu = \mu/\rho$ | $L^2 T^{-1}$ |
| surface tension $\sigma$ | $M T^{-2}$ |

Checking a formula takes seconds. Is Bernoulli's $p + \frac12\rho V^2$ allowed? $[\rho V^2] = M L^{-3}\cdot L^2T^{-2} = M L^{-1}T^{-2}$, the dimension of pressure. It is.

### Taylor's Explosion

A strong explosion releases an energy $E$ at one point. The radius $R$ of the blast wave can depend on $E$, on the time $t$, and on the density $\rho$ of the air it has to push away. The pressure of the undisturbed air is tiny in comparison and drops out. Try $R = C E^a\rho^b t^c$, with a pure number $C$. The dimensions must match:

$$
L = \left(M L^2 T^{-2}\right)^a \left(M L^{-3}\right)^b T^c
$$

Mass requires $a + b = 0$, length $2a - 3b = 1$, and time $-2a + c = 0$. The only solution is $a = \frac15$, $b = -\frac15$, $c = \frac25$:

$$
R = C\left(\frac{E t^2}{\rho}\right)^{1/5}
$$

Theory gives a value of $C$ close to one. At $t = 0.025\ \text{s}$ the fireball had a radius of about $140\ \text{m}$. With $\rho = 1.2\ \text{kg/m}^3$,

$$
E \approx
\frac{\rho R^5}{t^2} = \frac{1.2 \times 140^5}{0.025^2} = 1.0\times10^{14}\ \text{J}
$$

which corresponds to about $25$ kilotons of TNT. Modern estimates lie between 20 and 25.

## The Pi Theorem

The explosion was a lucky case, as the units left only one possibility. Usually they leave some freedom, and the **Buckingham Pi theorem** says how much:

> A relation between $n$ quantities whose dimensions contain $k$ independent base dimensions can be written as a relation between $n - k$ independent dimensionless groups.

The reason is simple. With $k$ independent units to choose, we can choose them so that $k$ of the quantities have the value one. Those can no longer influence anything, and $n - k$ numbers are left. (Strictly, $k$ is the rank of the table of exponents. It is smaller than the number of base units if two of them only occur in a fixed combination.)

Now take a real problem: the drag force $F$ on a smooth sphere of diameter $D$, moving with speed $V$ through a fluid of density $\rho$ and viscosity $\mu$. Suppose we wanted to measure it and tried ten values of each of the four variables. That would be ten thousand experiments.

There are five quantities and three dimensions, so there are two groups. To find them, pick three quantities that together contain $M$, $L$ and $T$ but cannot form a pure number among themselves. Here $\rho$, $V$ and $D$ will do. Then combine each remaining quantity with them. For the force,

$$
\left[F \rho^a V^b D^c\right] = M L T^{-2} \cdot \left(M L^{-3}\right)^a
\left(L T^{-1}\right)^b L^c
$$

Mass gives $a = -1$, time gives $b = -2$, and length, $1 - 3a + b + c = 0$, gives $c = -2$. The first group is $F/(\rho V^2D^2)$. The same steps for $\mu$ give $\mu/(\rho V D)$. Hence

$$
\frac{F}{\rho V^2 D^2} = f\left(\frac{\rho V D}{\mu}\right)
$$

The group on the right is the Reynolds number $Re$. The one on the left is, up to a constant, the **drag coefficient**, by convention defined with the frontal area, $C_D = F/(\frac12\rho V^2\cdot\frac{\pi}{4}D^2)$. Instead of a function of four variables there is a function of one, and ten experiments will do.

![Drag of four different spheres against speed, and the same data as drag coefficient against Reynolds number](../../scripts/plots/froude_number/dynamic_similarity.png)

The left panel shows the drag of four spheres in air, water and glycerin. At the same speed the forces differ by factors of up to ten million. The right panel shows the same values in dimensionless form, and they all lie on one curve. (The values come from a standard fit to measurements. The point is that a *single* fit serves for a fog droplet and a marble in glycerin.)

Dimensional analysis does not provide the curve. That takes an experiment, a simulation or a theory. Nor does it tell you which quantities belong on the list. If one is missing, the data will not collapse, and that is a useful sign that something was overlooked.

## Numbers as Ratios of Forces

The groups have a physical meaning, which can be seen by estimating the size of each force on a parcel of fluid. In a flow with speed $V$ and size $L$, velocities change by about $V$ over distances of about $L$. Per unit volume, then:

| effect | expression | size |
| --- | --- | --- |
| inertia | $`\rho\,\vec v\cdot\nabla\vec v`$ | $\rho V^2/L$ |
| viscosity | $\mu\nabla^2\vec v$ | $\mu V/L^2$ |
| gravity | $\rho g$ | $\rho g$ |
| surface tension | pressure $\sigma/L$ over the distance $L$ | $\sigma/L^2$ |
| compression | bulk modulus $\rho a^2$ over the distance $L$ | $\rho a^2/L$ |

Dividing inertia by each of the others gives

$$
Re = \frac{\rho V L}{\mu},
\qquad Fr^2 = \frac{V^2}{gL},
\qquad We = \frac{\rho V^2 L}{\sigma},
\qquad Ma^2 = \frac{V^2}{a^2}
$$

the Reynolds, Froude, Weber and Mach numbers. Their size says what can be left out. With $Re = 10^6$, viscous forces over the scale of the whole flow are a million times weaker than inertia.

![Four ratios of forces against size for water moving at one metre per second](../../scripts/plots/froude_number/size_and_forces.png)

The forces change with size at different rates, so small things live in a different world from large ones. The figure shows this for water moving at $1\ \text{m/s}$. Where a line crosses the dashed level, two forces are equal. Viscosity rules only below a micrometre at this speed, and surface tension beats inertia below $0.07\ \text{mm}$. For objects larger than $10\ \text{cm}$ gravity is stronger than inertia, so waves on the surface matter. Surface tension and gravity balance at $2.7\ \text{mm}$, whatever the speed.

### The Reynolds Number

A low value means that viscosity smooths out every disturbance: a bacterium swims at $Re \sim 10^{-5}$ and stops the moment it stops moving its tail. A high one means that disturbances survive and grow. In a round pipe, with $L$ the diameter and $V$ the mean speed, the flow is normally laminar below $2300$ and turbulent above about $4000$. Along a flat plate, with $L$ the distance from the leading edge, the change comes near $5\times10^5$. Such limits always belong to a particular geometry and a particular choice of $L$. The number for a pipe says nothing about a plate.

A high Reynolds number does not make viscosity unimportant. Near a wall the flow makes its own small scale, the thickness of the [boundary layer](./viscous_flow/boundary_layers.md), and there viscosity always counts.

### The Froude Number

A ship pushes up a wave at its bow, and the wave travels along with it. In deep water, a wave of length $\lambda$ moves at $\sqrt{g\lambda/2\pi}$. Setting this equal to the ship's speed $U$ gives the length of the waves,

$$
\lambda = \frac{2\pi U^2}{g}
\qquad \text{or}
\qquad \frac{\lambda}{L} = 2\pi Fr^2,
\qquad Fr = \frac{U}{\sqrt{gL}}
$$

So the Froude number of a hull of length $L$ tells how many waves fit along it.

![A ten-metre hull with its waves at three speeds](../../scripts/plots/ship_hull_in_water/ship_hull_in_water.png)

At $Fr = 0.25$ there are two and a half. At $Fr = 1/\sqrt{2\pi} = 0.40$ there is exactly one. The hull then sits in a trough of its own making, with a crest at each end. To go faster it would have to climb the bow wave, and the resistance rises steeply. This is called the **hull speed**.

![Froude number against speed for hulls of 5 to 20 metres](../../scripts/plots/froude_number/froude_number.png)

The dots in the second figure mark it for four hulls. It is $4.0\ \text{m/s}$ for ten metres and $5.6\ \text{m/s}$ for twenty. Long ships are fast ships. Light boats escape the limit by rising onto the surface and planing, roughly from $Fr = 1$.

In a river or canal the depth $h$ takes the place of $L$. Shallow-water waves travel at $\sqrt{gh}$. Where $V/\sqrt{gh} > 1$, no wave can move upstream, just as no sound can move upstream in a supersonic flow.

## Similarity: Testing with Models

If two flows have the same shape and the same values of *all* relevant dimensionless numbers, they are the same flow at different scale. All dimensionless results, such as $C_D$, are equal. This is **dynamic similarity**, the basis of testing with models. Forces follow from

$$
F_p = F_m \frac{\rho_p V_p^2 L_p^2}{\rho_m V_m^2 L_m^2}
$$

with $m$ for the model and $p$ for the prototype, the real thing.

**Example.** A ship $100\ \text{m}$ long is to travel at $10\ \text{m/s}$. A model $4\ \text{m}$ long is towed in a tank. How fast?

The waves are right if the Froude numbers agree, so $V/\sqrt{L}$ must be the same:

$$
V_m = 10 \sqrt{\frac{4}{100}} = 2\ \text{m/s},
\qquad Fr = \frac{10}{\sqrt{9.81 \times 100}} = 0.32
$$

If the wave resistance of the model is $20\ \text{N}$, the ship's is larger by $5^2 \times 25^2 = 15625$, which makes $313\ \text{kN}$.

Friction is another matter. The Reynolds number of the ship is $10\times100/10^{-6} = 10^9$, and that of the model $2\times4/10^{-6} = 8\times10^6$, or 125 times less. To match it, the model would have to run at $250\ \text{m/s}$. In water, both numbers cannot be matched at once. William Froude found the way out in the 1870s: measure the total resistance of the model, subtract its friction as calculated for a flat plate, scale up only the rest, and add the friction calculated for the ship.

Wind tunnels have a similar conflict between $Re$ and $Ma$. A small model needs a high speed to match $Re$, but that raises $Ma$ (Exercise 4). The remedies are large tunnels, compressed air, and nitrogen cooled to about $100\ \text{K}$, which is dense and has a low viscosity. When none is available, one relies on the fact that many coefficients hardly change once $Re$ is large enough, and trips the boundary layer with a strip of roughness, so that it is turbulent on the model as it is on the full-size wing.

A simulation has no such limits, because every number can be set at will. There the difficulty moves to the mesh, which must resolve scales that get smaller as $Re$ grows. Dimensionless numbers are still the best way to describe a case. Two codes that solve the same $Re$ and $Ma$ must agree in $C_D$, whatever units they use.

## A Table for Reference

In these definitions $\alpha = k/(\rho c_p)$ is the thermal diffusivity, $k$ the thermal conductivity, $\beta$ the thermal expansion coefficient, and $\mathcal{D}$ the diffusivity of a dissolved substance.

| number | definition | compares | typical use |
| --- | --- | --- | --- |
| Reynolds | $\rho V L/\mu$ | inertia, viscosity | laminar or turbulent |
| Mach | $V/a$ | flow speed, sound speed | [compressible](./fluid_properties/pressure_and_compressibility.md) above $0.3$ |
| Froude | $V/\sqrt{gL}$ | inertia, gravity | ships, channels, spillways |
| Weber | $\rho V^2L/\sigma$ | inertia, surface tension | drops break above about $12$ |
| Capillary | $\mu V/\sigma$ | viscosity, surface tension | microchannels, coating |
| Bond | $\rho gL^2/\sigma$ | gravity, surface tension | [drop shapes](./fluid_properties/surface_tension.md) |
| Strouhal | $fL/V$ | oscillation, flow time | vortex shedding, $0.2$ for a cylinder |
| Knudsen | $\lambda/L$ | mean free path, size | [continuum](./intro.md) below $0.01$ |
| Prandtl | $\nu/\alpha$ | diffusion of momentum, heat | $0.7$ air, $7$ water, $0.01$ liquid metals |
| Schmidt | $\nu/\mathcal{D}$ | diffusion of momentum, mass | mixing |
| Péclet | $VL/\alpha$ or $VL/\mathcal{D}$ | transport by flow, by diffusion | equals $`Re\,Pr`$ or $`Re\,Sc`$ |
| Nusselt | $hL/k$ | heat transfer with flow, by conduction alone | heat exchangers |
| Sherwood | $k_mL/\mathcal{D}$ | the same for mass | dryers, reactors |
| Grashof | $g\beta\Delta T L^3/\nu^2$ | buoyancy, viscosity | natural convection |
| Rayleigh | $`Gr\,Pr`$ | buoyancy, both diffusions | layer heated from below convects above $1708$ |
| Richardson | $g\beta(dT/dz)/(dU/dz)^2$ | stratification, shear | mixing in the atmosphere |
| Eckert | $V^2/(c_p\Delta T)$ | kinetic energy, heat | friction heating |
| Rossby | $V/(2\Omega L)$ | inertia, Coriolis force | weather, ocean currents |
| Taylor | $4\Omega^2L^4/\nu^2$ | rotation, viscosity | rotating layers |
| Friction Reynolds | $u_\tau\delta/\nu$ | largest, smallest eddies | wall turbulence |
| Damköhler | flow time / reaction time | flow, chemistry | reactors, flames |
| Magnetic Reynolds | $\mu_0\sigma_eVL$ | transport, diffusion of the magnetic field | plasmas, dynamos |
| Hartmann | $BL\sqrt{\sigma_e/\mu}$ | magnetic force, viscosity | liquid metals |

$\Omega$ is the rate of rotation, $u_\tau$ the friction velocity, $B$ the magnetic field, $\sigma_e$ the electrical conductivity, $\mu_0$ the magnetic constant, and $h$ and $k_m$ are the heat and mass transfer coefficients.

Two warnings apply to all of them. The value depends on which length and speed were chosen, so always state them. And "ratio of forces" is an estimate, not an exact measure. In fully developed pipe flow there is no convective acceleration at all, yet the Reynolds number still decides whether it is stable.

## Related Scripts

- [Froude Number and Dynamic Similarity](../../scripts/plots/froude_number/): plots the length-based Froude number of ships against speed, the collapse of the drag of four spheres onto one curve, and the size at which each force begins to matter.
- [Ship Hull in Water](../../scripts/plots/ship_hull_in_water/): draws a side view of a ship hull and the waves it makes at three Froude numbers $Fr = U/\sqrt{gL}$.
- [Lorenz Attractor Simulation](../../scripts/simulations/lorenz_attractor/): integrates the Lorenz equations, a three-mode model of convection in a fluid layer heated from below, for 60 trajectories that start within $10^{-5}$ of one another and animates how they fan out over the butterfly-shaped attractor.

## Exercises

**Exercise 1.** The period of a pendulum may depend on its length $\ell$, its mass $m$ and gravity $g$. What does dimensional analysis say? What does it leave open?

<details>
<summary>Answer</summary>

Four quantities and three dimensions leave one group. Mass appears in only one of the quantities, so it cannot be cancelled and must be absent. The rest gives $t\sqrt{g/\ell} = C$, so $t = C\sqrt{\ell/g}$. The constant, $2\pi$ for small swings, is not determined. If the amplitude $\varphi$ is on the list as well, $C$ becomes an unknown function of $\varphi$, since an angle has no dimension.

</details>

**Exercise 2.** The pressure drop $\Delta p$ in a pipe depends on $\rho$, $V$, $D$, $\mu$, the length $L$ and the height $\varepsilon$ of the wall roughness. How many dimensionless groups are there? Write down a set. How does it simplify for a long pipe?

<details>
<summary>Answer</summary>

Seven quantities and three dimensions leave four groups:

```math
\frac{\Delta p}{\rho V^2} = f\left(\frac{\rho V D}{\mu},\ \frac{L}{D},\ \frac{\varepsilon}{D}\right)
```

In a long pipe each metre causes the same drop, so $\Delta p$ is proportional to $L$ and $`\Delta p/(\rho V^2) = (L/D)\,\phi(Re, \varepsilon/D)`$. Up to a factor of two, $\phi$ is the Darcy friction factor, the quantity shown in the Moody chart.

</details>

**Exercise 3.** A cable of $5\ \text{cm}$ diameter hangs in a wind of $10\ \text{m/s}$. Estimate the frequency at which it sheds vortices, with $St = 0.2$. Is the Reynolds number in the range from about $300$ to $10^5$ in which this value holds?

<details>
<summary>Answer</summary>

$`f = St\,V/D = 0.2 \times 10/0.05 = 40`$ Hz, an audible hum. $Re = 10 \times 0.05/1.5\times10^{-5} = 3.3\times10^4$, which is inside the range.

</details>

**Exercise 4.** A 1:10 model of a car is tested in ordinary air. The car travels at $20\ \text{m/s}$. (a) Which tunnel speed matches the Reynolds number? (b) Is that acceptable? (c) If only $Re$ mattered, how would the drag of the car compare with that of the model?

<details>
<summary>Answer</summary>

(a) $VL$ must be the same, so $V_m = 200$ m/s.

(b) $Ma = 200/343 = 0.58$ for the model but $0.06$ for the car. The air around the model would be compressed noticeably, and the flows would differ.

(c) $F_p/F_m = (20^2 \times 10^2)/(200^2 \times 1^2) = 1$. With the same fluid and the same $Re$ the forces are equal, because $`F = \rho V^2L^2 f(Re) = (\mu^2/\rho)\,Re^2f(Re)`$. A small model in fast air has to be as strong as the full-size car.

</details>

**Exercise 5.** An oil with $\mu = 0.1\ \text{Pa s}$ and $\rho = 900\ \text{kg/m}^3$ flows at $1\ \text{m/s}$ through a pipe of $10\ \text{cm}$. You want to study it in the laboratory with water in a pipe of $1\ \text{cm}$. Which speed do you need, and how does the pressure drop in the laboratory compare with the original for the same $L/D$ and relative roughness?

<details>
<summary>Answer</summary>

$Re = 900 \times 1 \times 0.1/0.1 = 900$, so the flow is laminar. In water, $`V = Re\,\mu/(\rho D) = 900 \times 10^{-3}/(998 \times 0.01) = 0.090`$ m/s.

$\Delta p/(\rho V^2)$ is the same in both, so the ratio is $998 \times 0.0902^2/(900 \times 1^2) = 0.0090$. The laboratory has to measure a pressure drop 111 times smaller.

</details>

## References

- E. Buckingham, "On physically similar systems; illustrations of the use of dimensional equations", *Physical Review* 4(4), 345–376, 1914.
- G. I. Taylor, "The formation of a blast wave by a very intense explosion. II. The atomic explosion of 1945", *Proceedings of the Royal Society of London A* 201, 175–186, 1950.
- G. I. Barenblatt, *Scaling, Self-Similarity, and Intermediate Asymptotics*, Cambridge University Press, 1996.
- F. M. White, *Fluid Mechanics*, 8th ed., McGraw-Hill Education, 2016.
- B. R. Munson, D. F. Young, T. H. Okiishi, W. W. Huebsch, *Fundamentals of Fluid Mechanics*, 6th ed., Wiley, 2009.
