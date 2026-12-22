# Pressure and Compressibility

Close a tap quickly and the pipes bang. Open a car window at $30\ \text{m/s}$ and the air rushes past without anyone needing to know that air can be compressed. In the first case the slight compressibility of water decides everything. In the second the great compressibility of air decides nothing. Whether a fluid *can* be compressed and whether a flow *does* compress it are two different questions.

This note answers both. It starts with what pressure is, defines how strongly a fluid resists being squeezed, derives the speed of sound from that, and ends with a simple criterion for when density may be treated as constant. The last part explains why the answer changes the way a CFD code works.

## What Pressure Is

A gas presses on a wall because its molecules keep hitting it. Take molecules of mass $m$, with $n$ of them in each cubic metre, and look at a wall perpendicular to the $x$ axis.

A molecule with velocity $v_x$ towards the wall bounces back with $-v_x$ and hands over the momentum $2mv_x$. During a short time $\Delta t$, a patch of area $A$ is hit by those molecules of this kind that are within the distance $v_x\Delta t$. On average only half of all molecules move towards the wall. The momentum delivered per unit time and area is therefore

```math
p = \frac{1}{A\Delta t}\cdot \frac{n}{2} A\, \overline{v_x\Delta t \cdot 2 m v_x} = n m
\overline{v_x^2} = \frac13 n m \overline{v^2}
```

In the last step the three directions share the mean square speed equally, $\overline{v_x^2} = \overline{v^2}/3$.

![Speed distribution of nitrogen molecules at four temperatures](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/probability_distribution_function.png)

The figure shows how the speeds of nitrogen molecules are distributed. The triangles mark the root-mean-square speed that enters the formula. At $300\ \text{K}$ it is $517\ \text{m/s}$. A nitrogen molecule has $m = 4.65\times10^{-26}\ \text{kg}$, and at atmospheric pressure there are $n = 2.45\times10^{25}$ of them per cubic metre. So

$$
p = \tfrac13 \times 2.45\times10^{25} \times 4.65\times10^{-26} \times
517^2 = 1.0\times10^5\ \text{Pa}
$$

which is one atmosphere, as it should be. Temperature measures the average kinetic energy, $\frac12 m\overline{v^2} = \frac32 k_BT$, and inserting this turns the formula into the ideal-gas law $p = nk_BT$, or per unit mass

$$
p = \rho R T,
\qquad R = 287\ \text{J/(kg K)} \ \text{for air}
$$

Two features of pressure can be read off this picture. It acts at right angles to any surface, and it is the same in all directions, because the molecules have no preferred direction. In a liquid the molecules also press on each other through direct contact, and there is no formula as simple as this one, but these two features remain.

## How Much Does a Fluid Yield?

Raise the pressure on a sample of fluid by a small amount $dp$ and its density rises by $d\rho$. The **bulk modulus** says how hard that is:

$$
K = \rho \frac{dp}{d\rho}
\qquad \text{so that}
\qquad \frac{d\rho}{\rho} = \frac{dp}{K}
$$

A large $K$ means a stiff fluid. For water $K = 2.2\times10^9\ \text{Pa}$. One extra atmosphere raises its density by $`101325/2.2\times10^9 = 0.005\%`$.

A gas at constant temperature obeys $p \propto \rho$, and then $K = p$: at atmospheric pressure, $10^5\ \text{Pa}$, about twenty thousand times softer than water. If the compression is so quick that no heat escapes, the gas warms up and pushes back harder. Then $p \propto \rho^\gamma$, with $\gamma = 1.4$ for air, and $K = \gamma p$.

## The Speed of Sound

If you push on one end of a column of fluid, how soon does the other end notice? The answer depends on the stiffness and the density alone.

Let a weak pressure pulse run into fluid at rest at speed $a$. Travel along with it. The fluid now streams towards the pulse at speed $a$ with density $\rho$ and pressure $p$, and leaves it at the slightly lower speed $a - du$, with density $\rho + d\rho$ and pressure $p + dp$. Two laws hold across the pulse.

Mass that enters must leave: $\rho a = (\rho + d\rho)(a - du)$, which to first order gives $`a\,d\rho = \rho\,du`$.

The difference in pressure slows the stream down: $`dp = \rho a\,du`$.

Eliminating $du$ leaves

$$
a^2 = \frac{dp}{d\rho} = \frac{K}{\rho}
$$

For water, $a = \sqrt{2.2\times10^9/1000} = 1483\ \text{m/s}$. For air, sound is too quick for heat to flow between its peaks and troughs, so $K = \gamma p$ and

$$
a = \sqrt{\frac{\gamma p}{\rho}} = \sqrt{\gamma R T}
$$

which is $343\ \text{m/s}$ at 20 °C. It depends on temperature only. Air is much softer than water but also much lighter, so the two speeds differ by only a factor of four. More on this is in the note on the [speed of sound](../compressible_flow/speed_of_sound.md).

### Water Hammer

The second equation above has a dramatic use. Suppose water flows at $u = 2\ \text{m/s}$ through a long, rigid pipe, and a valve at its end closes at once. The water at the valve stops. The rest does not know about it yet. The news travels upstream at the speed of sound, and the water is stopped as the pulse passes. The pressure behind the pulse is

$$
\Delta p = \rho a u = 1000 \times 1483 \times 2 = 2.97\ \text{MPa}
$$

or 29 atmospheres. This is what makes pipes bang, and it can burst them. Had we treated the water as strictly incompressible, the whole column would have had to stop at the same instant, and the pressure would have come out infinite. A valve that closes slowly, compared with the time the pulse needs to run to the far end and back, avoids the problem. Real pipes also stretch a little, which lowers the pulse speed and the pressure.

## When Can Density Be Treated as Constant?

In a steady flow without friction, a parcel that slows from speed $u$ to rest gains the pressure $\Delta p \approx \frac12\rho u^2$, by [Bernoulli's equation](../inviscid_flow/bernoulli.md). Its density changes by

$$
\frac{\Delta\rho}{\rho} \approx
\frac{\Delta p}{K} = \frac{\rho u^2/2}{\rho a^2} = \frac12\left(\frac{u}{a}\right)^2 = \frac{Ma^2}{2}
$$

The ratio $Ma = u/a$ is the **Mach number**. The fluid's stiffness enters only through the speed of sound. The exact result for a perfect gas, which does not assume that the change is small, is

$$
\frac{\rho_0}{\rho} = \left(1 + \frac{\gamma - 1}{2}Ma^2\right)^{1/(\gamma - 1)},
\qquad \frac{p_0}{p} = \left(1 + \frac{\gamma - 1}{2}Ma^2\right)^{\gamma/(\gamma - 1)}
$$

with $\rho_0$ and $p_0$ the values in the fluid at rest.

| $Ma$ | speed in air at 20 °C | density change, $Ma^2/2$ | exact | pressure change, exact |
| --: | --: | --: | --: | --: |
| $0.1$ | $34\ \text{m/s}$ | $`0.5\%`$ | $`0.5\%`$ | $`0.7\%`$ |
| $0.3$ | $103\ \text{m/s}$ | $`4.5\%`$ | $`4.6\%`$ | $`6.4\%`$ |
| $0.5$ | $172\ \text{m/s}$ | $`12.5\%`$ | $`13.0\%`$ | $`18.6\%`$ |
| $1$ | $343\ \text{m/s}$ | $`50\%`$ | $`57.7\%`$ | $`89.3\%`$ |

![Density of water against depth, and density change of air brought to rest against Mach number](../../../scripts/plots/pressure_variation_with_depth/compressibility.png)

The right panel shows where the usual rule comes from. Below $Ma = 0.3$ the density varies by less than 5%, and most calculations can ignore it. The number is a convention for a tolerable error, not a boundary at which something happens. Near $Ma = 1$ something does happen. Pressure signals can no longer run ahead of the body, the flow gets no warning, and [shock waves](../compressible_flow/shock_waves.md) form.

The Mach number is not the only thing to check. Density may also change because

- the fluid is **deep**. The left panel shows that water is 5% denser at the bottom of the deepest ocean trench. In the atmosphere the density falls by about a tenth in the first kilometre;
- the fluid is **heated**. Warm air over a radiator is only a few percent lighter than the air around it, yet that difference alone drives the flow;
- the flow changes **suddenly**, as in the water hammer, or sound itself is the subject.

## What Changes in the Equations

In a compressible flow, density, velocity, pressure and temperature are all unknown. They are tied together by conservation of mass, momentum and energy,

$$
\frac{\partial\rho}{\partial t} + \nabla\cdot(\rho\mathbf{u}) = 0,
\qquad \frac{\partial(\rho\mathbf{u})}{\partial t} +
\nabla\cdot(\rho\mathbf{u}\mathbf{u}) = -\nabla p + \nabla\cdot\boldsymbol{\tau} +
\rho\mathbf{g}
$$

$$
\frac{\partial(\rho E)}{\partial t} +
\nabla\cdot\left[(\rho E +
p)\mathbf{u}\right] = \nabla\cdot\left(\boldsymbol{\tau}\cdot\mathbf{u} -
\mathbf{q}\right) + \rho\mathbf{g}\cdot\mathbf{u}
$$

and by the equation of state $p = \rho RT$. Here $\boldsymbol\tau$ is the viscous stress, $E = e + \frac12|\mathbf{u}|^2$ the internal plus kinetic energy per unit mass, and $\mathbf{q} = -k\nabla T$ the heat flux. The note on the [energy equation](../governing_equations/energy.md) derives the last line. Each unknown has an equation, and pressure follows from density and temperature.

If the density of every parcel is constant, the mass equation shrinks to $\nabla\cdot\mathbf{u} = 0$. The equation of state is no longer used, and pressure has lost its equation. How is it determined then?

### Pressure as an Enforcer

It takes whatever values are needed to keep the flow free of divergence. A numerical method makes this concrete. Advance the velocity by one time step without the pressure, using only convection, viscosity and gravity. The result $\mathbf{u}^*$ will usually violate $\nabla\cdot\mathbf{u} = 0$. Now add the missing pressure force:

$$
\mathbf{u}^{n+1} = \mathbf{u}^* - \frac{\Delta t}{\rho}\nabla p
$$

Take the divergence and demand that the new velocity satisfy $\nabla\cdot\mathbf{u}^{n+1} = 0$. What is left is an equation for the pressure:

$$
\nabla^2 p = \frac{\rho}{\Delta t}\nabla\cdot\mathbf{u}^*
$$

Where the provisional velocity converges, the pressure rises and pushes the fluid apart. This is the **projection method**, published by Chorin in 1968, and most incompressible codes use a relative of it. The equation has no time derivative. A change anywhere is felt everywhere at once, which is what one expects from a fluid whose speed of sound is taken to be infinite.

### Why Not Always Use the Compressible Equations?

They contain the incompressible case, after all. The trouble is the time step. An explicit method must not let a signal cross more than about one cell per step. In the compressible equations the fastest signal is sound, which travels at $|\mathbf{u}| + a$. In the incompressible ones it is the flow itself, at $|\mathbf{u}|$. The number of steps grows by the factor

$$
\frac{|\mathbf{u}| + a}{|\mathbf{u}|} = 1 + \frac{1}{Ma}
$$

For the air in a ventilated room, at $1\ \text{m/s}$, that is 344 times as many steps, all spent on following sound waves nobody asked about. A problem with two such different time scales is called **stiff**. Solvers for low Mach numbers either drop the sound waves, as here, or slow them down artificially (preconditioning).

## Related Scripts

- [Pressure Variation with Depth](../../../scripts/plots/pressure_variation_with_depth/): plots the pressure in water and in the atmosphere, the force on a submerged gate, and the density changes that pressure and speed cause.
- [Maxwell-Boltzmann Speed Distribution of N₂ Molecules](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/): plots the speed distribution of nitrogen molecules at four temperatures and marks the most probable, mean and root-mean-square speeds.
- [Compressible vs. Incompressible Duct Flow](../../../scripts/plots/compressible_vs_incompressible/): compares velocity fields of incompressible and compressible flow in a two-dimensional duct.
- [Converging-Diverging Nozzle Flow](../../../scripts/plots/nozzle_flow/): plots quasi-one-dimensional isentropic flow through a de Laval nozzle, with streamlines coloured by Mach number.
- [Pressure Difference Across a Spherical Droplet](../../../scripts/plots/pressure_difference_across_spherical_droplet/): draws the force balance behind the Young-Laplace pressure jump and computes the exact shapes of water drops resting on a surface.
- [SPH Dam Break](../../../scripts/simulations/sph_dam_break/): simulates the collapse of a water column in a closed tank, the classic dam-break problem, with weakly compressible smoothed particle hydrodynamics (SPH), and animates the water particles coloured by their speed.

## Exercises

**Exercise 1.** A light aircraft flies at $100\ \text{m/s}$ through air at 15 °C. Is the incompressible approximation reasonable?

<details>
<summary>Answer</summary>

$a = \sqrt{1.4 \times 287 \times 288.15} = 340.3$ m/s, so $Ma = 0.294$. The density changes by up to $`0.294^2/2 = 4.3\%`$ where the air is brought to rest. For a first estimate that is acceptable. The air moves faster than $100$ m/s over the wing, however, so locally the error is larger.

</details>

**Exercise 2.** What pressure compresses water by $`1\%`$, and at what depth is it reached? What pressure does the same to air at $1$ atm if the temperature is held constant?

<details>
<summary>Answer</summary>

Water: $\Delta p = 0.01K = 2.2\times10^7$ Pa, or $22$ MPa. This is reached at a depth of $2.2\times10^7/(1000 \times 9.81) = 2240$ m.

Air: $K = p$, so $\Delta p = 0.01 \times 101325 = 1013$ Pa, the pressure under $10$ cm of water.

</details>

**Exercise 3.** Air flows at $1\ \text{m/s}$ ($a = 340$ m/s) on a grid with cells of $1\ \text{mm}$. If a signal may cross one cell per step, how many steps does it take to simulate one second (a) with a compressible solver and (b) with an incompressible one?

<details>
<summary>Answer</summary>

(a) $\Delta t = 10^{-3}/341 = 2.93\times10^{-6}$ s, which means $3.41\times10^5$ steps. (b) $\Delta t = 10^{-3}$ s, which means $1000$ steps. The factor is $1 + 1/Ma = 341$.

</details>

**Exercise 4.** In a periodic domain the provisional velocity is $\mathbf{u}^* = (U_0 + \varepsilon\sin x,\ 0)$. Find the pressure and the corrected velocity.

<details>
<summary>Answer</summary>

$\nabla\cdot\mathbf{u}^* = \varepsilon\cos x$, so $\partial^2p/\partial x^2 = (\rho\varepsilon/\Delta t)\cos x$. The periodic solution is $p = -(\rho\varepsilon/\Delta t)\cos x$, up to a constant. Then

```math
u^{n+1} = U_0 + \varepsilon\sin x - \frac{\Delta t}{\rho}\cdot\frac{\rho\varepsilon}{\Delta t}\sin x = U_0
```

The pressure has removed exactly the part of the velocity that compressed the fluid. In one dimension nothing but a uniform flow is free of divergence, so only $U_0$ is left.

</details>

## References

- J. D. Anderson, *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003.
- A. J. Chorin, "Numerical solution of the Navier-Stokes equations", *Mathematics of Computation* 22(104), 745–762, 1968.
- J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
