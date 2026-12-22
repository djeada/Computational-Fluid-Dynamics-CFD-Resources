# Energy Equation in Fluid Mechanics

Hold a hand against the air rushing past a car at motorway speed and it feels cold. Yet the skin of a supersonic aircraft gets hot in air that is far below freezing. In both cases energy is being exchanged between the motion of the air, its internal energy, and a solid surface, and in both cases there is a definite amount of it to keep track of.

The energy equation is the first law of thermodynamics written for a moving parcel of fluid. It answers three questions that the momentum equation leaves open: how warm the fluid becomes, where the work done by friction goes, and when temperature has to be computed at all.

## The Balance

A parcel carries **internal energy** $e$ per unit mass, the random motion and mutual attraction of its molecules, and kinetic energy $\frac12V^2$. Write $E = e + \frac12V^2$ for the sum. It can change in only two ways. Heat can flow in, or forces can do work on the parcel.

**Heat** flows from hot to cold. Fourier's law gives the flux $\mathbf{q} = -k\nabla T$ with the conductivity $k$. What stays in a small volume is the amount flowing in minus the amount flowing out, $-\nabla\cdot\mathbf{q} = \nabla\cdot(k\nabla T)$ per unit volume. Radiation or chemical reactions may add heat $\dot q$ per unit mass.

**Work** is force times velocity. Pressure on the surface contributes $-\nabla\cdot(p\mathbf{v})$, friction $\nabla\cdot(\boldsymbol\tau\cdot\mathbf{v})$, and gravity $\rho\mathbf{g}\cdot\mathbf{v}$, all per unit volume, with $\boldsymbol\tau$ the viscous stress of the [Navier–Stokes equations](./navier_stokes.md).

Together:

$$
\rho \frac{DE}{Dt} = -\nabla\cdot(p\mathbf{v}) +
\nabla\cdot(\boldsymbol\tau\cdot\mathbf{v}) + \nabla\cdot(k\nabla T) + \rho\dot q +
\rho\mathbf{g}\cdot\mathbf{v}
$$

Some books put the potential energy $gz$ into $E$. Then the gravity term must be left out, or gravity is counted twice. Using [continuity](./continuity.md), the left side can also be written $\partial(\rho E)/\partial t + \nabla\cdot(\rho E\mathbf{v})$, the *conservative form* that compressible flow solvers use, since it stays valid across shocks.

## Where Friction Work Goes

The momentum equation already says how the kinetic energy changes: take its dot product with $\mathbf{v}$. Subtract the result from the balance above, and the kinetic energy and gravity drop out. With $\nabla\cdot(p\mathbf{v}) = p\nabla\cdot\mathbf{v} + \mathbf{v}\cdot\nabla p$, and likewise for $\boldsymbol\tau$, what is left is

```math
\rho \frac{De}{Dt} = -p\,\nabla\cdot\mathbf{v} + \Phi + \nabla\cdot(k\nabla T) +
\rho\dot q
```

Read the terms one at a time. The first is **compression work**. Squeezing a gas, $\nabla\cdot\mathbf{v} < 0$, warms it, and letting it expand cools it by the same amount. It is reversible.

The second is the **viscous dissipation** $\Phi = \boldsymbol\tau : \nabla\mathbf{v}$. In an incompressible flow

$$
\Phi = \mu\left[2\left(\frac{\partial u}{\partial x}\right)^2 +
2\left(\frac{\partial v}{\partial y}\right)^2 +
2\left(\frac{\partial w}{\partial z}\right)^2 + \left(\frac{\partial u}{\partial y} +
\frac{\partial v}{\partial x}\right)^2 + \left(\frac{\partial u}{\partial z} +
\frac{\partial w}{\partial x}\right)^2 + \left(\frac{\partial v}{\partial z} +
\frac{\partial w}{\partial y}\right)^2\right]
$$

It is a sum of squares, so it is never negative: friction turns motion into heat and never the reverse. (With Stokes's hypothesis a compressible flow adds $-\frac23\mu(\nabla\cdot\mathbf{v})^2$, and the total is still not negative.) Dissipation is not a separate supply of heat. In the first equation it is hidden inside the friction work, and adding it there as well would count it twice.

### Example: The Temperature of an Oil Film

Oil with $\mu = 0.29\ \text{Pa s}$ and $k = 0.145\ \text{W/(m K)}$ fills a gap of $h = 0.5\ \text{mm}$ between a fixed plate and one sliding at $U = 2\ \text{m/s}$. Both plates are kept at the temperature $T_w$. How warm does the oil get?

The velocity is the straight line $u = Uy/h$, so only one term of $\Phi$ is left:

$$
\Phi = \mu\left(\frac{U}{h}\right)^2 = 0.29 \times 4000^2 = 4.64\times10^6\ \text{W/m}^3
$$

Nearly five megawatts per cubic metre is a lot, but the film is thin. In the steady state the heat has to be conducted away to the plates: $`k\,T'' + \Phi = 0`$ with $T = T_w$ on both sides, so

```math
T - T_w = \frac{\Phi}{2k}\, y(h - y),
\qquad \Delta
T_{max} = \frac{\Phi h^2}{8k} = \frac{\mu U^2}{8k} = \frac{0.29 \times 4}{8 \times 0.145} = 1.0\ \text{K}
```

As a check on the energy, the heat produced per square metre of plate is $\Phi h = 2320\ \text{W}$. The plate is pulled against the shear stress $\tau = \mu U/h = 1160\ \text{Pa}$ and supplies $\tau U = 2320\ \text{W}$. All the work ends up as heat.

![Temperature in an oil film between plates, for three speeds and for three Brinkman numbers](../../../scripts/plots/viscous_heating_and_stagnation_temperature/energy_viscous_heating.png)

The left panel shows how the rise grows with the square of the speed; note that the gap has dropped out of $\Delta T_{max}$. The right panel has an upper plate hotter by $\Delta T$. What matters now is the **Brinkman number** $Br = \mu U^2/(k\Delta T)$, which compares frictional heating with conduction:

```math
\frac{T - T_{cold}}{\Delta T} = \frac{y}{h} + \frac{Br}{2}\,
\frac{y}{h}\left(1 - \frac{y}{h}\right)
```

Look at the slope at the top. At $Br = 2$ it is zero. Beyond that the film is hotter than either plate, and heat flows *into* the hot plate, even though the other side is cooler. Bearings can fail this way: the oil heats itself, thins, and carries less load.

## Enthalpy and Stagnation Temperature

A fluid that flows also has to push its way through, which costs the work $p/\rho$ per unit mass. It is convenient to include that work in the **enthalpy** $h = e + p/\rho$. (The symbol is the same as for the gap above; the context tells them apart.) The equations become

$$
\rho \frac{Dh}{Dt} = \frac{Dp}{Dt} + \Phi + \nabla\cdot(k\nabla T) + \rho\dot q
$$

and, for the total $H = h + \frac12V^2 + gz$,

$$
\rho \frac{DH}{Dt} = \frac{\partial p}{\partial t} +
\nabla\cdot(\boldsymbol\tau\cdot\mathbf{v}) + \nabla\cdot(k\nabla T) + \rho\dot q
$$

In steady flow without friction, conduction or heating, everything on the right vanishes, so $h + \frac12V^2 + gz$ stays the same along a streamline. For a gas with constant specific heat, $h = c_pT$, and the height hardly matters. A stream of temperature $T$ and speed $V$ that is brought to rest therefore reaches the **stagnation temperature**

$$
T_0 = T + \frac{V^2}{2c_p}
$$

**Example.** An airliner cruises at $250\ \text{m/s}$ through air at $220\ \text{K}$, which is $-53\ ^\circ\text{C}$. With $c_p = 1005\ \text{J/(kg K)}$ the air at its nose is warmer by $250^2/2010 = 31\ \text{K}$ and reaches $251\ \text{K}$, still well below freezing. That is why wings need de-icing in cloud.

![Temperature rise of air and water brought to rest, against speed](../../../scripts/plots/viscous_heating_and_stagnation_temperature/energy_stagnation_temperature.png)

Both scales are logarithmic and the slope is two. At the speed of a car the effect is half a degree, which explains the hand in the wind: it is cooled because the air carries heat away, and the warming by speed is too small to notice. At $600\ \text{m/s}$ it is $179\ \text{K}$, and the skin of the aircraft gets hot. The line for water shows the same law for the kinetic energy turned into heat by friction. A waterfall $100\ \text{m}$ high arrives with $V^2/2 = gz = 981\ \text{J/kg}$ and warms the pool by $981/4182 = 0.23\ \text{K}$.

In a boundary layer the wall temperature is a little below $T_0$, since friction brings the air to rest while conduction carries some of the heat away. For an insulated plate the measured rise is a fraction $r$ of $V^2/2c_p$, with the *recovery factor* $r \approx \sqrt{Pr} = 0.84$ for a laminar layer in air.

## The Temperature Equation

Internal energy and enthalpy are awkward unknowns; temperature is what one measures. For a gas $`dh = c_p\,dT`$, and in slow flow the pressure changes contribute little to the temperature: a change of $\frac12\rho V^2$ corresponds to $V^2/2c_p$, half a degree at $30\ \text{m/s}$. Dropping $Dp/Dt$ leaves

$$
\rho
c_p\left(\frac{\partial T}{\partial t} + \mathbf{v}\cdot\nabla
T\right) = \nabla\cdot(k\nabla T) + \Phi + \rho\dot q
$$

Why $c_p$ and not $c_v$, if the internal-energy equation starts with $`de = c_v\,dT`$? Because a gas warmed at constant pressure expands, so $\nabla\cdot\mathbf{v}$ is not quite zero, and the work $`p\,\nabla\cdot\mathbf{v}`$ is exactly the difference. Setting $\nabla\cdot\mathbf{v} = 0$ in that equation would give the wrong coefficient, off by the factor $1.4$ for air. In liquids the two specific heats are almost equal.

With constant properties and no sources, divide by $\rho c_p$ and define the **thermal diffusivity** $\alpha = k/(\rho c_p)$:

$$
\frac{\partial T}{\partial t} + \mathbf{v}\cdot\nabla T = \alpha\nabla^2T
$$

Heat is carried along by the flow and at the same time spreads by diffusion. In a time $t$ it spreads by about $\sqrt{\alpha t}$, just as momentum spreads by $\sqrt{\nu t}$. The ratio of the two diffusivities is a property of the fluid, the **Prandtl number** $Pr = \nu/\alpha$. It is about $0.7$ for air, $7$ for water, and in the thousands for oils. Where it is large, the layer in which temperature varies along a wall is much thinner than the velocity boundary layer.

### Convection Against Conduction

How do the two compare? Take a stream of speed $U$ between two places a distance $L$ apart, at temperatures $T_0$ upstream and $T_L$ downstream. In the steady state $`U\,T' = \alpha T''`$, whose solution is

```math
\frac{T - T_0}{T_L - T_0} = \frac{e^{Pe\,x/L} - 1}{e^{Pe} - 1},
\qquad Pe = \frac{UL}{\alpha} = Re\, Pr
```

![Temperature between two fixed values for four Peclet numbers](../../../scripts/plots/viscous_heating_and_stagnation_temperature/energy_peclet_number.png)

With no flow, $Pe = 0$, the temperature is a straight line. As the **Péclet number** $Pe$ grows, the stream carries its own temperature almost all the way, and the entire change is squeezed into a layer of thickness $L/Pe = \alpha/U$ at the end. Heat cannot work its way upstream.

This little problem is also a standard trap in CFD. A mesh with cells much wider than $\alpha/U$ cannot represent the thin layer, and central differences then produce temperatures that oscillate from cell to cell once $U\Delta x/\alpha > 2$. The usual remedies are finer cells near the wall or [upwind schemes](../../numerical/fvm/convection_schemes.md), which pay for stability with extra diffusion.

## What Can Be Neglected

Scaling the equation with $U$, $L$ and a typical temperature difference $\Delta T$ gives

```math
\frac{D\Theta}{Dt^*} = \frac{1}{Pe}\nabla^{*2}\Theta + \frac{Ec}{Re}\Phi^*,
\qquad Ec = \frac{U^2}{c_p\Delta T}
```

where $\Theta = (T - T_0)/\Delta T$ and the **Eckert number** $Ec$ compares the kinetic energy with the thermal energy. Water flowing at $1\ \text{m/s}$ past a warm body of $0.1\ \text{m}$ with $\Delta T = 10\ \text{K}$ has $Re = 10^5$, $Pr = 7$, $Pe = 7\times10^5$ and $Ec = 1/(4182 \times 10) = 2.4\times10^{-5}$. Dissipation is irrelevant. It matters in fast gas flow, where $Ec$ is of order one, and in films of viscous liquid, where $`Br = Ec\,Pr`$ is.

If the density and viscosity do not depend on temperature either, the flow can be computed first and the temperature afterwards. This one-way coupling breaks down in two important cases. In a **compressible** flow, density depends on temperature through the [equation of state](./equation_of_state.md), and all equations must be solved together. In **natural convection** the buoyancy of warm fluid *is* the driving force. As long as the temperature differences are small, one may still treat the density as constant everywhere except in the gravity term, where $\rho = \rho_0[1 - \beta(T - T_0)]$. This *Boussinesq approximation* neglects terms of relative size $\beta\Delta T$. In air $\beta = 1/T$, so that is ten percent for a difference of $30\ \text{K}$. In water the viscosity, which changes by two percent per kelvin, sets a tighter limit.

At a wall one prescribes the temperature, or the heat flux $`-k\,\partial T/\partial n`$ (zero for insulation), or a link between the two, for instance $q = h_c(T_w - T_\infty)$ with a heat-transfer coefficient $h_c$. In turbulent flow the averaged equation contains a further flux carried by the eddies, which has to be modelled like the [Reynolds stresses](../turbulence/rans_equations.md).

## Related Scripts

- [Viscous Heating, Stagnation Temperature and the Péclet Number](../../../scripts/plots/viscous_heating_and_stagnation_temperature/): Plots three exact results of the energy equation: the heating of an oil film by friction, the warming of a stream brought to rest, and the thin layer that forms when convection opposes conduction.
- [Lorenz Attractor Simulation](../../../scripts/simulations/lorenz_attractor/): integrates the Lorenz equations, a three-mode model of convection in a fluid layer heated from below, for 60 trajectories that start within $10^{-5}$ of one another and animates how they fan out over the butterfly-shaped attractor.
- [Rayleigh-Bénard Convection Simulation](../../../scripts/simulations/rayleigh_benard_convection/): simulates Rayleigh-Bénard convection, the buoyancy-driven flow in a fluid layer heated from below and cooled from above, and animates the temperature field with Matplotlib.
- [Rayleigh-Taylor Instability](../../../scripts/simulations/rayleigh_taylor_instability/): simulates the Rayleigh-Taylor instability of heavy fluid resting on light fluid in a tall 2D box and animates how a rippled interface grows into rising bubbles and falling mushroom-shaped spikes.

## Exercises

**Exercise 1.** At what plate speed would the oil film in the example become 20 K hotter than its walls? Is the constant viscosity assumed there still reasonable?

<details>
<summary>Answer</summary>

$\Delta T_{max} = \mu U^2/(8k)$ grows with $U^2$ and is 1.0 K at 2 m/s, so $U = 2\sqrt{20} = 8.9$ m/s. The viscosity of oils typically falls by a factor of two or more over 20 K, so the film would run cooler than this estimate. The momentum and energy equations have to be solved together.

</details>

**Exercise 2.** Air at 250 K flows at 250 m/s. Find the stagnation temperature. What would an insulated thermometer lying flat on the surface show if the boundary layer is laminar ($r = 0.84$)?

<details>
<summary>Answer</summary>

$V^2/(2c_p) = 62500/2010 = 31.1$ K, so $T_0 = 281.1$ K. The surface thermometer shows $250 + 0.84 \times 31.1 = 276.1$ K. Neither reads the true air temperature, which is why airliners correct their thermometer readings for speed.

</details>

**Exercise 3.** A water main ($Q = 0.0157$ m³/s, $\rho = 998$ kg/m³, $c_p = 4182$ J/(kg K)) loses 37 kPa of pressure to friction over 100 m. By how much does the water warm if no heat escapes?

<details>
<summary>Answer</summary>

The lost mechanical energy per unit mass is $\Delta p/\rho = 37000/998 = 37.1$ J/kg, and it becomes internal energy: $\Delta T = 37.1/4182 = 0.0089$ K. The flow rate does not matter. It takes a pressure loss of 4.2 MPa to warm water by one degree.

</details>

**Exercise 4.** The explicit scheme $`T_i^{n+1} = T_i^n + r\,(T_{i+1}^n - 2T_i^n + T_{i-1}^n)`$ with $r = \alpha\Delta t/\Delta x^2$ is stable for $r \le \frac12$. For water ($\alpha = 1.43\times10^{-7}$ m²/s) and $\Delta x = 1$ mm, find the largest time step. With $\Delta t = 2$ s, compute the new temperature of a cell at 30 °C between neighbours at 20 °C.

<details>
<summary>Answer</summary>

$\Delta t \le \Delta x^2/(2\alpha) = 10^{-6}/(2.86\times10^{-7}) = 3.50$ s. For 2 s, $r = 0.286$ and $T^{n+1} = 30 + 0.286 \times (20 - 60 + 20) = 24.3$ °C. With $r > \frac12$ the cell would drop below its neighbours' temperature, which diffusion cannot do.

</details>

## References

- F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006.
- R. B. Bird, W. E. Stewart, E. N. Lightfoot, *Transport Phenomena*, 2nd ed., Wiley, 2002.
- T. L. Bergman, A. S. Lavine, F. P. Incropera, D. P. DeWitt, *Fundamentals of Heat and Mass Transfer*, 7th ed., Wiley, 2011.
- J. D. Anderson, *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003.
