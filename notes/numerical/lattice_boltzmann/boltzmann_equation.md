# The Boltzmann Equation

Two layers of air slide past each other, and each drags the other along. Friction, we say, and look up the viscosity. But air is mostly empty space. Its molecules hardly ever touch, and there is nothing in it that could rub. Where does the drag come from, and could one calculate its size?

Boltzmann's equation answers both questions. It follows the distribution function $f(\mathbf{x}, \boldsymbol{\xi}, t)$, the mass of gas at position $\mathbf{x}$ with molecular velocity $\boldsymbol{\xi}$, which [the previous note](from_newton_to_nse.md) introduced. The central idea is a contest. Collisions push $f$ towards one particular shape, and any variation of the flow in space pulls it away. Viscosity measures the small distance at which the two balance.

## Streaming and Collisions

Without collisions every molecule keeps its velocity, apart from an acceleration $\mathbf{a}$ by outside forces such as gravity. The value of $f$ simply travels along with the molecules. Collisions change velocities suddenly, at a rate $\Omega$ to be found. Together,

$$
\frac{\partial f}{\partial t} + \boldsymbol{\xi} \cdot \nabla_{\mathbf{x}} f +
\mathbf{a} \cdot \nabla_{\boldsymbol{\xi}} f = \Omega(f)
$$

The left side is free flight, the right side collisions. The lattice Boltzmann method keeps the same split: its streaming step is the left side, its collision step the right.

For $\Omega$, Boltzmann counted. Consider a molecule with velocity $\boldsymbol{\xi}$ that meets a partner with velocity $`\boldsymbol{\xi}_\star`$. Afterwards they have $\boldsymbol{\xi}'$ and $`\boldsymbol{\xi}_\star'`$. In an elastic collision momentum and kinetic energy survive:

```math
\boldsymbol{\xi}' + \boldsymbol{\xi}_\star' = \boldsymbol{\xi} + \boldsymbol{\xi}_\star,
\qquad |\boldsymbol{\xi}'|^2 +
|\boldsymbol{\xi}_\star'|^2 = |\boldsymbol{\xi}|^2 +
|\boldsymbol{\xi}_\star|^2
```

If the two were strangers before they met, the number of such meetings is proportional to the product $`f(\boldsymbol{\xi})f(\boldsymbol{\xi}_\star)`$. Each one removes a molecule from the velocity $\boldsymbol{\xi}$. The reverse collisions, from $\boldsymbol{\xi}'$ and $`\boldsymbol{\xi}_\star'`$, bring one back. Hence

```math
\Omega(f) = \frac{1}{m}\int \int |\boldsymbol{\xi} - \boldsymbol{\xi}_\star| \, \sigma \left[f(\boldsymbol{\xi}')\,f(\boldsymbol{\xi}_\star') - f(\boldsymbol{\xi})\,f(\boldsymbol{\xi}_\star)\right] d\Theta \; d^3\xi_\star
```

where $m$ is the mass of a molecule, $\sigma$ the target area it presents per unit solid angle $d\Theta$ of deflection ($d^2/4$ for hard spheres of diameter $d$), and the factor in front the relative speed, because fast pairs meet more often. The integral is five-dimensional and must be evaluated at every point of a six-dimensional space. We will learn what we need from it without ever computing it.

## Collision Invariants and Conservation Laws

The first lesson: collisions reshuffle, but they create nothing. Whatever each collision conserves, the integral conserves:

```math
\int \Omega \, d^3\xi = 0,
\qquad \int \boldsymbol{\xi}\, \Omega \, d^3\xi = 0,
\qquad \int \tfrac12|\boldsymbol{\xi}|^2\, \Omega \, d^3\xi = 0
```

Multiply the Boltzmann equation by $1$, $\boldsymbol{\xi}$ and $\frac12|\boldsymbol{\xi}|^2$ in turn and integrate over all velocities. The right side disappears each time, and the left side becomes

$$
\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho\mathbf{u}) = 0
$$

$$
\frac{\partial (\rho\mathbf{u})}{\partial t} + \nabla \cdot
(\rho\mathbf{u}\mathbf{u} + \mathbf{P}) = \rho\mathbf{a}
$$

$$
\frac{\partial (\rho E)}{\partial t} + \nabla \cdot
(\rho E \mathbf{u} + \mathbf{P} \cdot \mathbf{u} + \mathbf{q}) = \rho\mathbf{a} \cdot
\mathbf{u}
$$

with the total energy $E = e + \frac12|\mathbf{u}|^2$. The pressure tensor $\mathbf{P}$ and the heat flux $\mathbf{q}$ are [moments of $`f`$](from_newton_to_nse.md#the-fields-as-moments). These are the conservation laws of continuum mechanics, and they are exact. What is missing is $`\mathbf{P}`$ and $`\mathbf{q}`$ in terms of $`\rho`$, $`\mathbf{u}`$ and $`T`$, and for that we need the shape of $`f`$.

## Where Collisions Lead

Watch a gas that is as far from normal as possible: two beams of molecules running into each other. Let pairs collide at random. Each collision turns the relative velocity of the pair by a random angle and leaves its momentum and energy alone.

![Two beams of molecules relax to a Maxwellian within a few collisions, while the H function falls](../../../scripts/algorithms/kinetic_gas_relaxation/collision_relaxation.png)

The simulation uses 400,000 molecules in two dimensions. After one collision per molecule the beams are blurred, after three they are nearly gone, and after twelve the velocities follow a smooth bell curve. Nothing in the rules mentions a bell curve.

Boltzmann found the quantity that can only go one way. Define $`H = \int f\ln f\,d^3\xi`$, which is minus the entropy per unit volume apart from a constant factor. By exchanging the names of the four velocities in the collision integral one finds, in a uniform gas,

```math
\frac{dH}{dt} = -\frac{1}{4m}\int\int\int |\boldsymbol{\xi} - \boldsymbol{\xi}_\star|\, \sigma \left(f' f_\star' - f f_\star\right) \ln\frac{f' f_\star'}{f f_\star} \, d\Theta \, d^3\xi_\star \, d^3\xi \le 0
```

The sign is certain because $(a - b)\ln(a/b)$ is never negative. This is the **H-theorem**. The right panel shows it at work: in the simulation $H$ falls from $-1.44$ to $-2.37$ and stays there.

The fall stops when $`f'f_\star' = ff_\star`$ for every possible collision. Then $\ln f$ has the same total before and after each collision, so it must be a combination of the conserved quantities, $\ln f = a + \mathbf{b}\cdot\boldsymbol{\xi} + c|\boldsymbol{\xi}|^2$. The constants follow from the density, velocity and temperature, and the result is the **Maxwell–Boltzmann distribution**, or Maxwellian:

$$
f^{\mathrm{eq}}(\boldsymbol{\xi}) = \frac{\rho}{(2\pi RT)^{3/2}}
\exp\left(-\frac{|\boldsymbol{\xi} - \mathbf{u}|^2}{2RT}\right)
$$

It is round: the same in all directions about $\mathbf{u}$. Its pressure tensor is $`p\,\mathbf{I}`$ with $p = \rho RT$, and its heat flux is zero. A gas in perfect local equilibrium obeys the Euler equations. It has no friction at all.

## A Simpler Collision Term

For most purposes the only thing that matters about collisions is that they drive $f$ to $f^{\mathrm{eq}}$ while keeping mass, momentum and energy. Bhatnagar, Gross and Krook (1954) wrote down the simplest rule that does this, now called **BGK**:

$$
\Omega_{\mathrm{BGK}}(f) = -\frac{f - f^{\mathrm{eq}}}{\tau}
$$

The Maxwellian must be built from the $\rho$, $\mathbf{u}$ and $T$ of $f$ itself, or conservation is lost. Left alone, any departure decays like $e^{-t/\tau}$, and $\tau$ is called the *relaxation time*. In the simulation above, the difference $\langle v_x^2\rangle - \langle v_y^2\rangle$ follows this law closely with $\tau$ equal to two collision times. Each collision on average erases half the difference in the pair that takes part.

One number cannot do everything. In BGK stress and heat flux fade at the same rate, which gives a Prandtl number of 1. Monatomic gases have $2/3$ and air about $0.71$. For flows at constant temperature this does no harm.

## How Shear Becomes Stress

Now the question from the beginning. Let the gas flow in the $x$ direction with a velocity that grows with height, $u_x = Gy$. The flow is steady, and there are no forces. The BGK equation is then

$$
\xi_y \frac{\partial f}{\partial y} = -\frac{f - f^{\mathrm{eq}}}{\tau}
$$

If $\tau$ is small, $f$ is close to $f^{\mathrm{eq}}$ and we may put $f^{\mathrm{eq}}$ on the left. It depends on $y$ through $v_x = \xi_x - Gy$ only, so $`\partial f^{\mathrm{eq}}/\partial y = f^{\mathrm{eq}}\,G v_x/(RT)`$, and therefore

```math
f = f^{\mathrm{eq}}\left(1 - \frac{\tau G}{RT}\, v_x v_y\right)
```

![Contours of the Maxwellian and of the sheared distribution, and the four-lobed difference between them](../../../scripts/algorithms/kinetic_gas_relaxation/sheared_distribution.png)

The round Maxwellian becomes an ellipse. The right panel shows why. Molecules that come *down* ($v_y < 0$) have come from a faster layer, so there are too many with $v_x > 0$ among them. Molecules that come *up* have come from a slower one. Both kinds push the same way: they carry $x$ momentum downwards. The amount is

```math
P_{xy} = \int v_x v_y f \, d^3\xi = -\frac{\tau G}{RT}\,\rho\,(RT)^2 = -p\,\tau\, G
```

Newton's law of friction says that the stress is $\mu G$. So the viscosity of the gas is

```math
\mu = p\,\tau
```

There is no rubbing. Friction in a gas is the transport of momentum by molecules that have not yet noticed that they are in a different layer.

**Example.** For air at $20\ ^\circ\text{C}$, $\mu = 1.8\times10^{-5}\ \text{Pa s}$ and $p = 101\ \text{kPa}$, so

$$
\tau = \frac{\mu}{p} = 1.8\times10^{-10}\ \text{s}
$$

This agrees with the time between collisions of hard spheres, $1.4\times10^{-10}\ \text{s}$, as well as a one-line theory can hope for. Near the wall of a boundary layer the shear may be $G = 10^4\ \text{s}^{-1}$. The distortion $\tau G$ is then $1.8\times10^{-6}$. All the friction drag of an aircraft comes from a departure from equilibrium of a few parts in a million. The figure uses $\tau G = 0.3$ to make it visible.

The formula makes a surprising prediction. Halve the pressure and $\tau$ doubles, since collisions become half as frequent. The viscosity of a gas does not depend on its density. Maxwell doubted the result, tested it, and found it true.

## The General Expansion

Chapman and Enskog turned this argument into a systematic method. In units of the flow, the collision term carries a factor $1/\mathrm{Kn}$, where the Knudsen number compares the mean free path with the flow. Write $f = f^{(0)} + f^{(1)} + f^{(2)} + \dots$ in powers of $\mathrm{Kn}$, and demand that the corrections contain no mass, momentum or energy.

At order zero, $f^{(0)} = f^{\mathrm{eq}}$, and the conservation laws become the Euler equations. At order one, $f^{\mathrm{eq}}$ is put into the left side of the BGK equation, exactly as for the shear flow. The Euler equations replace the time derivatives, and

```math
f^{(1)} = -\tau f^{\mathrm{eq}} \left[\frac{1}{RT}\left(v_\alpha v_\beta - \frac{1}{3}|\mathbf{v}|^2\delta_{\alpha\beta}\right)\frac{\partial u_\alpha}{\partial x_\beta} + \left(\frac{|\mathbf{v}|^2}{2RT} - \frac{5}{2}\right) \mathbf{v} \cdot \nabla \ln T\right]
```

with a sum over $\alpha$ and $\beta$. The first part is the four-lobed pattern above for a general flow. The second is its counterpart for a temperature gradient. Their moments are

```math
\mathbf{P} = p\mathbf{I} - \mu\left(\nabla\mathbf{u} + (\nabla\mathbf{u})^T - \tfrac{2}{3}(\nabla \cdot \mathbf{u})\mathbf{I}\right),
\qquad \mathbf{q} = -k\nabla T,
\qquad \mu = p\tau,
\qquad k = \tfrac{5}{2}R\,p\,\tau
```

Newton's law of friction and Fourier's law of heat conduction are derived, not assumed, and inserting them in the conservation laws gives the Navier–Stokes equations.

The lattice Boltzmann method uses a gas at a *fixed* temperature $T_0$, because its few velocities cannot carry energy correctly. With $c_s^2 = RT_0$ the pressure is $c_s^2\rho$ and the stress is

```math
\mathbf{P} = c_s^2\rho\,\mathbf{I} - \rho
c_s^2\tau\left(\nabla\mathbf{u} + (\nabla\mathbf{u})^T\right)
```

so $\nu = c_s^2\tau$. The term with $\nabla\cdot\mathbf{u}$ is missing, which amounts to an extra resistance to compression, a bulk viscosity of $\frac23\mu$ in three dimensions. On a lattice the formula for $\nu$ also changes a little, because time advances in steps: $\tau$ is replaced by $\tau - \Delta t/2$. [The next note](from_boltzmann_to_lattice_boltzmann.md#integration-along-characteristics) shows why.

## Where Viscosity Stops Making Sense

The expansion assumed that $f$ hardly changes over one mean free path. What if it does? For BGK there is a case that can be solved without approximation. Take a shear wave, layers sliding alternately left and right with wavenumber $k$. Navier–Stokes predicts that it decays at the rate $\nu k^2$. Inserting $u \propto e^{iky - st}$ in the BGK equation leads to a relation for the true rate $s$, solved here numerically:

![Decay rate of a shear wave relative to the Navier–Stokes value against the mean free path over the wavelength](../../../scripts/algorithms/kinetic_gas_relaxation/shear_wave_knudsen.png)

The horizontal axis is $K = k c_s\tau$, about four mean free paths divided by the wavelength. At $K = 0.1$ the Navier–Stokes rate is 1% too high, at $0.3$ it is 7% too high, and at $K = 1$ it is 43% too high. Molecules now cross from crest to trough without a collision, and a wave cannot decay faster than they arrive. Beyond $K = \sqrt{\pi/2} = 1.25$ no single decay rate exists any more, and the word viscosity loses its meaning.

The orange curve is the same calculation with only three velocities across the layers, which is what the D2Q9 lattice offers. For small $K$ it agrees, and this is all the lattice Boltzmann method claims. Outside that range it is wrong in its own way: at $K = 1$ it gives $0.28$ where the full equation gives $0.70$. Putting more nodes in a nanochannel does not turn a standard LBM into a solver for rarefied gas.

## Related Scripts

- [Kinetic Gas Relaxation](../../../scripts/algorithms/kinetic_gas_relaxation/): simulates the colliding beams, evaluates the sheared distribution and solves the shear-wave problem.
- [Maxwell-Boltzmann Speed Distribution of N₂ Molecules](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/): plots the Maxwell-Boltzmann speed distribution of nitrogen (N₂) molecules at 300 K, 600 K, 900 K and 1200 K, and marks the most probable, mean and root-mean-square speed on each curve.
- [LBM Taylor–Green Decay](../../../scripts/algorithms/lbm_taylor_green_decay/): measures the viscosity of the lattice scheme, including the shift by half a time step.
- [Microscopic vs. Macroscopic View of a Fluid](../../../scripts/plots/microscopic_view/): shows when a crowd of molecules can be treated as a continuous fluid, by counting the molecules of air in boxes of growing size.

## Exercises

**Exercise 1.** A spatially homogeneous, force-free gas evolves under the BGK model towards a constant equilibrium $f^{\mathrm{eq}}$. Solve for $f(t)$ with $f(0) = f_0$, and find the fraction of the initial departure from equilibrium that remains at $t = 3\tau$.

<details>
<summary>Answer</summary>

With no spatial gradients and $\mathbf{a} = 0$ the equation reduces to $\partial f/\partial t = -(f - f^{\mathrm{eq}})/\tau$. Writing $g = f - f^{\mathrm{eq}}$ gives $dg/dt = -g/\tau$, so

```math
f(t) = f^{\mathrm{eq}} + \left(f_0 - f^{\mathrm{eq}}\right) e^{-t/\tau}
```

At $t = 3\tau$ the remaining fraction is $e^{-3} \approx 0.0498$, about 5%. The relaxation time is the e-folding time of the approach to equilibrium.

</details>

**Exercise 2.** Two molecules of equal mass have velocities $(3, 1)$ and $(-1, 1)$. A collision turns their relative velocity by 90 degrees. Find the new velocities and check momentum and energy.

<details>
<summary>Answer</summary>

The mean velocity is $(1, 1)$ and the relative velocity $(4, 0)$. Turned by 90 degrees it becomes $(0, 4)$. The new velocities are the mean plus and minus half of that, $(1, 3)$ and $(1, -1)$. The sum is $(2, 2)$ before and after. The sum of the squares is $10 + 2 = 12$ before and $10 + 2 = 12$ after. All the $x$ motion relative to the mean has become $y$ motion: this is how collisions make a distribution round.

</details>

**Exercise 3.** Show that the BGK collision term conserves mass and momentum at every point only if the equilibrium has the same density and momentum as $f$, that is $`\int f^{\mathrm{eq}} \, d^3\xi = \rho`$ and $`\int \boldsymbol{\xi} f^{\mathrm{eq}} \, d^3\xi = \rho\mathbf{u}`$.

<details>
<summary>Answer</summary>

The rate of change of density due to collisions is the zeroth moment of the collision term:

```math
\int \Omega_{\mathrm{BGK}} \, d^3\xi = -\frac{1}{\tau} \left(\rho - \int f^{\mathrm{eq}} \, d^3\xi \right)
```

This vanishes for every $f$ only if $`\int f^{\mathrm{eq}} \, d^3\xi = \rho`$. The first moment gives $`-\frac{1}{\tau}\left(\rho\mathbf{u} - \int \boldsymbol{\xi} f^{\mathrm{eq}} \, d^3\xi\right)`$, which vanishes only if $`\int \boldsymbol{\xi} f^{\mathrm{eq}} \, d^3\xi = \rho\mathbf{u}`$. So $f^{\mathrm{eq}}$ must be built from the local $\rho$ and $\mathbf{u}$ of $f$ itself, and from its local temperature if energy is also to be conserved. The local Maxwellian satisfies all of these constraints.

</details>

**Exercise 4.** For the BGK gas, $\mu = p\tau$ and $`k = \frac{5}{2}R\,p\tau`$. Show that the Prandtl number $\mathrm{Pr} = \mu c_p/k$ of a monatomic BGK gas is 1. For argon at 1 atm and 300 K, $\mu = 2.27 \times 10^{-5}$ Pa s; what relaxation time does this imply, and what thermal conductivity would the BGK model predict? The measured value is about 0.0177 W/(m K).

<details>
<summary>Answer</summary>

For a monatomic gas $c_p = \frac{5}{2}R$, so $`\mathrm{Pr} = p\tau \cdot \frac{5}{2}R / (\frac{5}{2}R\,p\tau) = 1`$.

For argon, $\tau = \mu/p = 2.27 \times 10^{-5}/101325 \approx 2.24 \times 10^{-10}$ s. With $R = 208.1$ J/(kg K), the BGK conductivity is $k = \frac{5}{2} \times 208.1 \times 2.27 \times 10^{-5} \approx 0.0118$ W/(m K), about two thirds of the measured value. This is the Prandtl-number defect of the BGK model; the full Boltzmann operator gives $\mathrm{Pr} \approx 2/3$.

</details>

**Exercise 5.** For a shear wave, expand the exact relation for small $K$: the decay rate is $\nu k^2(1 - K^2 + \dots)$. In air at one atmosphere, $`c_s\tau = \sqrt{RT}\,\tau = 290 \times 1.8\times10^{-10}\ \text{m}`$. For which wavelength is the Navier–Stokes rate 1% too high?

<details>
<summary>Answer</summary>

An error of 1% needs $K^2 = 0.01$, so $K = 0.1$. With $`c_s\tau = 5.2\times10^{-8}`$ m, $`k = 0.1/5.2\times10^{-8} = 1.9\times10^6\ \text{m}^{-1}`$, and the wavelength is $`2\pi/k = 3.3\times10^{-6}`$ m. Structures of a few micrometres are the smallest for which the Navier–Stokes equations are accurate to a percent in ordinary air.

</details>

## References

- P. L. Bhatnagar, E. P. Gross and M. Krook, "A model for collision processes in gases. I. Small amplitude processes in charged and neutral one-component systems", *Physical Review* 94(3), 511–525, 1954.
- S. Chapman and T. G. Cowling, *The Mathematical Theory of Non-Uniform Gases*, 3rd ed., Cambridge University Press, 1970.
- C. Cercignani, *The Boltzmann Equation and Its Applications*, Springer, 1988.
- K. Huang, *Statistical Mechanics*, 2nd ed., Wiley, 1987.
- X. He and L.-S. Luo, "Theory of the lattice Boltzmann method: From the Boltzmann equation to the lattice Boltzmann equation", *Physical Review E* 56(6), 6811–6817, 1997.
- T. Krüger, H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva and E. M. Viggen, *The Lattice Boltzmann Method: Principles and Practice*, Springer, 2017.
