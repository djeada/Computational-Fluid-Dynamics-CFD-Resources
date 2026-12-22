# From Boltzmann to Lattice Boltzmann

A gas molecule can have any velocity whatever. The lattice Boltzmann method allows nine. It sounds like a hopeless approximation, as if one tried to paint a landscape with nine dots. Yet the method recovers the viscous stress of a real fluid, and it does so with an error that has nothing to do with the number nine.

The explanation is that we never look at the velocity distribution itself, only at a few of its averages. [An earlier note](from_newton_to_nse.md#moments-do-not-tell-everything) showed that two beams can have the same density, velocity and pressure as a smooth bell curve. Here we choose the beams so that *every* average the fluid equations need comes out right. Then space and time are made discrete, in such a way that the beams hop from node to node.

The starting point is the [BGK equation](boltzmann_equation.md#a-simpler-collision-term) for a gas at constant temperature $T_0$. We write $c_s^2 = RT_0$, and $\tau_0$ for its relaxation time:

$$
\frac{\partial f}{\partial t} + \boldsymbol{\xi} \cdot \nabla
f = -\frac{1}{\tau_0}\left(f - f^{\mathrm{eq}}\right)
$$

On scales much larger than the mean free path this gas has the pressure $p = c_s^2\rho$ and the viscosity $\nu = c_s^2\tau_0$.

## Which Averages Are Needed

The derivation of the viscous stress used the Maxwellian only under integrals, multiplied by powers of the velocity up to the third:

```math
\int f^{\mathrm{eq}} \, d^3\xi = \rho,
\qquad \int \xi_\alpha f^{\mathrm{eq}} \, d^3\xi = \rho u_\alpha,
\qquad \int \xi_\alpha \xi_\beta f^{\mathrm{eq}} \, d^3\xi = \rho c_s^2
\delta_{\alpha\beta} + \rho u_\alpha u_\beta
```

```math
\int \xi_\alpha\xi_\beta\xi_\gamma f^{\mathrm{eq}} \, d^3\xi = \rho c_s^2(u_\alpha\delta_{\beta\gamma} + u_\beta\delta_{\alpha\gamma} + u_\gamma\delta_{\alpha\beta}) + \rho u_\alpha u_\beta u_\gamma
```

The first three give the Euler equations. The divergence of the fourth produces the viscous stress. A discrete set of velocities that gets these four right is as good as the full Maxwellian, for our purpose.

## A Polynomial Instead of an Exponential

Take one dimension and measure velocities in units of $c_s$, so that $\hat\xi = \xi/c_s$ and $\hat u = u/c_s$. The Maxwellian is a bell curve centred at $\hat u$. Pull out the bell curve centred at zero, $\omega(\hat\xi) = e^{-\hat\xi^2/2}/\sqrt{2\pi}$:

```math
f^{\mathrm{eq}} = \rho\,\omega(\hat\xi)\, e^{\hat\xi\hat u - \hat u^2/2}
\approx \rho\,\omega(\hat\xi)\left[1 + \hat\xi\hat u + \tfrac12\hat u^2\left(\hat\xi^2 - 1\right)\right]
```

The bracket is the Taylor series of the exponential in $\hat u$, up to the second power. For a flow much slower than sound it is an excellent approximation. In fact it is better than a Taylor series has any right to be. The polynomials $1$, $\hat\xi$, $\hat\xi^2 - 1$ and so on are the *Hermite polynomials*. They are orthogonal: the integral of $\omega$ times the product of two different ones is zero. A term with $\hat\xi^3$ that we left out can therefore not contribute to an average with $1$, $\hat\xi$ or $\hat\xi^2$. The truncated form has *exactly* the density, momentum and momentum flux of the Maxwellian. Only the third moment is damaged. It loses the piece $\rho u_\alpha u_\beta u_\gamma$, which is smaller than the rest by a factor $\mathrm{Ma}^2$.

The same argument in several dimensions gives (Shan, Yuan and Chen, 2006)

```math
f^{\mathrm{eq}} \approx \rho\, \omega(\hat{\boldsymbol{\xi}})
\left[1 + \hat{\boldsymbol{\xi}} \cdot \hat{\mathbf{u}} +
\frac{1}{2}\left((\hat{\boldsymbol{\xi}} \cdot
\hat{\mathbf{u}})^2 - |\hat{\mathbf{u}}|^2\right)\right]
```

## Three Velocities Are Enough

Every average we need is now an integral of $\omega$ times a polynomial. The bracket has degree 2, the averages multiply it by at most degree 3, so the degree is at most 5. And integrals of polynomials can be replaced by sums without any error. We want points $\hat\xi_i$ and weights $w_i$ such that

```math
\int \omega(\hat\xi)\,\hat\xi^n\, d\hat\xi = \sum_i w_i\,\hat\xi_i^n
\qquad \text{for } n = 0, \dots, 5
```

Try one point at rest with weight $w_0$ and two at $\pm a$ with weight $w_1$. The odd powers cancel by symmetry. The even moments of the bell curve are $1$, $1$ and $3$, for $n = 0$, $2$ and $4$. So

$$
w_0 + 2w_1 = 1,
\qquad 2w_1a^2 = 1,
\qquad 2w_1a^4 = 3
$$

Dividing the third by the second gives $a^2 = 3$. Then $w_1 = 1/6$ and $w_0 = 2/3$. This is the three-point *Gauss–Hermite rule*. The three velocities are $0$ and $`\pm\sqrt3\,c_s`$.

To make the moving populations land on nodes, the speed $`\sqrt3\,c_s`$ must be one grid spacing per time step. That fixes the speed of sound of the lattice:

$$
c_s = \frac{1}{\sqrt{3}} \frac{\Delta x}{\Delta t},
\qquad c_s^2 = \frac{1}{3} \quad \text{in lattice units}
$$

The famous $1/3$ is not a property of any fluid. It comes from the fourth moment of a bell curve. Lattice units, $\Delta x = \Delta t = 1$, are used from here on where nothing else is said.

The populations are the truncated Maxwellian sampled at the points, with the weight $w_i$ in place of $\omega$:

$$
f_i^{\mathrm{eq}} = w_i \rho
\left[1 + \frac{\mathbf{c}_i \cdot \mathbf{u}}{c_s^2} +
\frac{(\mathbf{c}_i \cdot \mathbf{u})^2}{2c_s^4} -
\frac{\mathbf{u} \cdot \mathbf{u}}{2c_s^2}\right]
$$

**Check.** Take $\rho = 1$ and $u = 0.1$ on the three-velocity lattice. The rest population is $\frac23(1 - 0.015) = 0.6567$. The other two are $\frac16(1 \pm 0.3 + 0.045 - 0.015) = 0.2217$ and $0.1217$. The sum is $1.0000$, the momentum $0.2217 - 0.1217 = 0.1000$, and the momentum flux $0.2217 + 0.1217 = 0.3433 = \frac13 + 0.1^2$. All three are exact.

![The truncated equilibrium against the Maxwellian at Mach 0.3 and 1.5, and the three populations against the Mach number](../../../scripts/plots/lattice_velocity_sets/discrete_equilibrium.png)

The figure shows what the truncation does. At Mach 0.3 the polynomial and the bell curve cannot be told apart. At Mach 1.5 the polynomial is hopeless and even goes negative, and so does the population at rest, which crosses zero at $\mathrm{Ma} = \sqrt2 = 1.41$. A negative amount of mass is a sign that the picture of a gas no longer applies. Practical runs stay below $\mathrm{Ma} \approx 0.2$, where the lost term is a few percent of the viscous stress at most.

## Velocity Sets

In two dimensions use the rule once for each direction. The nine pairs $(c_x, c_y)$ with $c_x, c_y \in \lbrace-1, 0, 1\rbrace$ form **D2Q9**: 2 dimensions, 9 velocities. The weights are products: $\frac23\cdot\frac23 = \frac49$ for rest, $\frac16\cdot\frac23 = \frac19$ along the axes and $\frac16\cdot\frac16 = \frac1{36}$ on the diagonals. In three dimensions the same recipe gives D3Q27. Some of its velocities can be left out without spoiling the averages we need, which leads to two smaller sets.

| Lattice | Velocity groups (lattice units) | Number | Weight $w_i$ |
| --- | --- | --- | --- |
| D1Q3 | $0$; $\pm 1$ | 1; 2 | 2/3; 1/6 |
| D2Q9 | $(0,0)$; $(\pm 1, 0), (0, \pm 1)$; $(\pm 1, \pm 1)$ | 1; 4; 4 | 4/9; 1/9; 1/36 |
| D3Q15 | rest; face neighbours $(\pm 1, 0, 0), \ldots$; corners $(\pm 1, \pm 1, \pm 1)$ | 1; 6; 8 | 2/9; 1/9; 1/72 |
| D3Q19 | rest; face neighbours; edge neighbours $(\pm 1, \pm 1, 0), \ldots$ | 1; 6; 12 | 1/3; 1/18; 1/36 |
| D3Q27 | rest; faces; edges; corners | 1; 6; 12; 8 | 8/27; 2/27; 1/54; 1/216 |

![The D2Q9 and D3Q19 velocity sets, one streaming step and the reflection at a wall](../../../scripts/plots/lattice_velocity_sets/lattice_velocity_sets.png)

The numbering of D2Q9 in this figure is used throughout these notes. D3Q19 is the usual choice in three dimensions. D3Q27 needs 40% more memory and is preferred for turbulent flow and for some advanced collision rules.

### Why the Diagonals Are There

All these sets satisfy the same conditions on their weights:

```math
\sum_i w_i = 1, \qquad \sum_i w_i c_{i\alpha} = 0, \qquad \sum_i w_i c_{i\alpha} c_{i\beta} = c_s^2 \delta_{\alpha\beta}, \qquad \sum_i w_i c_{i\alpha} c_{i\beta} c_{i\gamma} = 0
```

```math
\sum_i w_i c_{i\alpha} c_{i\beta} c_{i\gamma} c_{i\delta} = c_s^4 \left(\delta_{\alpha\beta}\delta_{\gamma\delta} + \delta_{\alpha\gamma}\delta_{\beta\delta} + \delta_{\alpha\delta}\delta_{\beta\gamma}\right)
```

The last one decides about friction, since it is what makes the viscous stress the same in all directions. For D2Q9 it demands $\sum w_ic_x^4 = 3c_s^4 = \frac13$ and $\sum w_ic_x^2c_y^2 = c_s^4 = \frac19$. The sums are $\frac29 + \frac4{36} = \frac13$ and $\frac4{36} = \frac19$. Both hold.

Now remove the diagonals. A lattice with five velocities can still have the right density, momentum and pressure. But $c_xc_y$ is zero for all its velocities, so the second sum is zero whatever the weights.

![Measured viscosity of a shear wave against its direction, for nine and five velocities](../../../scripts/algorithms/lbm_taylor_green_decay/lbm_velocity_set_isotropy.png)

The figure measures the consequence with shear waves that cross the lattice at different angles. With nine velocities the viscosity is within about 1% of the theory in every direction. With five it depends on the angle $\theta$ as $\frac32\sin^2 2\theta$. A wave along an axis feels no friction at all, one at 45 degrees feels half too much. This lattice does not simulate a fluid.

## Integration Along Characteristics

With the velocities fixed, the BGK equation becomes one equation for each population:

$$
\frac{\partial f_i}{\partial t} + \mathbf{c}_i \cdot \nabla f_i = \Omega_i,
\qquad \Omega_i = -\frac{1}{\tau_0}\left(f_i - f_i^{\mathrm{eq}}\right) + F_i
$$

Here $F_i$ stands for the effect of a body force $\mathbf{F}$ per volume. The same expansion applied to the acceleration term of the Boltzmann equation gives

```math
F_i = w_i\left[\frac{\mathbf{c}_i - \mathbf{u}}{c_s^2} +
\frac{(\mathbf{c}_i \cdot \mathbf{u})\,\mathbf{c}_i}{c_s^4}\right] \cdot \mathbf{F}
```

It adds no mass and exactly the momentum $\mathbf{F}$: $\sum_i F_i = 0$ and $\sum_i \mathbf{c}_i F_i = \mathbf{F}$.

Any method for partial differential equations could take over now. The lattice Boltzmann method does something neater. Travel along with the population. An observer moving with velocity $\mathbf{c}_i$ sees only an ordinary differential equation in time, whose integral over one step is

```math
f_i(\mathbf{x} + \mathbf{c}_i\Delta t, t + \Delta t) -
f_i(\mathbf{x}, t) = \int_0^{\Delta t} \Omega_i(\mathbf{x} + \mathbf{c}_i s, t + s) \,
ds
```

The left side is exact. Since $\mathbf{c}_i\Delta t$ leads from node to node, no interpolation is needed and streaming causes none of the [numerical diffusion](../fvm/convection_schemes.md) that plagues other schemes for convection. The only approximation is the integral on the right.

Taking $\Omega_i$ at the start of the step would be first-order accurate. The trapezoidal rule, the average of start and end, is second-order accurate, but the end value contains the unknown new populations. He, Shan and Doolen (1998) removed that difficulty with a change of variables. Define

$$
\bar{f}_i = f_i - \frac{\Delta t}{2}\Omega_i
$$

and move the end value of the trapezoidal rule to the left side. The left side then becomes $\bar f_i$ at the new place and time, and the right side is $`f_i + \frac{\Delta t}{2}\Omega_i = \bar f_i + \Delta t\,\Omega_i`$ at the old one:

```math
\bar{f}_i(\mathbf{x} + \mathbf{c}_i\Delta t, t + \Delta t) = \bar{f}_i(\mathbf{x}, t) + \Delta t\,\Omega_i(\mathbf{x}, t)
```

Nothing implicit is left. It remains to write $\Omega_i$ in terms of $\bar f_i$. From the definition, $`\bar f_i - f_i^{\mathrm{eq}} = \left(1 + \frac{\Delta t}{2\tau_0}\right)(f_i - f_i^{\mathrm{eq}}) - \frac{\Delta t}{2}F_i`$. Solving for $f_i - f_i^{\mathrm{eq}}$ and inserting it gives the **lattice Boltzmann equation**

```math
\bar{f}_i(\mathbf{x} + \mathbf{c}_i\Delta t, t + \Delta t) = \bar{f}_i(\mathbf{x}, t) -
\frac{\Delta t}{\tau}\left[\bar{f}_i(\mathbf{x}, t) - f_i^{\mathrm{eq}}(\mathbf{x},
t)\right] + \left(1 - \frac{\Delta t}{2\tau}\right)\Delta t\, F_i
```

with

$$
\tau = \tau_0 + \frac{\Delta t}{2}
\qquad \Longrightarrow
\qquad \nu = c_s^2 \tau_0 = c_s^2\left(\tau - \frac{\Delta t}{2}\right)
$$

A code stores only $\bar f_i$, and from now on we drop the bar.

### What Half a Time Step Does

The shift looks like a technicality, but it is the reason the method is useful. Consider a population that is $1$ away from equilibrium. The exact equation reduces the distance in one step to $e^{-1/\tau_0}$. The lattice reduces it to

$$
1 - \frac1\tau = \frac{\tau_0 - \frac12}{\tau_0 + \frac12}
$$

For $\tau_0 = 1$ these are $0.368$ and $0.333$: a fair copy. For $\tau_0 = 0.1$ the exact value is $0.00005$ and the lattice gives $-0.667$. The population jumps to the other side of equilibrium. That is no longer an accurate description of the relaxation, yet the viscosity is still right. The method can therefore run at viscosities far below $c_s^2\Delta t$, with time steps much longer than the collision time. The price shows up when $\tau_0 \to 0$. The factor tends to $-1$, disturbances flip sign at every step and hardly decay, and [the scheme becomes unstable](lattice_boltzmann_algorithm.md#when-the-collision-blows-up).

Does the viscosity really come out as $c_s^2(\tau - \frac12)$? Decaying vortices give a clean test, because their kinetic energy falls as $e^{-4\nu k^2t}$ for wavenumber $k$ in both directions.

![Decay of Taylor–Green vortices on the lattice: fields, energy, measured viscosity and its error](../../../scripts/algorithms/lbm_taylor_green_decay/lbm_taylor_green_decay.png)

The measured viscosity lies on the shifted line. At $\tau = 0.6$, forgetting the shift would give a viscosity six times too large. The remaining error is 0.3% at $\tau = 1$ and 2.9% at $\tau = 2$ on a $32 \times 32$ lattice. It falls by a factor of four when the number of nodes per side is doubled, as a second-order scheme should.

The change of variables has one more consequence that is easy to overlook. The sum $\sum_i\mathbf{c}_i\bar f_i$ is not quite the momentum. It lags behind by half a time step of force, so the velocity must be computed from

$$
\rho\mathbf{u} = \sum_i \mathbf{c}_i \bar f_i + \frac{\Delta t}{2}\mathbf{F}
$$

Together with the factor in front of $F_i$ this is the [forcing scheme of Guo, Zheng and Shi](lattice_boltzmann_algorithm.md#body-forces).

## What Was Lost on the Way

| Step | Replacement | Kept exactly | Error |
| --- | --- | --- | --- |
| Equilibrium | polynomial of degree 2 | density, momentum, momentum flux | $O(\mathrm{Ma}^3)$ in the viscous stress |
| Velocities | three per direction | averages up to degree 5 | heat flux, rarefied-gas effects |
| Space and time | hops between nodes, trapezoidal rule | streaming, mass, momentum | $O(\Delta x^2)$, $O(\Delta t^2)$ |

The second line explains why the standard lattices cannot handle temperature. The energy flux needs higher averages than three velocities per direction can deliver. Thermal and supersonic models use larger velocity sets or a second set of populations.

## Related Scripts

- [Lattice Velocity Sets](../../../scripts/plots/lattice_velocity_sets/): draws the velocity sets, checks their moment conditions and compares the discrete equilibrium with the Maxwellian.
- [LBM Taylor–Green Decay](../../../scripts/algorithms/lbm_taylor_green_decay/): measures the viscosity of the scheme, and its dependence on direction with nine and with five velocities.
- [LBM Poiseuille Validation](../../../scripts/algorithms/lbm_poiseuille_validation/): applies the scheme with a body force and compares it with the exact channel flow.
- [Lattice Boltzmann Cylinder Flow Simulation](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/): simulates 2D flow past a circular cylinder with the lattice Boltzmann method (D2Q9 lattice, BGK collision operator) and animates the velocity magnitude and the vorticity with Matplotlib.
- [Maxwell-Boltzmann Speed Distribution of N₂ Molecules](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/): plots the Maxwell-Boltzmann speed distribution of nitrogen (N₂) molecules at 300 K, 600 K, 900 K and 1200 K, and marks the most probable, mean and root-mean-square speed on each curve.

## Exercises

**Exercise 1.** A D2Q9 simulation uses $\Delta x = 1$ mm and $\Delta t = 0.1$ ms. How many distinct particle speeds does the set contain, what are they in m/s, and what is the speed of sound of the simulated fluid?

<details>
<summary>Answer</summary>

The lattice speed is $c = \Delta x/\Delta t = 10^{-3}/10^{-4} = 10$ m/s. The set has three distinct speeds: 0 for the rest population, $c = 10$ m/s for the four axis directions and $`\sqrt{2}\,c \approx 14.14`$ m/s for the four diagonals. The speed of sound is $c_s = c/\sqrt{3} \approx 5.77$ m/s. The simulated fluid is far more compressible than air or water, which is acceptable only as long as the flow speed stays well below 5.77 m/s.

</details>

**Exercise 2.** The three-point rule is exact up to degree 5. Compute both sides for degree 6, where the moment of the bell curve is 15. Then explain why the missing piece does not matter for the Navier–Stokes equations at constant temperature, but does for the heat flux.

<details>
<summary>Answer</summary>

The sum is $2 \times \frac16 \times (\sqrt3)^6 = 9$, not 15. At constant temperature the averages needed are of degree 3 at most and the equilibrium is $\omega$ times a polynomial of degree 2, so the integrands never exceed degree 5. The diffusion of heat follows from the average of $|\boldsymbol{\xi}|^2\xi_\alpha\xi_\beta$, which is of degree 4. Multiplied by an equilibrium of degree 2 that is already degree 6, and the rule fails.

</details>

**Exercise 3.** Verify that D3Q19 contains one rest velocity, 6 velocities of length 1 and 12 of length $\sqrt{2}$ (lattice units), and that with weights $1/3$, $1/18$ and $1/36$ it satisfies $\sum_i w_i = 1$ and $\sum_i w_i c_{i\alpha} c_{i\beta} = \frac{1}{3}\delta_{\alpha\beta}$.

<details>
<summary>Answer</summary>

The face neighbours $\pm\mathbf{e}_x, \pm\mathbf{e}_y, \pm\mathbf{e}_z$ have squared length 1, and the twelve edge neighbours have exactly two entries equal to $\pm 1$, so squared length 2. Every vector appears together with its negative, so the odd moments vanish.

The weights sum to $1/3 + 6/18 + 12/36 = 1$.

For $\alpha = \beta = x$: the face vectors $\pm\mathbf{e}_x$ contribute $2 \times 1/18 = 1/9$. The edge vectors with a nonzero $x$ entry are $(\pm 1, \pm 1, 0)$ and $(\pm 1, 0, \pm 1)$, eight vectors contributing $8 \times 1/36 = 2/9$. The total is $1/3$, and $y$ and $z$ give the same by symmetry.

For $\alpha = x$, $\beta = y$: only $(\pm 1, \pm 1, 0)$ contribute. $(1,1,0)$ and $(-1,-1,0)$ give $+1/36$ each, while $(1,-1,0)$ and $(-1,1,0)$ give $-1/36$ each, so the sum is zero.

</details>

**Exercise 4.** Using $\bar f_i = f_i - \frac{\Delta t}{2}\Omega_i$ with $\Omega_i = -(f_i - f_i^{\mathrm{eq}})/\tau_0 + F_i$, show that $\sum_i \bar f_i = \rho$ and $`\sum_i \mathbf{c}_i \bar f_i = \rho\mathbf{u} - \mathbf{F}\Delta t/2`$. A fluid with $`\rho = 1`$ feels a force density $`F_x = 10^{-4}`$ (lattice units). If a code reports $`\sum_i c_{ix}\bar f_i/\rho`$ as the velocity, how large is its error?

<details>
<summary>Answer</summary>

$f_i^{\mathrm{eq}}$ has the same $\rho$ and $\rho\mathbf{u}$ as $f_i$, so $\sum_i \Omega_i = \sum_i F_i = 0$ and $\sum_i \mathbf{c}_i\Omega_i = \sum_i \mathbf{c}_i F_i = \mathbf{F}$. Hence $\sum_i \bar f_i = \rho$ and $\sum_i \mathbf{c}_i \bar f_i = \rho\mathbf{u} - \frac{\Delta t}{2}\mathbf{F}$.

The reported velocity is therefore too low by $F_x\Delta t/(2\rho) = 5 \times 10^{-5}$ at every time step, whatever the flow history. In a body-force-driven channel with $u_{\max} = 0.01$ this is a 0.5% error. If the same velocity is also used in $f_i^{\mathrm{eq}}$ and $F_i$, the scheme is no longer the second-order forcing of Guo et al. (2002).

</details>

## References

- X. He and L.-S. Luo, "Theory of the lattice Boltzmann method: From the Boltzmann equation to the lattice Boltzmann equation", *Physical Review E* 56(6), 6811–6817, 1997.
- X. He, X. Shan and G. D. Doolen, "Discrete Boltzmann equation model for nonideal gases", *Physical Review E* 57(1), R13–R16, 1998.
- X. Shan, X.-F. Yuan and H. Chen, "Kinetic theory representation of hydrodynamics: a way beyond the Navier–Stokes equation", *Journal of Fluid Mechanics* 550, 413–441, 2006.
- Y. H. Qian, D. d'Humières and P. Lallemand, "Lattice BGK models for Navier-Stokes equation", *Europhysics Letters* 17(6), 479–484, 1992.
- Z. Guo, C. Zheng and B. Shi, "Discrete lattice effects on the forcing term in the lattice Boltzmann method", *Physical Review E* 65, 046308, 2002.
- T. Krüger, H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva and E. M. Viggen, *The Lattice Boltzmann Method: Principles and Practice*, Springer, 2017.
- S. Succi, *The Lattice Boltzmann Equation for Fluid Dynamics and Beyond*, Oxford University Press, 2001.
