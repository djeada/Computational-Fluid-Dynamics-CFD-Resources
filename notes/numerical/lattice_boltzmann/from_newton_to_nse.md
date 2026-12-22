# From Newton to Navier–Stokes

A cubic millimetre of air holds $2.5\times10^{16}$ molecules. Each obeys Newton's laws, and in principle that settles everything about the flow. In practice nobody could write down the starting positions, let alone compute the motion. And nobody wants to: an engineer asks for the density, the velocity and the pressure, three smooth fields.

How can so much detail be thrown away without losing the flow? This note follows the reduction in steps, from the molecules to a function that counts how many of them have which velocity, and from that function to the familiar fields. The middle step is the one that matters for the lattice Boltzmann method, because that is the level at which it works.

## When Does a Density Exist?

Density is mass divided by volume. To measure it at a point, draw a small box around the point, count the molecules and divide. The answer depends on the box.

![Density counted in boxes of growing size: random scatter in small boxes, a plateau, and a drift when the box is as large as the flow](../../../scripts/algorithms/kinetic_gas_relaxation/averaging_volume.png)

The figure simulates this measurement in air whose density varies by $`\pm50\%`$ over one millimetre, at a crest. In a box a few nanometres wide the result is pure luck: it may hold no molecule or three. In a box of a millimetre the count is steady, but it averages the crest and the trough together. In between lies a wide range where the answer does not depend on the box. That plateau is what we call the density.

The scatter is easy to estimate. Air at $293\ \text{K}$ and one atmosphere contains

```math
n = \frac{p}{k_B T} = \frac{101\,325}{1.381\times10^{-23}\times293} = 2.50\times10^{25}\ \text{molecules per m}^3
```

where $k_B$ is Boltzmann's constant. A box of side $10\ \mu\text{m}$ holds $N = 2.5\times10^{10}$ of them. The number of independent molecules in a box fluctuates by about $\sqrt N$, a relative error of $1/\sqrt N = 6\times10^{-6}$. A box of $10\ \text{nm}$ holds only 25, and its error is 20%.

For a gas there is a second requirement. To speak of a local *equilibrium* the box must also be much larger than the mean free path $\lambda = 66\ \text{nm}$, so that molecules collide many times before they leave it. Together,

$$
\lambda \ll \ell_{\mathrm{box}} \ll L
$$

In a one-millimetre flow a box of $10\ \mu\text{m}$ satisfies both sides with a factor of about 100 or more. In a one-micrometre channel there is no such box, because $L/\lambda$ is only 15.

## Counting Velocities Too

The density says how much mass there is at a point. It says nothing about how the molecules move, and their motion is what carries momentum and heat. So count again, but sort the molecules by velocity. The **distribution function** $f(\mathbf{x}, \boldsymbol{\xi}, t)$ is defined by

```math
f(\mathbf{x}, \boldsymbol{\xi}, t)\; d^3x\, d^3\xi = \text{mass in the volume } d^3x
\text{ at } \mathbf{x} \text{ with velocity within } d^3\xi \text{ of } \boldsymbol{\xi}
```

It is a density in a space of six dimensions, three of position and three of velocity, with units $`\text{kg}\,\text{s}^3/\text{m}^6`$. Some books count molecules instead of mass. Their $f$ is smaller by the mass $m$ of a molecule.

Summing over all velocities must give back the density, and the other fields come from similar sums. This is easiest to see in one dimension.

![The velocity distribution of nitrogen at rest, in a wind, and heated, and two distributions that share density, velocity and pressure](../../../scripts/algorithms/kinetic_gas_relaxation/distribution_moments.png)

The left panel shows one velocity component of nitrogen in equilibrium. Three features can be read off:

- the *area* under the curve is the density;
- the *centre* of the curve is the flow velocity. A gale of $100\ \text{m/s}$ shifts the curve by an amount that is small beside its width;
- the *width* is the temperature. The standard deviation is $\sqrt{RT} = 298\ \text{m/s}$ at $300\ \text{K}$, with the specific gas constant $R = 297\ \text{J/(kg K)}$.

Air at rest is therefore a violent affair that happens to cancel out. The distribution of the *speed* $|\boldsymbol{\xi}|$, over all directions, looks different because it cannot be negative:

![Maxwell–Boltzmann distribution of the molecular speed of nitrogen at four temperatures](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/probability_distribution_function.png)

### The Fields as Moments

Area, centre and width are the first three **moments** of $f$, that is, integrals of $f$ multiplied by powers of the velocity. In three dimensions, with $\mathbf{v} = \boldsymbol{\xi} - \mathbf{u}$ for the velocity relative to the flow,

| Field | Moment | Power of velocity |
| --- | --- | --- |
| Density | $`\rho = \int f \, d^3\xi`$ | 0 |
| Momentum | $`\rho \mathbf{u} = \int \boldsymbol{\xi} f \, d^3\xi`$ | 1 |
| Pressure tensor | $`\mathbf{P} = \int \mathbf{v}\mathbf{v} f \, d^3\xi`$ | 2 |
| Internal energy | $`\rho e = \frac{1}{2}\int \lvert\mathbf{v}\rvert^2 f \, d^3\xi`$ | 2 |
| Heat flux | $`\mathbf{q} = \frac{1}{2}\int \mathbf{v} \lvert\mathbf{v}\rvert^2 f \, d^3\xi`$ | 3 |

Why is the second moment a pressure? Imagine a plane across the gas, moving with the flow. Molecules with velocity component $v_x$ cross it at the rate $v_x f$ per unit area, and each unit of mass brings the momentum $v_x$ with it. The momentum carried across is the integral of $v_x \cdot v_x f$. Momentum per area and time is a force per area. Pressure *is* the momentum carried by thermal motion.

For a monatomic gas the temperature is defined by $e = \frac32RT$. The mean normal pressure is then

```math
p = \frac13\left(P_{xx} + P_{yy} + P_{zz}\right) = \frac23\rho e = \rho RT
```

the ideal-gas law. The rest of $\mathbf{P}$ is the viscous stress with its sign reversed, $\boldsymbol{\sigma} = -(\mathbf{P} - p\mathbf{I})$.

### Moments Do Not Tell Everything

**Example.** Take a strange gas made of two beams: $\rho_1 = 0.6\ \text{kg/m}^3$ moving at $300\ \text{m/s}$ and $\rho_2 = 0.4\ \text{kg/m}^3$ at $-200\ \text{m/s}$. Its moments are

$$
\rho = 1.0\ \text{kg/m}^3,
\qquad u = \frac{0.6\times300 - 0.4\times200}{1.0} = 100\ \text{m/s}
$$

```math
P_{xx} = 0.6\,(300 - 100)^2 + 0.4\,(-200 - 100)^2 = 24\,000 +
36\,000 = 60\,000\ \text{Pa}
```

The smooth curve in the right panel above has exactly the same density, velocity and pressure. A pressure gauge could not tell the two apart. The next moment does: the beams carry a flux of energy, $`\frac12\left[0.6\,(200)^3 + 0.4\,(-300)^3\right] = -3.0\times10^6\ \text{W/m}^2`$, and the symmetric curve carries none.

This cuts both ways. Knowing a few moments is not enough to know $f$. But if we *only* need a few moments, many different $f$ will serve, including one that consists of a handful of beams. The lattice Boltzmann method is built on that remark. It keeps nine beams and arranges them so that the moments up to the pressure tensor come out right.

## The Chain of Descriptions

Now return to the $6N$ equations of Newton for $N$ molecules. The way down to the fields has four levels.

**Newton.** All positions and all velocities. Exact, reversible in time, and out of reach.

**Liouville.** Give up knowing the state. Follow the probability of every possible state of all $N$ molecules, a function of $6N$ variables. Its equation is still exact and is even linear, but nothing has been saved yet.

**Boltzmann.** Integrate over all molecules but one. What remains is $f(\mathbf{x}, \boldsymbol{\xi}, t)$. There is a catch: collisions involve two molecules, so the equation for one needs the joint distribution $f_2$ of two, the equation for two needs three, and so on. This chain is named BBGKY after Bogoliubov, Born, Green, Kirkwood and Yvon. Boltzmann cut it with a physical assumption called **molecular chaos**. In a dilute gas two molecules that are about to collide have never met before, so their velocities are independent:

```math
f_2(\boldsymbol{\xi}, \boldsymbol{\xi}_\star) \approx f(\boldsymbol{\xi})\, f(\boldsymbol{\xi}_\star)
```

This product is where the nonlinearity comes from, and also the direction of time. "Before the collision" enters the equation, "after" does not.

How dilute is air? The mean spacing between molecules is $n^{-1/3} = 3.4\ \text{nm}$, about nine times the molecular diameter, and the mean free path is about 20 times the spacing. The assumption is good. In water the molecules touch, and the Boltzmann equation does not apply.

**Navier–Stokes.** If collisions are frequent, $f$ is never far from its equilibrium shape, which is fixed by $\rho$, $\mathbf{u}$ and $T$ alone. Six dimensions shrink to three. The condition is a small Knudsen number, $\mathrm{Kn} = \lambda/L \ll 1$.

| Level | Unknown | Variables besides time | What was assumed to get here |
| --- | --- | --: | --- |
| Newton | $\mathbf{x}_k$, $\boldsymbol{\xi}_k$ of every molecule | none |  |
| Liouville | probability of the whole state | $6N$ | nothing; only the question has changed |
| Boltzmann | $f(\mathbf{x}, \boldsymbol{\xi}, t)$ | 6 | dilute gas, molecular chaos |
| Navier–Stokes | $\rho$, $\mathbf{u}$, $T$ | 3 | $\mathrm{Kn} \ll 1$ |

## The Closure Problem

Multiply the equation for $f$ by $1$, $\boldsymbol{\xi}$ and $\frac12|\boldsymbol{\xi}|^2$ and integrate over velocity. The results are the conservation laws of mass, momentum and energy ([the next note](boltzmann_equation.md#collision-invariants-and-conservation-laws) does this). The momentum flux that appears in them is the full second moment. Split it with $\boldsymbol{\xi} = \mathbf{u} + \mathbf{v}$:

```math
\int \boldsymbol{\xi}\boldsymbol{\xi} f \, d^3\xi = \rho\mathbf{u}\mathbf{u} +
\mathbf{P}
```

because the mixed terms contain $`\int \mathbf{v} f\,d^3\xi = 0`$. The first part is momentum carried by the flow, the second momentum carried by thermal motion.

These laws hold for any $f$, near equilibrium or not, but they are not closed. The equation for each moment contains the next one: density needs momentum, momentum needs the pressure tensor, energy needs the heat flux. Continuum mechanics stops the chain by measurement. It postulates that stress is proportional to the velocity gradient, looks up $\mu$ in a table, and does the same for heat conduction. Kinetic theory can *derive* both laws and both coefficients from the collisions. That is the subject of [The Boltzmann Equation](boltzmann_equation.md).

## Two Roads to the Lattice

Historically the lattice Boltzmann method did not start from the Boltzmann equation. In 1986 Frisch, Hasslacher and Pomeau let particles hop on a hexagonal lattice, with at most one particle per direction and collision rules that conserve mass and momentum. On large scales this toy gas obeyed the Navier–Stokes equations. It was exact in integer arithmetic but noisy: like the small boxes above, a node with six possible particles says little about the mean. McNamara and Zanetti (1988) replaced the particles by their average numbers, and the noise was gone.

Later He and Luo (1997) showed that the scheme can also be obtained from the Boltzmann equation by discretising velocity, space and time. This second road explains where the velocities and weights come from, and it is the one taken in [From Boltzmann to Lattice Boltzmann](from_boltzmann_to_lattice_boltzmann.md).

## Related Scripts

- [Kinetic Gas Relaxation](../../../scripts/algorithms/kinetic_gas_relaxation/): simulates the counting experiment and draws the distributions of this note.
- [Maxwell-Boltzmann Speed Distribution of N₂ Molecules](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/): plots the Maxwell-Boltzmann speed distribution of nitrogen (N₂) molecules at 300 K, 600 K, 900 K and 1200 K, and marks the most probable, mean and root-mean-square speed on each curve.
- [Microscopic vs. Macroscopic View of a Fluid](../../../scripts/plots/microscopic_view/): shows when a crowd of molecules can be treated as a continuous fluid, by counting the molecules of air in boxes of growing size.

## Exercises

**Exercise 1.** In a vacuum chamber at $0.1\ \text{Pa}$ and $293\ \text{K}$, find the number density, the number of molecules in a cube of side $10\ \mu\text{m}$, and the relative fluctuation of that number. The mean free path of nitrogen is then $6.7\ \text{cm}$. Is there a sensible averaging volume for a flow of size $0.3\ \text{m}$?

<details>
<summary>Answer</summary>

$`n = 0.1/(1.381\times10^{-23}\times293) = 2.47\times10^{19}\ \text{m}^{-3}`$. The cube holds $`2.47\times10^{19}\times10^{-15} = 2.5\times10^4`$ molecules, and their number fluctuates by $`1/\sqrt{2.5\times10^4} = 0.6\%`$. Counting is not the problem. The mean free path is: a box much larger than $6.7\ \text{cm}$ and much smaller than $30\ \text{cm}$ does not exist. A density can be measured, but the gas is not in local equilibrium. With $\mathrm{Kn} = 0.22$ it needs the Boltzmann equation.

</details>

**Exercise 2.** Three beams have densities $0.5$, $1.0$ and $0.5\ \text{kg/m}^3$ and velocities $-400$, $0$ and $400\ \text{m/s}$. Find $\rho$, $u$ and $P_{xx}$. Which temperature has the same pressure for nitrogen ($R = 296.8\ \text{J/(kg K)}$)? Is the energy flux zero?

<details>
<summary>Answer</summary>

$\rho = 2.0\ \text{kg/m}^3$ and $u = 0$ by symmetry. $`P_{xx} = 2\times0.5\times400^2 = 160\,000`$ Pa. Setting $`P_{xx} = \rho RT`$ gives $`T = 160\,000/(2\times296.8) = 270`$ K. The energy flux $`\frac12\int v^3 f\,dv`$ vanishes, because the beams at $\pm400$ cancel. A symmetric set of three beams can thus copy a gas at rest up to the third moment. This is the idea of the D1Q3 lattice.

</details>

**Exercise 3.** Show that $`\int (\boldsymbol{\xi} - \mathbf{u}) f \, d^3\xi = 0`$, and use it to prove $`\int \boldsymbol{\xi}\boldsymbol{\xi} f \, d^3\xi = \rho\mathbf{u}\mathbf{u} + \mathbf{P}`$.

<details>
<summary>Answer</summary>

$`\int (\boldsymbol{\xi} - \mathbf{u}) f \, d^3\xi = \rho\mathbf{u} - \mathbf{u}\rho = 0`$ by the definitions of density and momentum. Expand $`\boldsymbol{\xi}\boldsymbol{\xi} = (\mathbf{u} + \mathbf{v})(\mathbf{u} + \mathbf{v}) = \mathbf{u}\mathbf{u} + \mathbf{u}\mathbf{v} + \mathbf{v}\mathbf{u} + \mathbf{v}\mathbf{v}`$ and integrate against $f$. The two mixed terms contain $`\int\mathbf{v}f\,d^3\xi = 0`$ and vanish, leaving $\rho\mathbf{u}\mathbf{u} + \mathbf{P}$.

</details>

**Exercise 4.** For the Maxwellian $`f = \rho\,(2\pi RT)^{-3/2} \exp(-\lvert\mathbf{v}\rvert^2/(2RT))`$, show that $\rho e = \frac{3}{2}\rho RT$ and $\mathbf{q} = 0$. Evaluate $e$ and $p$ for argon ($R = 208.1$ J/(kg K)) at $T = 300$ K and $\rho = 1.6$ kg/m³.

<details>
<summary>Answer</summary>

The Maxwellian factorises into three one-dimensional Gaussians in $v_x$, $v_y$, $v_z$, each with variance $RT$. Hence $`\int v_\alpha^2 f \, d^3\xi = \rho RT`$ and $`\rho e = \frac{1}{2}(3\rho RT)`$. The heat-flux integrand $v_\alpha \lvert\mathbf{v}\rvert^2 f$ is odd in $v_\alpha$, so $\mathbf{q} = 0$: a gas in local equilibrium conducts no heat, and heat conduction, like viscosity, comes from the departure from equilibrium.

For argon, $e = 1.5 \times 208.1 \times 300 \approx 9.36 \times 10^4$ J/kg and $p = 1.6 \times 208.1 \times 300 \approx 9.99 \times 10^4$ Pa.

</details>

## References

- S. Chapman and T. G. Cowling, *The Mathematical Theory of Non-Uniform Gases*, 3rd ed., Cambridge University Press, 1970.
- K. Huang, *Statistical Mechanics*, 2nd ed., Wiley, 1987.
- C. Cercignani, *The Boltzmann Equation and Its Applications*, Springer, 1988.
- U. Frisch, B. Hasslacher and Y. Pomeau, "Lattice-gas automata for the Navier-Stokes equation", *Physical Review Letters* 56(14), 1505–1508, 1986.
- G. R. McNamara and G. Zanetti, "Use of the Boltzmann equation to simulate lattice-gas automata", *Physical Review Letters* 61(20), 2332–2335, 1988.
- X. He and L.-S. Luo, "Theory of the lattice Boltzmann method: From the Boltzmann equation to the lattice Boltzmann equation", *Physical Review E* 56(6), 6811–6817, 1997.
- T. Krüger, H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva and E. M. Viggen, *The Lattice Boltzmann Method: Principles and Practice*, Springer, 2017.
