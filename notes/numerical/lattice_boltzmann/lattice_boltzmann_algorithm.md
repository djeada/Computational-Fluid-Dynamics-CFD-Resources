# The Lattice Boltzmann Algorithm

The lattice Boltzmann equation fits on one line, and a program for it fits on one page. Most of the thinking goes into the edges of the domain. At a wall some populations should arrive from a place where there is no fluid. What values should they have? And when the viscosity is made small, the collision that worked so well suddenly fills the flow with noise. What can be done?

This note first carries out complete steps by hand. It then treats walls, inlets and forces, always with a check against an exact solution or a conservation law, and ends with the collision rules that go beyond the simplest one. The equation itself was derived in [the previous note](from_boltzmann_to_lattice_boltzmann.md). Lattice units are used throughout: the node spacing and the time step are 1, and $c_s^2 = 1/3$.

## One Step by Hand

Take the smallest lattice there is, with three velocities in one dimension: at rest, to the right, to the left. Five nodes form a ring, so that node 5 is the left neighbour of node 1. The fluid is at rest with density 1, except for the middle node, which has density 1.2. Set $\tau = 1$. Then the collision simply replaces the populations by their equilibrium,

$$
f_0^{\mathrm{eq}} = \tfrac23\rho\left(1 - \tfrac32u^2\right),
\qquad f_{\pm}^{\mathrm{eq}} = \tfrac16\rho\left(1 \pm 3u + 3u^2\right)
$$

At the start $u = 0$, so the middle node holds $0.8$ at rest and $0.2$ in each direction, and all others hold $0.6667$ and $0.1667$ twice.

**Stream.** The rest populations stay. Each right-mover goes one node to the right, each left-mover one to the left:

| Node | 1 | 2 | 3 | 4 | 5 |
| --- | --: | --: | --: | --: | --: |
| at rest | 0.6667 | 0.6667 | 0.8000 | 0.6667 | 0.6667 |
| moving right | 0.1667 | 0.1667 | 0.1667 | **0.2000** | 0.1667 |
| moving left | 0.1667 | **0.2000** | 0.1667 | 0.1667 | 0.1667 |
| density | 1.0000 | 1.0333 | 1.1333 | 1.0333 | 1.0000 |
| velocity | 0 | $-0.0323$ | 0 | 0.0323 | 0 |

The bump spreads, and the fluid beside it flows away from it. No one computed a pressure gradient. The densities still add up to $5.2$ and the momenta to zero.

**Collide and stream again.** At node 4 the new equilibrium, for $\rho = 1.0333$ and $u = 0.0323$, is $0.6878$ at rest, $0.1894$ to the right and $0.1561$ to the left. After the second streaming the densities are $1.0228$, $1.0434$, $1.0677$, $1.0434$, $1.0228$. Their sum is again $5.2$.

That is the entire algorithm. In two dimensions there are nine populations instead of three.

## The Algorithm

The D2Q9 velocities are numbered counter-clockwise: $`\mathbf{c}_0 = (0, 0)`$; $`\mathbf{c}_{1,2,3,4} = (1,0), (0,1), (-1,0), (0,-1)`$; $`\mathbf{c}_{5,6,7,8} = (1,1), (-1,1), (-1,-1), (1,-1)`$. Their weights are $4/9$, $1/9$ and $1/36$. The direction opposite to $i$ is written $\bar\imath$. The equilibrium is

```math
f_i^{\mathrm{eq}}(\rho, \mathbf{u}) = w_i\rho\left[1 + 3\,\mathbf{c}_i \cdot
\mathbf{u} + \frac{9}{2}(\mathbf{c}_i \cdot \mathbf{u})^2 -
\frac{3}{2}|\mathbf{u}|^2\right]
```

```text
f = equilibrium(rho0, u0)                           # nine numbers per node
repeat:
    rho = sum_i f[i]
    u   = (sum_i c[i] * f[i] + F / 2) / rho         # F is the body force, if any
    f*  = f - (f - equilibrium(rho, u)) / tau + (1 - 1 / (2 tau)) * source(u, F)
    for each direction i:
        f[i](x + c[i]) = f*[i](x)                   # stream
    for each population i that arrives at x from outside the fluid:
        f[i](x) = value from a boundary rule
```

The viscosity is set through $\tau = 3\nu + \frac12$. The pressure is $p = \rho/3$. The viscous stress can be read off at each node as well, without differentiating the velocity:

$$
\boldsymbol{\sigma}' = -\left(1 - \frac{1}{2\tau}\right) \sum_i \mathbf{c}_i\mathbf{c}_i
\left(f_i - f_i^{\mathrm{eq}}\right)
$$

This is [the four-lobed distortion](boltzmann_equation.md#how-shear-becomes-stress) of the kinetic theory. The departure from equilibrium *is* the stress. Starting a run with $f = f^{\mathrm{eq}}$ therefore means starting without friction, which causes a short transient.

## Walls

After streaming, a node beside a wall is missing the populations that would have come out of the wall. In D2Q9 there are three of them per node at a straight wall. The no-slip condition supplies only two equations, $u_x = u_y = 0$, so a rule is needed.

### Bounce-Back

The simplest rule is to send each population back where it came from. A population that leaves node $\mathbf{x}_b$ towards the wall travels half a link, turns round, and is back after one step:

$$
f_{\bar\imath}(\mathbf{x}_b, t + 1) = f_i^\star(\mathbf{x}_b, t)
$$

where the star marks the value after the collision. The wall lies halfway between the last fluid node and the first solid one, which gives the scheme its name, *half-way bounce-back*.

**Example.** Below a node lies a wall. The three populations that head for it are $f_4^\star = 0.10$, straight down, $f_7^\star = 0.02$, down and left, and $f_8^\star = 0.03$, down and right. They return as $f_2 = 0.10$, $f_5 = 0.02$ and $f_6 = 0.03$. No mass is lost. Before the reflection the three carried the horizontal momentum $0.03 - 0.02 = 0.01$, afterwards $-0.01$. The wall has received the difference, $0.02$: that is the friction force. Vertically they carried $-0.15$ and then $+0.15$, so the wall received $0.30$ downwards. For a fluid of density $0.9$ this is just the pressure $\rho/3$. Adding such differences over all links that cut a body gives the drag and lift on it.

Is the wall really halfway? A channel driven by a constant force $g$ per volume answers this. The exact solution is a parabola, and the populations can be worked out in closed form (He et al., 1997). For $\rho = 1$ the computed profile is the exact parabola plus a constant slip velocity

```math
u_s = \frac{g}{\nu}\, \frac{16\Lambda - 3}{24},
\qquad \Lambda = \left(\tau - \frac{1}{2}\right)^2
```

![Velocity profiles, grid convergence and wall slip in a channel with bounce-back walls](../../../scripts/algorithms/lbm_poiseuille_validation/lbm_poiseuille_validation.png)

The left panel shows what this means on a channel only 8 nodes wide. At $\tau = 0.6$ and $\tau = 1$ the points lie on the parabola, with errors of 2.0% and 0.7%. At $\tau = 2$ the whole profile is lifted, and the error is 24%. The wall has moved outwards. The right panel shows the slip on the theoretical curve. It vanishes at $\tau = \frac12 + \sqrt{3/16} = 0.933$, where the error of the run drops to rounding level.

The slip is a fixed number of lattice units, while the centreline velocity $gH^2/(8\nu)$ grows with the channel width $H$. Their ratio falls as $1/H^2$. The scheme is second-order accurate for every $\tau$, as the middle panel shows, but the size of the error depends strongly on it.

This holds for walls along the lattice. A curved wall becomes a staircase, and the error of its position is of the order of the spacing. *Interpolated* bounce-back uses the true distance to the wall along each link and restores second order (Bouzidi, Firdaouss and Lallemand, 2001). The cylinder script takes yet another shortcut, *full-way* bounce-back. The populations enter the solid node, are reversed there, and come out one step later. This needs no list of links, but the delay costs accuracy in unsteady flow.

### Moving Walls

Seen from a wall that moves with velocity $\mathbf{u}_w$, a molecule must bounce back with reversed velocity. Seen from the lattice, it then gains momentum:

```math
f_{\bar\imath}(\mathbf{x}_b, t + 1) = f_i^\star(\mathbf{x}_b, t) - 6 w_i \rho_w
\,\mathbf{c}_i \cdot \mathbf{u}_w
```

with the density $\rho_w$ at the wall. For a lid moving to the right with speed $0.1$ over a fluid of density 1, the population that hits it going up and right returns smaller by $6\cdot\frac{1}{36}\cdot0.1 = 0.0167$, and the one going up and left returns larger by the same amount. The fluid gains rightward momentum.

One detail deserves care: the corner between a moving lid and a fixed side wall. A diagonal link there touches both. [The practical note](practical_lbm.md#the-corner-that-costs-an-order) shows that giving it to the wrong wall spoils the accuracy of the whole cavity.

## Inlets and Outlets

At an inlet the velocity is given, and again three populations are missing. At a left boundary they are $f_1$, $f_5$ and $f_8$, the ones that move right. Zou and He (1997) found the density first. The sum of all populations is $\rho$, and the right-movers minus the left-movers is $\rho u_x$. Subtract the two equations, and the unknowns drop out:

$$
\rho = \frac{f_0 + f_2 + f_4 + 2\left(f_3 + f_6 + f_7\right)}{1 - u_x}
$$

Assume also that the part of $f_1$ out of equilibrium equals that of its opposite, $f_3$. The equilibrium parts differ by $6w_1\rho u_x$, hence

$$
f_1 = f_3 + \frac{2}{3}\rho u_x,
\qquad f_5 = f_7 - \frac{1}{2}\left(f_2 - f_4\right) + \frac{1}{6}\rho u_x +
\frac{1}{2}\rho u_y,
\qquad f_8 = f_6 + \frac{1}{2}\left(f_2 - f_4\right) + \frac{1}{6}\rho u_x -
\frac{1}{2}\rho u_y
$$

where the last two follow from the two components of the momentum.

**Example.** Known are $f_0 = 0.40$, $f_2 = f_4 = 0.10$, $f_3 = 0.08$ and $f_6 = f_7 = 0.02$, and the inlet velocity is $(0.1, 0)$. Then $\rho = (0.60 + 0.24)/0.9 = 0.9333$, $f_1 = 0.08 + 0.0622 = 0.1422$ and $f_5 = f_8 = 0.02 + 0.0156 = 0.0356$. Check: the right-movers sum to $0.2133$ and the left-movers to $0.12$. The difference, $0.0933$, is $0.1 \times 0.9333$.

For a given pressure, $\rho$ is known and the first formula yields $u_x$ instead. At an outlet the simplest rule copies the missing populations from the neighbouring column. It lets vortices leave but reflects part of the sound waves. All the standard inlet and outlet rules do, and since a lattice fluid is compressible, the reflections travel through the whole domain. Periodic boundaries avoid the question: what leaves on one side enters on the other.

## Body Forces

Gravity, or a mean pressure gradient in a periodic channel, enters through the source term

```math
F_i = w_i\left[3(\mathbf{c}_i - \mathbf{u}) + 9(\mathbf{c}_i \cdot \mathbf{u})\,\mathbf{c}_i\right] \cdot \mathbf{F}
```

multiplied by $1 - 1/(2\tau)$, and through the half step of force in the velocity, $\rho\mathbf{u} = \sum_i\mathbf{c}_if_i + \frac12\mathbf{F}$ (Guo, Zheng and Shi, 2002). Both corrections come from [the change of variables](from_boltzmann_to_lattice_boltzmann.md#what-half-a-time-step-does). Leaving them out introduces an error in the viscous stress wherever the velocity or the force varies.

## When the Collision Blows Up

Positive viscosity requires $\tau > \frac12$. How close may one go? Here a thin shear layer in a periodic box rolls up into two vortices. The Reynolds number is 30,000 on $128\times128$ nodes, and $\tau = 0.5005$.

![A shear layer computed with the BGK collision and with a regularised collision, and the kinetic energy of both runs](../../../scripts/algorithms/lattice_boltzmann_limits/lbm_shear_layer.png)

With the simple collision, called BGK, noise appears between the vortices where the layer has been stretched thinner than the grid spacing. Its pattern alternates from node to node. The right panel shows the kinetic energy. A flow without forces can only lose energy, but here it begins to *gain* energy shortly before the run ends in overflow, at $tU/N = 0.65$. That makes the energy a good alarm in one's own runs.

The cause is the factor $1 - 1/\tau$ by which a disturbance is multiplied at each collision. At $\tau = 0.5005$ it is $-0.998$. Disturbances change sign at every step and hardly fade. Those that carry the stress must behave like this, because the viscosity is small. But nine populations contain more than the density, the momentum and the three components of the stress. Three combinations are left over. They are often called *ghost modes*. They have no meaning for the flow, and BGK keeps them ringing just the same.

The **regularised** collision (Latt and Chopard, 2006) throws them away. From the departure from equilibrium it computes only the stress,

```math
\Pi_{\alpha\beta} = \sum_i c_{i\alpha}c_{i\beta}\left(f_i - f_i^{\mathrm{eq}}\right)
```

and rebuilds the departure from that alone:

```math
f_i^\star = f_i^{\mathrm{eq}} + \left(1 - \frac1\tau\right)\frac{9}{2}\,w_i\sum_{\alpha,\beta}\left(c_{i\alpha}c_{i\beta} - \tfrac13\delta_{\alpha\beta}\right)\Pi_{\alpha\beta}
```

In the figure it gets through the same flow without trouble, and the energy falls steadily from $0.476$ to $0.464$. The viscosity is unchanged. Smooth does not mean accurate, though. The layer is still thinner than the grid, and only more nodes can resolve it.

### Two and More Relaxation Times

The *multiple-relaxation-time* (MRT) collision goes further and gives each combination of populations its own rate. It converts the nine populations to nine moments, relaxes each one, and converts back:

$$
\mathbf{f}^\star = \mathbf{f} -
\mathbf{M}^{-1}\mathbf{S}\left(\mathbf{m} - \mathbf{m}^{\mathrm{eq}}\right),
\qquad \mathbf{m} = \mathbf{M}\mathbf{f}
$$

The rates on the diagonal of $\mathbf{S}$ that belong to the shear stress fix the viscosity. The others are free and can be tuned for stability (Lallemand and Luo, 2000; d'Humières et al., 2002).

Two rates are enough for the wall. The *two-relaxation-time* (TRT) collision (Ginzburg, Verhaeghe and d'Humières, 2008) splits the populations into a part that is even under reversal of the velocity and an odd part, $f_i^\pm = \frac12(f_i \pm f_{\bar\imath})$. The even part relaxes with $\tau^+$ and sets the viscosity. The odd part relaxes with $\tau^-$. In the slip formula above, $\Lambda$ becomes

$$
\Lambda = \left(\tau^+ -\frac{1}{2}\right)\left(\tau^- -\frac{1}{2}\right)
$$

and can be set to $3/16$ at any viscosity. In the channel with $\tau^+ = 2$ this requires $\tau^- = 0.5 + 0.1875/1.5 = 0.625$. The red crosses in the channel figure are the result. The 24% error has dropped to $2\times10^{-11}$.

The value $\Lambda = 1/4$ is often recommended for stability. That is a statement about small disturbances of a uniform flow. It does not promise that an under-resolved shear layer will survive.

## Working Limits

- $\tau$ from about $0.52$ to $1$ suits BGK. Below that it depends on how well the flow is resolved; above it the wall error grows.
- Lattice velocities up to about $0.1$, that is $\mathrm{Ma} \le 0.17$, keep the compressibility error to a few percent or less.
- Mass must be conserved to rounding error in a closed box, and energy must not grow without forcing. Both are cheap to monitor.

What these limits cost for a given Reynolds number is the subject of [the next note](practical_lbm.md).

## Related Scripts

- [LBM Poiseuille Validation](../../../scripts/algorithms/lbm_poiseuille_validation/): measures the profile, the convergence and the wall slip of a channel, with one and with two relaxation times.
- [Where Lattice Boltzmann Runs Fail](../../../scripts/algorithms/lattice_boltzmann_limits/): computes the shear layer with both collisions, and the cavity and vortex tests of the next note.
- [Lattice Velocity Sets](../../../scripts/plots/lattice_velocity_sets/): draws the streaming step and the reflection at a wall.
- [Lattice Boltzmann Cylinder Flow Simulation](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/): uses full-way bounce-back, a velocity inlet and a copying outlet.
- [LBM Taylor–Green Decay](../../../scripts/algorithms/lbm_taylor_green_decay/): measures the viscosity of the D2Q9 BGK lattice Boltzmann scheme from the decay of a Taylor–Green vortex and compares it with $\nu = c_s^2(\tau - 1/2)$.

## Exercises

**Exercise 1.** Evaluate the D2Q9 equilibrium for $\rho = 1$ and $\mathbf{u} = (0.1, 0)$ in lattice units. Check that $\sum_i f_i^{\mathrm{eq}} = \rho$, $`\sum_i \mathbf{c}_i f_i^{\mathrm{eq}} = \rho\mathbf{u}`$ and $`\sum_i c_{ix}^2 f_i^{\mathrm{eq}} = \rho c_s^2 + \rho u_x^2`$.

<details>
<summary>Answer</summary>

The bracket is $`1 + 3(\mathbf{c}_i \cdot \mathbf{u}) + 4.5(\mathbf{c}_i \cdot \mathbf{u})^2 - 1.5\,|\mathbf{u}|^2`$ with $|\mathbf{u}|^2 = 0.01$.

| $\mathbf{c}_i$ | $w_i$ | $\mathbf{c}_i \cdot \mathbf{u}$ | $f_i^{\mathrm{eq}}$ |
| --- | --- | --- | --- |
| $(0,0)$ | 4/9 | 0 | 0.437778 |
| $(1,0)$ | 1/9 | 0.1 | 0.147778 |
| $(-1,0)$ | 1/9 | -0.1 | 0.081111 |
| $(0,\pm 1)$ | 1/9 | 0 | 0.109444 each |
| $(1,\pm 1)$ | 1/36 | 0.1 | 0.036944 each |
| $(-1,\pm 1)$ | 1/36 | -0.1 | 0.020278 each |

- The populations sum to 1.000000.
- The $x$-momentum is $0.147778 - 0.081111 + 2(0.036944 - 0.020278) = 0.1$, and the $y$-momentum is 0 by symmetry.
- $\sum_i c_{ix}^2 f_i^{\mathrm{eq}} = 0.147778 + 0.081111 + 2(0.036944 + 0.020278) = 0.343333 = 1/3 + 0.01$.

</details>

**Exercise 2.** Close the ring of the hand example into a box: node 1 and node 5 now have walls on their outer sides, with half-way bounce-back. Put the density $1.2$ at node 1 and $1$ elsewhere, with $u = 0$ and $\tau = 1$. Find the populations and the density at nodes 1 and 2 after one step. Is mass conserved?

<details>
<summary>Answer</summary>

Before streaming node 1 holds $0.8$ at rest and $0.2$ in each direction. Its left-mover hits the wall and returns as the right-mover of node 1, $0.2$. The left-mover of node 2, $0.1667$, arrives. So node 1 has $0.8$, $0.2$ and $0.1667$, with density $1.1667$ and momentum $0.0333$. Node 2 has $0.6667$ at rest, receives $0.2$ from node 1 and $0.1667$ from node 3, and has density $1.0333$. The other nodes keep density 1. The total is $1.1667 + 1.0333 + 3 = 5.2$, as before.

</details>

**Exercise 3.** Show that the Guo source term satisfies $\sum_i F_i = 0$ and $\sum_i \mathbf{c}_i F_i = \mathbf{F}$ for any $\mathbf{u}$, using only the lattice moment conditions $\sum_i w_i = 1$, $`\sum_i w_i \mathbf{c}_i = 0`$, $`\sum_i w_i \mathbf{c}_i\mathbf{c}_i = c_s^2\mathbf{I}`$ and $`\sum_i w_i c_{i\alpha}c_{i\beta}c_{i\gamma} = 0`$.

<details>
<summary>Answer</summary>

Write $F_i = w_i[(\mathbf{c}_i - \mathbf{u}) \cdot \mathbf{F}/c_s^2 + (\mathbf{c}_i \cdot \mathbf{u})(\mathbf{c}_i \cdot \mathbf{F})/c_s^4]$.

Zeroth moment: $\sum_i w_i(\mathbf{c}_i - \mathbf{u}) \cdot \mathbf{F} = -\mathbf{u} \cdot \mathbf{F}$, and $`\sum_i w_i (\mathbf{c}_i \cdot \mathbf{u})(\mathbf{c}_i \cdot \mathbf{F}) = c_s^2\, \mathbf{u} \cdot \mathbf{F}`$. Hence $\sum_i F_i = -\mathbf{u} \cdot \mathbf{F}/c_s^2 + \mathbf{u} \cdot \mathbf{F}/c_s^2 = 0$.

First moment, component $\alpha$: $\sum_i w_i c_{i\alpha}(c_{i\beta} - u_\beta)F_\beta/c_s^2 = c_s^2 F_\alpha/c_s^2 = F_\alpha$, because $\sum_i w_i c_{i\alpha} = 0$. The last term contains $\sum_i w_i c_{i\alpha}c_{i\beta}c_{i\gamma} = 0$. Hence $\sum_i \mathbf{c}_i F_i = \mathbf{F}$. Numerically, for D2Q9 with $\mathbf{u} = (0.1, 0)$ and $\mathbf{F} = (1, 0)$ the sums are $-1.5 \times 10^{-16}$ and $(1, 0)$.

</details>

**Exercise 4.** A body-force-driven channel of width $H = 50$ lattice units uses half-way bounce-back walls, $\tau = 0.8$ and $g = 10^{-5}$. Solving $`\nu\, d^2u/dy^2 = -g`$ with walls at $y = 0$ and $y = H$ gives $`u(y) = g\,y(H - y)/(2\nu)`$. Compute $u_{\max}$, the Mach number based on it, the Reynolds number based on the mean velocity and $H$, and the bounce-back slip relative to $u_{\max}$.

<details>
<summary>Answer</summary>

$\nu = (0.8 - 0.5)/3 = 0.1$. At $y = H/2$, $u_{\max} = gH^2/(8\nu) = 10^{-5} \times 2500/0.8 = 0.03125$, so $\mathrm{Ma} = 0.03125\sqrt{3} \approx 0.054$. The mean of a parabola is $\bar{u} = \frac{2}{3}u_{\max} \approx 0.02083$, so $\mathrm{Re} = \bar{u}H/\nu \approx 10.4$.

With $\Lambda = 0.3^2 = 0.09$, the slip is $u_s = (g/\nu)(16 \times 0.09 - 3)/24 = 10^{-4} \times (-0.065) = -6.5 \times 10^{-6}$, or $-2.1 \times 10^{-4}$ of $u_{\max}$. The fluid nodes are at $y_j = j + 1/2$, so the comparison must measure $y$ from the mid-link wall, not from the first fluid node.

</details>

**Exercise 5.** A flow needs $\nu = 0.001$ in lattice units. Give $\tau$ and the factor by which BGK multiplies the ghost modes in each collision. After how many steps has such a mode fallen to 1% of its size? Which $\tau^-$ would a TRT collision use to place a wall exactly halfway?

<details>
<summary>Answer</summary>

$\tau = 0.503$ and $1 - 1/\tau = -0.98807$. The size falls as $0.98807^n$, so $n = \ln 0.01/\ln 0.98807 = 384$ steps. The regularised collision removes the mode in one step. For the wall, $`\tau^- = \frac12 + \frac{3/16}{0.003} = 63`$. Such a large value relaxes the odd modes very slowly, which is why exact walls and stability pull in different directions at low viscosity.

</details>

## References

- T. Krüger, H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva and E. M. Viggen, *The Lattice Boltzmann Method: Principles and Practice*, Springer, 2017.
- Q. Zou and X. He, "On pressure and velocity boundary conditions for the lattice Boltzmann BGK model", *Physics of Fluids* 9(6), 1591–1598, 1997.
- Z. Guo, C. Zheng and B. Shi, "Discrete lattice effects on the forcing term in the lattice Boltzmann method", *Physical Review E* 65, 046308, 2002.
- M. Bouzidi, M. Firdaouss and P. Lallemand, "Momentum transfer of a Boltzmann-lattice fluid with boundaries", *Physics of Fluids* 13(11), 3452–3459, 2001.
- P. Lallemand and L.-S. Luo, "Theory of the lattice Boltzmann method: Dispersion, dissipation, isotropy, Galilean invariance, and stability", *Physical Review E* 61(6), 6546–6562, 2000.
- D. d'Humières, I. Ginzburg, M. Krafczyk, P. Lallemand and L.-S. Luo, "Multiple-relaxation-time lattice Boltzmann models in three dimensions", *Philosophical Transactions of the Royal Society A* 360, 437–451, 2002.
- I. Ginzburg, F. Verhaeghe and D. d'Humières, "Two-relaxation-time lattice Boltzmann scheme: about parametrization, velocity, pressure and mixed boundary conditions", *Communications in Computational Physics* 3(2), 427–478, 2008.
- X. He, Q. Zou, L.-S. Luo and M. Dembo, "Analytic solutions of simple flows and analysis of nonslip boundary conditions for the lattice Boltzmann BGK model", *Journal of Statistical Physics* 87(1–2), 115–136, 1997.
- J. Latt and B. Chopard, "Lattice Boltzmann method with regularized pre-collision distribution functions", *Mathematics and Computers in Simulation* 72(2–6), 165–168, 2006.
- S. Chen and G. D. Doolen, "Lattice Boltzmann method for fluid flows", *Annual Review of Fluid Mechanics* 30, 329–364, 1998.
