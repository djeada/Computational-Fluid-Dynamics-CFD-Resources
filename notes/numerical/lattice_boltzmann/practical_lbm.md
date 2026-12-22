# The Lattice Boltzmann Method in Practice

Air flows past a cylinder one centimetre thick at 15 centimetres per second. The lattice Boltzmann program knows no centimetres and no seconds. It wants the number of nodes, a velocity in nodes per step, and a relaxation time. How are these chosen, how wrong will the answer be, and how long will it take?

The key is that a flow like this depends on one number only, the Reynolds number. A lattice flow with the same Reynolds number is the same flow in other units. Matching one number leaves two free choices, and they decide about accuracy, stability and cost. This note makes the choices for the cylinder, and then puts the method to the test with a flow that can be compared with a benchmark. The method itself is described in [The Lattice Boltzmann Algorithm](lattice_boltzmann_algorithm.md).

## From Metres to Lattice Units

On the lattice the node spacing, the time step and the reference density are all 1. A physical quantity is divided by its conversion factor to get the lattice value. The three basic factors are the spacing $\Delta x$ in metres, the time step $\Delta t$ in seconds and the density $\rho$ in $\text{kg/m}^3$. All others are built from them:

| Quantity | Conversion factor | Lattice value |
| --- | --- | --- |
| Velocity | $C_u = \Delta x/\Delta t$ | $U_{\mathrm{lb}} = U/C_u$ |
| Kinematic viscosity | $C_\nu = \Delta x^2/\Delta t$ | $\nu_{\mathrm{lb}} = \nu/C_\nu = (\tau - 1/2)/3$ |
| Pressure | $C_p = \rho C_u^2$ | $p_{\mathrm{lb}} - p_{0,\mathrm{lb}} = (\rho_{\mathrm{lb}} - 1)/3$ |
| Force (in $D$ dimensions) | $C_F = \rho C_u^2 \Delta x^{D-1}$ | momentum given to the wall per step |

The Reynolds number has no units, so $\mathrm{Re} = UL/\nu = U_{\mathrm{lb}}N/\nu_{\mathrm{lb}}$, with $N$ nodes along the length $L$. With $\nu_{\mathrm{lb}} = (\tau - \frac12)/3$ this becomes the working formula of the method:

```math
\tau - \frac{1}{2} = \frac{3\,U_{\mathrm{lb}}\,N}{\mathrm{Re}}
```

**Worked example.** For the cylinder, $D = 10\ \text{mm}$, $U = 0.15\ \text{m/s}$ and $\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$, so $\mathrm{Re} = 100$. The wake is laminar and sheds vortices.

1. *Resolution.* Put $N = 40$ nodes across the diameter, $\Delta x = 0.25\ \text{mm}$.
2. *Lattice velocity.* Choose $U_{\mathrm{lb}} = 0.05$. The Mach number is $0.05\sqrt3 = 0.087$, and $\mathrm{Ma}^2 = 0.0075$ suggests a compressibility error below one percent.
3. *Relaxation time.* $\tau = 0.5 + 3\cdot0.05\cdot40/100 = 0.56$.
4. *Time step.* $`\Delta t = U_{\mathrm{lb}}\,\Delta x/U = 0.05\times2.5\times10^{-4}/0.15 = 8.33\times10^{-5}\ \text{s}`$. As a check, $`\nu\,\Delta t/\Delta x^2 = 0.02`$, and $(0.56 - 0.5)/3 = 0.02$ too.
5. *Length of the run.* One second takes 12,000 steps. Vortices are shed with the frequency $`\mathrm{St}\,U/D`$, where the Strouhal number is $\mathrm{St} \approx 0.164$ at this Reynolds number (Williamson, 1996). That is $2.46\ \text{Hz}$, or 4900 steps for one period.

A domain of $30D \times 10D$ has $1200 \times 400 = 480{,}000$ nodes. Ten periods need $2.4\times10^{10}$ node updates. A pressure difference of $10^{-3}$ in lattice units means $10^{-3}\times1.2\times3^2 = 0.011\ \text{Pa}$, since $C_u = 3\ \text{m/s}$.

Real sound travels at $343\ \text{m/s}$, the lattice's at $3/\sqrt3 = 1.7\ \text{m/s}$. The flow does not notice as long as it is much slower than either. If $\Delta t$ had to follow real sound, the run would take 200 times as many steps.

## The Two Free Choices

![Relaxation time forced by the Reynolds number for three lattice sizes](../../../scripts/algorithms/lattice_boltzmann_limits/lbm_parameter_chart.png)

The chart draws the working formula for $U_{\mathrm{lb}} = 0.1$. A higher Reynolds number moves the run down towards $\tau = \frac12$, where [the BGK collision blows up](lattice_boltzmann_algorithm.md#when-the-collision-blows-up). There are three ways to climb back: more nodes, a larger lattice velocity, or another collision rule that tolerates small $\tau$.

Take the cylinder at $\mathrm{Re} = 1000$ on the same 40 nodes with $U_{\mathrm{lb}} = 0.05$: $\tau = 0.506$. Even doubling the velocity gives only $0.512$. The honest remedy is more nodes. The boundary layers have become thinner by about $\sqrt{10}$, so they are needed anyway.

The [cylinder script](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/) lives near this border. It has $U_{\mathrm{lb}} = 0.06$ and 60 nodes across the diameter at $\mathrm{Re} = 700$, which gives $\tau = 0.515$. A real wake at this Reynolds number is three-dimensional, so the two-dimensional run shows vortex dynamics and does not predict a drag.

### How Fast May the Lattice Flow?

A larger $U_{\mathrm{lb}}$ helps stability and saves time steps, but the lattice fluid is compressible. Decaying vortices, for which the exact solution is known, show what happens.

![Velocity error of decaying vortices against the lattice velocity on two lattices](../../../scripts/algorithms/lattice_boltzmann_limits/lbm_mach_error.png)

At low velocity the error is flat. It belongs to the grid, and doubling the nodes divides it by four: $6.2\times10^{-3}$ on $32\times32$ nodes, $1.5\times10^{-3}$ on $64\times64$. Beyond $U_{\mathrm{lb}} \approx 0.1$ both curves rise with the square of the velocity and run together. At $0.32$ the error is above 3% on either lattice. No refinement helps, because this error comes from solving slightly different equations, those of a compressible fluid. The finer the lattice, the earlier it takes over.

### Refining a Lattice

This leads to two ways of refining at a fixed Reynolds number. Suppose the spacing is halved.

|  | Fixed velocity $U_{\mathrm{lb}}$ | Fixed relaxation time $\tau$ |
| --- | --- | --- |
| Usual name | acoustic scaling | diffusive scaling |
| Time step | halved | divided by 4 |
| Other parameter | $\tau - \frac12$ doubles | $U_{\mathrm{lb}}$ is halved |
| Grid error | falls | falls by 4 |
| Compressibility error | stays | falls by 4 |
| Cost in two dimensions | 8 times | 16 times |

For the worked example with 80 nodes, the first way gives $\tau = 0.62$ and 24,000 steps per second, the second keeps $\tau = 0.56$ and needs 48,000 steps at $U_{\mathrm{lb}} = 0.025$. A convergence study towards incompressible flow must use the second. With the first, the error stops falling when it meets the Mach plateau.

## A Complete Program

This program solves the lid-driven cavity, a square box of fluid whose top wall slides to the right, at $\mathrm{Re} = 100$. The $N\times N$ fluid nodes are surrounded by one layer of solid nodes, and the walls lie halfway between, so the cavity is exactly $N$ lattice units wide.

```python
import numpy as np

# D2Q9 lattice in lattice units (dx = dt = 1)
c = np.array([(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1)])
w = np.array([4 / 9] + [1 / 9] * 4 + [1 / 36] * 4)
opp = [0, 3, 4, 1, 2, 7, 8, 5, 6]

N, U, Re = 64, 0.1, 100.0    # fluid nodes per side, lid speed (Ma = 0.17), Reynolds number
nu = U * N / Re              # lattice viscosity (the walls are N lattice units apart)
tau = 3 * nu + 0.5           # relaxation time, 0.692

def equilibrium(rho, ux, uy):
    cu = c[:, 0, None, None] * ux + c[:, 1, None, None] * uy
    return w[:, None, None] * rho * (1 + 3 * cu + 4.5 * cu**2 - 1.5 * (ux**2 + uy**2))

# One layer of solid nodes around the fluid; each wall lies halfway between layers.
solid = np.ones((N + 2, N + 2), dtype=bool)
solid[1:-1, 1:-1] = False
lid = np.zeros_like(solid)
lid[1:-1, -1] = True         # the top layer moves with velocity (U, 0), its corners do not
from_solid = [np.roll(solid, c[i], axis=(0, 1)) for i in range(9)]
from_lid = [np.roll(lid, c[i], axis=(0, 1)) for i in range(9)]

f = equilibrium(np.ones((N + 2, N + 2)), 0.0, 0.0)
for step in range(20000):
    rho = f.sum(axis=0)
    ux = np.tensordot(c[:, 0], f, axes=1) / rho
    uy = np.tensordot(c[:, 1], f, axes=1) / rho
    f_post = f - (f - equilibrium(rho, ux, uy)) / tau            # BGK collision
    for i in range(9):
        f[i] = np.roll(f_post[i], c[i], axis=(0, 1))              # streaming
        # Half-way bounce-back: what would arrive from a solid node is the
        # population that left this node towards the wall, reversed.
        f[i][from_solid[i]] = f_post[opp[i]][from_solid[i]]
        f[i][from_lid[i]] += 6 * w[i] * c[i, 0] * U               # moving lid, rho_w = 1
    f[:, solid] = w[:, None]                                     # solid nodes stay at rest

u_centre = ux[N // 2 : N // 2 + 2, 1:-1].mean(axis=0) / U        # u/U on x = N/2
y = (np.arange(N) + 0.5) / N
print(f"min u/U = {u_centre.min():.4f} at y/N = {y[u_centre.argmin()]:.3f}")
```

`np.roll` shifts a whole array by one node, which is the streaming step. The masks `from_solid[i]` mark the nodes whose upstream neighbour in direction $i$ is solid. The value that arrives there is meaningless and is replaced by the population that left the node towards the wall, reversed. The line with `from_lid` adds the momentum of the moving lid.

It runs for about ten seconds and prints `min u/U = -0.2139 at y/N = 0.461`. This is the strongest backflow on the vertical centreline. Is it right?

### Testing the Answer

The table of Ghia, Ghia and Shin (1982) has been the standard comparison for this flow for four decades. Its strongest backflow is $-0.2109$ at $y = 0.453$, 1.4% weaker than ours. It would be easy to blame the lattice. The way to find out is to refine it:

| Nodes per side | $U_{\mathrm{lb}}$ | Smallest $u/U$ |
| --: | --: | --: |
| 16 | 0.208 | $-0.2153$ |
| 24 | 0.139 | $-0.2145$ |
| 32 | 0.104 | $-0.2142$ |
| 48 | 0.069 | $-0.2141$ |
| 64 | 0.052 | $-0.2140$ |

These runs of the [limits script](../../../scripts/algorithms/lattice_boltzmann_limits/) keep $\tau = 0.6$ and read the minimum from a parabola through the three lowest points. They settle at $-0.2140$, and not at the tabulated value.

![Centreline velocity in the cavity against the benchmark, and the error of the smallest velocity for two treatments of the corners](../../../scripts/algorithms/lattice_boltzmann_limits/lbm_cavity.png)

On the scale of the left panel the difference from the table can hardly be seen. For most purposes the benchmark is good enough. But the table was computed on a finite grid too, with its own error. When a refined calculation settles 1.4% away from a benchmark, it pays to suspect both. A separate finite-difference calculation of the same flow, extrapolated from 64 and 128 cells, gave $-0.2141$.

### The Corner That Costs an Order

The right panel holds a trap. The upper curve comes from the same program with one small change, in which the lid also drags the diagonal links that end in its two corners. In the listing this would be `lid[:, -1] = True`. Those links end where the moving lid meets a fixed wall, so both choices look defensible. Only two links out of hundreds are affected.

The result is 2.8% wrong at $N = 64$: $-0.2080$ instead of $-0.2140$. Worse, the error falls only like $1/N$, not $1/N^2$. The corner links inject momentum that a real corner does not provide, and a corner is always one node large, however fine the lattice. There is also a nasty accident. At 128 nodes the careless version gives $-0.2110$, in beautiful agreement with the table. Two errors happen to match.

There is a general lesson here. Agreement with one number on one grid proves little. The *rate* at which the error falls is a far more sensitive test, as [the note on verification](../cfd/verification_and_validation.md) explains.

## What It Costs

Each node stores 9 numbers in D2Q9 or 19 in D3Q19, usually in two copies, one before and one after streaming. With 8 bytes per number that makes 144 and 304 bytes per node. The cylinder of the worked example needs $480{,}000\times144 = 69\ \text{MB}$. A cube of $512^3$ nodes needs $41\ \text{GB}$. Updating in place halves this, and single precision halves it again.

Speed is quoted in **MLUPS**, million lattice-node updates per second. The arithmetic of a node is modest, and moving the numbers between processor and memory takes most of the time. Each update reads and writes $Q$ numbers. A memory bandwidth of $B$ bytes per second therefore allows at most

```math
\frac{B}{2 \times 8\,Q}\ \text{updates per second}
```

For D3Q19 this is 330 MLUPS on a processor with $100\ \text{GB/s}$ and 3300 MLUPS on a graphics card with $1\ \text{TB/s}$. Good programs come close (Wittmann et al., 2013). The NumPy listing above reaches about 9 MLUPS, because it runs through memory many times per step. At that rate the ten shedding periods of the worked example would take 44 minutes, and a compiled D2Q9 code at 300 MLUPS needs a little over one minute.

When the domain is divided among many processors, each needs only one layer of its neighbours' populations per step, and nothing global. This is why the method runs well on very large machines. The steps themselves cannot be avoided, though. The number of steps for one flow-through is $N/U_{\mathrm{lb}}$, and it grows with every refinement.

It is sometimes said that the method needs no mesh. It needs no mesh *generation*: a shape is just a list of solid nodes, which can come straight from a scanner. But the lattice is a mesh, and its spacing decides what can be resolved. Methods without any fixed neighbours, such as smoothed-particle hydrodynamics, are a different family.

## Related Scripts

- [Where Lattice Boltzmann Runs Fail](../../../scripts/algorithms/lattice_boltzmann_limits/): computes the cavity, the Mach-number error and the parameter chart of this note.
- [LBM Poiseuille Validation](../../../scripts/algorithms/lbm_poiseuille_validation/) and [LBM Taylor–Green Decay](../../../scripts/algorithms/lbm_taylor_green_decay/): show how the error depends on $\tau$.
- [Lattice Boltzmann Cylinder Flow Simulation](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/): the larger run discussed above.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the same cavity with a finite-difference method.

## Exercises

**Exercise 1.** Many codes use the relaxation frequency $\omega = \Delta t/\tau$ instead of $\tau$. For $\omega = 1$, what are $\tau$ and $\nu_{\mathrm{lb}}$? What $\omega$ gives $\nu_{\mathrm{lb}} = 0.01$?

<details>
<summary>Answer</summary>

$\omega = 1$ gives $\tau = 1$ and $\nu_{\mathrm{lb}} = (1 - 0.5)/3 = 1/6 \approx 0.167$. For $\nu_{\mathrm{lb}} = 0.01$, $\tau = 3 \times 0.01 + 0.5 = 0.53$ and $\omega = 1/0.53 \approx 1.887$. Values of $\omega$ approaching 2 give low viscosity but reduced stability.

</details>

**Exercise 2.** A D2Q9 run uses $\tau = 0.8$, $\Delta x = 1$ mm and $\Delta t = 0.1$ ms. What physical viscosity does it simulate? With the same $\Delta x$ and $\Delta t$, what $\tau$ would water ($\nu = 10^{-6}$ m²/s) require, and why is that a problem?

<details>
<summary>Answer</summary>

$\nu_{\mathrm{lb}} = (0.8 - 0.5)/3 = 0.1$, and $`\nu = \nu_{\mathrm{lb}}\,\Delta x^2/\Delta t = 0.1 \times 10^{-6}/10^{-4} = 1.0 \times 10^{-3}`$ m²/s.

For water, $\nu_{\mathrm{lb}} = 10^{-6} \times 10^{-4}/10^{-6} = 10^{-4}$, so $\tau = 0.5 + 3 \times 10^{-4} = 0.5003$, far too close to the BGK stability limit. With these $\Delta x$ and $\Delta t$ the lattice speed is 10 m/s, so the fix is to reduce $\Delta t$ (which lowers $U_{\mathrm{lb}}$ and raises $\nu_{\mathrm{lb}}$), refine $\Delta x$, or use a more robust collision operator.

</details>

**Exercise 3.** Water ($\nu = 10^{-6}\ \text{m}^2/\text{s}$) flows with $0.02\ \text{m/s}$ through a channel $5\ \text{mm}$ wide. You want $\tau = 0.8$ and $U_{\mathrm{lb}} \le 0.05$. How many nodes across the channel are allowed at most? Find $\Delta x$, $\Delta t$ and the number of steps for ten seconds.

<details>
<summary>Answer</summary>

$`\mathrm{Re} = 0.02\times0.005/10^{-6} = 100`$. The working formula gives $`U_{\mathrm{lb}}N = \mathrm{Re}(\tau - \frac12)/3 = 10`$. This fixes only the product, so $`U_{\mathrm{lb}} \le 0.05`$ demands *at least* $N = 200$ nodes, not at most. With 200 nodes, $\Delta x = 25$ µm and $`\Delta t = 0.05\times2.5\times10^{-5}/0.02 = 6.25\times10^{-5}`$ s, so ten seconds take 160,000 steps. A smaller $\tau$ would be cheaper: with $\tau = 0.56$ the product is 2, and 40 nodes suffice.

</details>

**Exercise 4.** Two cavity runs at fixed $\tau$ give $-0.2145$ with 24 nodes and $-0.2141$ with 48. Assume an error proportional to $1/N^2$ and estimate the value on an infinitely fine lattice and the remaining error at 48 nodes. The careless treatment of the corners gave $-0.1991$ and $-0.2060$ on the same lattices. Extrapolate these with an error proportional to $1/N$.

<details>
<summary>Answer</summary>

Halving the spacing divides a second-order error by 4, so the limit is $`-0.2141 + (-0.2141 + 0.2145)/3 = -0.2140`$ and the remaining error at 48 nodes is about $10^{-4}$. A first-order error is only halved, so the limit is $`-0.2060 + (-0.2060 + 0.1991) = -0.2129`$. Within half a percent both sets point to the same answer. The corners do not lead to a wrong limit, they make the way there long: at the rate $1/N$ an error of $10^{-4}$ would need several thousand nodes per side.

</details>

**Exercise 5.** Estimate the memory of the population arrays in double precision for (a) the $66 \times 66$ D2Q9 lattice of the NumPy cavity (one array, plus the `f_post` copy) and (b) a D3Q19 lattice of $512^3$ nodes with two copies. If the 3D code runs at 50 MLUPS, how long do $10^4$ time steps take, and what is the bandwidth-bound estimate on a 1 TB/s GPU?

<details>
<summary>Answer</summary>

(a) $66 \times 66 \times 9 \times 8 \times 2 \approx 6.3 \times 10^5$ bytes, about 0.6 MB.

(b) $512^3 \times 19 \times 2 \times 8 \approx 4.08 \times 10^{10}$ bytes, 41 GB (38 GiB).

At 50 MLUPS: $512^3 \times 10^4/(5 \times 10^7) \approx 2.7 \times 10^4$ s, about 7.5 hours. The bandwidth bound for D3Q19 at 1 TB/s is $10^{12}/(16 \times 19) \approx 3.3 \times 10^9$ updates per second, about 3300 MLUPS, which would bring the run down to about 7 minutes if the lattice fitted in the GPU's memory.

</details>

## References

- T. Krüger, H. Kusumaatmaja, A. Kuzmin, O. Shardt, G. Silva and E. M. Viggen, *The Lattice Boltzmann Method: Principles and Practice*, Springer, 2017.
- S. Succi, *The Lattice Boltzmann Equation: For Complex States of Flowing Matter*, Oxford University Press, 2018.
- S. Chen and G. D. Doolen, "Lattice Boltzmann method for fluid flows", *Annual Review of Fluid Mechanics* 30, 329–364, 1998.
- U. Ghia, K. N. Ghia and C. T. Shin, "High-Re solutions for incompressible flow using the Navier-Stokes equations and a multigrid method", *Journal of Computational Physics* 48(3), 387–411, 1982.
- M. Wittmann, T. Zeiser, G. Hager and G. Wellein, "Comparison of different propagation steps for lattice Boltzmann methods", *Computers & Mathematics with Applications* 65(6), 924–935, 2013.
- C. H. K. Williamson, "Vortex dynamics in the cylinder wake", *Annual Review of Fluid Mechanics* 28, 477–539, 1996.
