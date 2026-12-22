# Fluid–Structure Interaction: Coupling Methods

You have a good flow solver and a good structural solver. A steel plate, 1 m long and 10 mm thick, lies on 0.2 m of water, and something strikes it. The obvious plan is to let the programs take turns. In each time step the structural solver moves the plate with the last known pressure, and the flow solver computes the new pressure from the motion. Both programs are accurate and stable. After eleven time steps of a millisecond each, the plate has jumped by more than 10 m.

A smaller time step does not help. This note explains what goes wrong, how to repair it, and what else is needed to make two programs work as one: passing loads between meshes that do not match, and moving the mesh of the fluid. The physics of the interaction is in the [theory note](../../fluid_mechanics/specialized_topics/fluid_structure_interaction.md).

## What Has to Be Joined

At the interface two conditions hold. The fluid moves with the wall, and the forces are equal and opposite:

$$
\mathbf{u} = \dot{\mathbf{d}},
\qquad \boldsymbol{\sigma}_f\mathbf{n} = \boldsymbol{\sigma}_s\mathbf{n}
$$

with $\mathbf{u}$ the velocity of the fluid, $\mathbf{d}$ the displacement of the structure and $\boldsymbol\sigma$ the stresses. The question is how a computation can satisfy both.

If the structure hardly moves, the first condition may be replaced by $\mathbf{u} = 0$. The flow is computed once around the rigid shape and its load applied to the structure. This is **one-way coupling**, and for most buildings and machine parts it is all that is needed. The [introduction](./intro.md) lists the numbers by which to decide.

Otherwise there are two ways. A **monolithic** solver puts all equations, for the fluid, the solid and the motion of the mesh, into one large system and solves it. Both conditions are then satisfied exactly in every step. It needs a program written for the purpose, and the system is large and badly conditioned, because water and steel have such different properties.

A **partitioned** solver keeps the two programs and exchanges data. Usually the flow solver receives the motion of the wall and returns the load, and the structural solver receives the load and returns the motion. (In the language of boundary conditions this is Dirichlet for the fluid, Neumann for the structure.) A time step looks like this:

1. Guess the new position of the interface.
2. Move the fluid mesh and solve the flow with the wall velocity.
3. Add up the [pressure and friction](./pressure_forces.md) and pass the load to the structure.
4. Solve the structure and get a new position.
5. Compare with the guess.

If one goes on to the next time step without step 5, the coupling is **explicit**, or loose. If steps 2 to 5 are repeated until the position no longer changes, it is **implicit**, or strong. The result is then the same as that of the monolithic solver, up to a tolerance.

## The Smallest Example

Take a single mass $m_s$ on a spring $k$, in contact with water. The water resists acceleration with an added mass $m_a$, so $F = -m_a\ddot x$. Just after a sudden load the spring has not moved much, and we may forget it for a moment. What remains is

$$
m_sa = F_0 - m_aa
$$

with the solution $a = F_0/(m_s + m_a)$. A partitioned scheme uses the pressure computed from the *previous* acceleration:

$$
m_sa_{n+1} = F_0 - m_aa_n
$$

Let $m_s = 10\ \text{kg}$, $m_a = 15\ \text{kg}$ and $F_0 = 100\ \text{N}$. The right answer is $4\ \text{m/s}^2$. Start from rest:

| round | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | --: | --: | --: | --: | --: | --: |
| $a$ \[m/s²\] | $10.0$ | $-5.0$ | $17.5$ | $-16.3$ | $34.4$ | $-41.6$ |
| error | $6.0$ | $-9.0$ | $13.5$ | $-20.3$ | $30.4$ | $-45.6$ |

Each error is $-1.5$ times the last, and $1.5$ is $m_a/m_s$. The reason is plain. The structure is told that no water resists it and accelerates far too much. The fluid replies with a far too large pressure, and the structure is thrown back even harder.

No time step appears in this calculation. In an incompressible fluid the pressure answers the acceleration of the wall at once, however short the step. With the spring and the Newmark integration of the [vibration note](../dynamics/vibrations.md) included, one can show that the scheme is stable exactly for

$$
\frac{m_a}{m_s} < 1
$$

whatever $k$ and $\Delta t$ are. (At the limit there is a solution that changes sign in every step. It requires displacement and velocity to be zero, and then $m_sa = m_aa$.) This is the **added-mass instability**, analysed by Causin, Gerbeau and Nobile in 2005. A smaller time step makes it worse, since more steps fit into the same time.

## The Plate on the Water

The script couples a stretched plate, computed with finite differences, with a layer of water whose potential flow is solved exactly. Its deflection can be split into sine waves. The mode with $j$ half waves over the length $L$ has the wave number $k_j = j\pi/L$ and feels, per unit area, the added mass

$$
m_{a,j} = \frac{\rho_f}{k_j\tanh(k_jH)}
$$

For the first mode, with $H = 0.2\ \text{m}$ of water, that is $572\ \text{kg/m}^2$. The plate itself has $78.5\ \text{kg/m}^2$. The ratio is 7.3, far above one.

![Residuals of repeated rounds within a time step, growth of explicit coupling, stability map, and frequencies in water and air](../../../scripts/algorithms/fluid_loading_partitioned_fsi/fluid_loading_partitioned_fsi.png)

Look first at the upper right panel. Here every step has a single exchange, and the density of the fluid is varied. At a ratio of 0.95 the plate vibrates as it should. At 1.05 it seems fine for 300 steps, and then it blows up. With water, 7.28, it is over after 11 steps. The slow case is the treacherous one, since a short test run would not reveal it.

The map on the lower left shows the growth per step for all time steps. The border between stable and unstable is a horizontal line.

The three cases of the following table show who has to worry.

| Structure | Fluid | $m_a$ \[kg/m²\] | $m_s$ \[kg/m²\] | Ratio |
| --- | --- | --: | --: | --: |
| aluminium panel, 2 mm, 0.5 m long | air | 0.19 | 5.4 | 0.035 |
| steel plate, 10 mm, 1 m long | 0.2 m of water | 572 | 78.5 | 7.3 |
| artery wall, 0.5 mm, half wave 50 mm | 4 mm of blood | 64.7 | 0.55 | 118 |

For aircraft and buildings the loose scheme is fine, and it is used all the time. For ships and hydraulic machines it is not. In blood vessels it is hopeless, and it was there that the problem first attracted attention.

## Repeating with Restraint

The cure begins with repeating the exchange within each time step until both sides agree. By itself this is not enough. The repetition is the same calculation as in the table above and diverges in the same way, by a factor of 7.25 per round for the plate (red curve in the upper left panel).

The trick is not to believe the answer completely. Let $p$ be the present guess of the pressure and $\tilde p$ the reply of the flow solver. The difference $r = \tilde p - p$ is the residual. Take only a fraction $\omega$ of it:

$$
p \leftarrow p + \omega r
$$

In the small example the error is multiplied per round by $`1 - \omega(1 + m_a/m_s) = 1 - 2.5\,\omega`$. For $\omega = 1$ that is $-1.5$. For $\omega = 0.4$ it is zero, and one round hits the target. Any value below 0.8 converges.

The plate has many modes, each with its own ratio, and no $\omega$ suits all of them. The largest ratio sets the limit $\omega < 2/(1 + 7.25) = 0.24$. The high modes, which carry little water, then converge slowly. With $\omega = 0.2$ it takes 60 rounds to reach a residual of $10^{-8}$ (orange curve).

It would be better to learn the right fraction on the way. If the last two rounds with factor $\omega_{k-1}$ changed the residual from $r_{k-1}$ to $r_k$, a straight line through these two points tells where it would vanish. For one unknown this gives $`\omega_k = -\omega_{k-1}\,r_{k-1}/(r_k - r_{k-1})`$. For vectors one takes the best fit,

```math
\omega_k = -\omega_{k-1}\,
\frac{\mathbf{r}_{k-1}\cdot(\mathbf{r}_k - \mathbf{r}_{k-1})}{|\mathbf{r}_k - \mathbf{r}_{k-1}|^2}
```

This is **Aitken's method**. It needs nothing that is not already there, and it fits into a few lines of code between the two solvers. It halves the work here, to 29 rounds (blue curve). Over 400 time steps it takes 25 rounds on average, and the result agrees with the monolithic solution to $4\times10^{-9}$.

Each round is a complete solution of the flow, so 25 is still expensive. The tolerance of $10^{-8}$ was chosen to demonstrate convergence; $10^{-3}$ or $10^{-4}$ is usual and takes fewer. **Quasi-Newton methods** use the residuals of all previous rounds, not only the last two, to estimate how the interface responds, and typically need fewer rounds. They are the standard in coupling libraries. One can also give both solvers a mixture of motion and load (Robin conditions), which removes much of the added mass from the exchange.

One consequence is surprising. The factor per round is $m_a/(m_s + \beta\Delta t^2\lambda)$, with $\lambda$ the stiffness per unit area of the mode and $\beta = \frac14$ for Newmark's rule. A *larger* time step makes it smaller, and the rounds converge better. In nearly every other implicit method it is the other way round.

## Passing the Load Across

The two meshes seldom match. The flow needs thin cells at the wall, the structure does not. Suppose the motion is passed from the nodes of the structure to the nodes of the fluid by interpolation, written as a matrix, $\mathbf{d}_f = \mathbf{H}\mathbf{d}_s$. How should the forces go back?

One may interpolate the pressure at the structural nodes and multiply by the area of each. Or one may ask that no energy is lost on the way. The work of the forces must be the same on both sides, for every motion:

$$
\mathbf{d}_s^T\mathbf{f}_s = \mathbf{d}_f^T\mathbf{f}_f = \mathbf{d}_s^T\mathbf{H}^T\mathbf{f}_f
\qquad \Longrightarrow
\qquad \mathbf{f}_s = \mathbf{H}^T\mathbf{f}_f
$$

This **conservative** mapping hands every fluid force to the neighbouring structural nodes in proportion to their closeness. Since a uniform motion is interpolated exactly, the total force is preserved exactly.

![A pressure load with a narrow peak passed to a coarser and to a finer structural mesh by two methods](../../../scripts/algorithms/fluid_loading_partitioned_fsi/interface_transfer.png)

On the left a fine fluid mesh with 41 nodes passes a pressure with a narrow peak to 8 structural nodes. Interpolation reads the pressure at the 8 places and misses most of the peak. It loses 9% of the force. The conservative mapping loses nothing.

On the right the roles are reversed. Now the structure is finer, and the conservative mapping goes wrong in its own way. The total is right, but the force sits in spikes at the nodes next to the fluid nodes, and the nodes in between get none. A thin shell would show dents that do not exist. Interpolation is smooth here and has practically the right total.

So the choice depends on which mesh is finer. The rule for practice is to compare the total force and moment on both sides in every run, and to look at the transferred load once with one's own eyes.

## Moving the Mesh

When the wall moves, the fluid mesh must follow. The nodes at the wall are given, those far away stay, and the ones between are moved smoothly, for instance by solving a diffusion equation for the displacement, or by treating the mesh as an elastic body with stiff small cells. When the motion is too large for that, there are overlapping meshes, remeshing, and methods in which the body moves through a fixed mesh.

The equations then have to be written for moving cells. This is called the **ALE** form, for arbitrary Lagrangian–Eulerian. What matters is that the fluid crosses a face with the velocity $\mathbf{u} - \mathbf{w}$ relative to it, where $\mathbf{w}$ is the velocity of the face:

```math
\frac{d}{dt}\int_{V(t)}\phi\, dV +
\oint_{\partial V(t)}\phi\,(\mathbf{u} - \mathbf{w})\cdot\mathbf{n}\, dA = 0
```

for a quantity $\phi$ carried by the flow. This hides a trap. Take a uniform flow with $\phi = 1$ everywhere. Nothing should happen, however the mesh wobbles. For one cell in one dimension, with faces that move at $w_L$ and $w_R$, the balance over a step is

```math
V^{n+1}\phi^{n+1} = V^n + \Delta t\,(w_R - w_L)
```

So $\phi^{n+1} = 1$ only if $`V^{n+1} - V^n = \Delta t\,(w_R - w_L)`$. The new volume comes from the new positions of the nodes. If $w$ is taken from somewhere else, say the velocity at the start of the step, the two sides differ, and fluid appears from nowhere. This requirement is the **geometric conservation law**.

![A uniform field carried through an oscillating mesh with two ways of computing the mesh velocity, and the largest error against time](../../../scripts/algorithms/fluid_loading_partitioned_fsi/moving_mesh.png)

The mesh in the test has 40 cells, and its nodes swing by up to a tenth of its length. With the velocity at the start of the step, the constant is off by up to 6%. Halving the time step halves the error, so it would go away, slowly. The blue line uses $w = (x^{n+1} - x^n)/\Delta t$, the distance each face has really moved. The error is $4\times10^{-16}$. The better way costs nothing. In three dimensions the corresponding quantity is the volume swept by each face.

It is a good first test for any solver with a moving mesh: shake the mesh in a uniform stream and see whether the stream notices.

## Before You Trust It

Start the coupled run from a flow that has been computed with the structure held fixed. Released into an unfinished flow, the structure gets a blow that has nothing to do with the problem. During the run, watch the number of rounds per step, the residual at the interface, and the forces on both sides.

For verification, a benchmark by Turek and Hron is widely used, an elastic flag behind a cylinder in a laminar channel flow, with reference values for steady and for oscillating cases. Test the flow solver alone, the structure alone, and only then both together. The note on [verification and validation](../../numerical/cfd/verification_and_validation.md) explains why the order matters.

The analysis in this note rests on an incompressible fluid and a linear structure. In a compressible fluid the pressure needs time to answer, and for very small time steps explicit coupling can become stable. Between these limits, when in doubt, estimate $m_a/m_s$ first. It takes one line and decides the method.

## Related Scripts

- [Partitioned Fluid–Structure Coupling and the Added-Mass Instability](../../../scripts/algorithms/fluid_loading_partitioned_fsi/): couples a structure solver and a fluid solver through their interface in the Dirichlet–Neumann way used by partitioned FSI codes, and shows that explicit coupling becomes unstable once the added mass of the fluid exceeds the structural mass, whatever the time step, while implicit coupling with Aitken relaxation converges to the monolithic solution.
- [Surface Force Integration over Boundary Faces](../../../scripts/algorithms/fluid_loading_surface_force_integration/): integrates a surface pressure and wall-shear field over the flat faces of a body into a force and a moment, the same face sum a CFD code uses to report drag, lift and moment coefficients.
- [Vortex-Induced Vibration with a Wake Oscillator](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/): models vortex-induced vibration of an elastically mounted cylinder with the coupled structure and van der Pol wake oscillators of Facchinetti, de Langre and Biolley (2004).

## Exercises

**Exercise 1.** A structure of 10 kg on a spring of 4000 N/m is coupled explicitly to water with an added mass of 8 kg. Is the scheme stable? What if fouling adds another 3 kg of entrained water to $m_a$?

<details>
<summary>Answer</summary>

$8/10 < 1$, so it is stable, for every time step. With $m_a = 11$ kg it is not. The error grows by about 1.1 per step, a factor of $`1.1^{100} = 14\,000`$ in a hundred steps. A scheme that worked for one case can fail for a slightly different one.

</details>

**Exercise 2.** Do two rounds of Aitken's method for the small example of this note ($m_s = 10$ kg, $m_a = 15$ kg, $F_0 = 100$ N), working with the acceleration. Start with $a_0 = 0$ and $\omega_0 = 0.1$.

<details>
<summary>Answer</summary>

The reply to $a$ is $\tilde a = (100 - 15a)/10$ and the residual $r = \tilde a - a = 10 - 2.5a$. Round one: $r_0 = 10$ and $a_1 = 1$. Round two: $r_1 = 7.5$, so $\omega_1 = -0.1 \times 10/(7.5 - 10) = 0.4$ and $a_2 = 1 + 0.4 \times 7.5 = 4$. That is exact. For one unknown and a linear problem the method always arrives after two rounds.

</details>

**Exercise 3.** The structure has nodes at $x = 0$ and $1$ m, the fluid at $0, 0.25, 0.5, 0.75, 1$ m, each with a force of 1 N. Find the structural forces with the conservative mapping and with a mapping that copies the force of the nearest fluid node.

<details>
<summary>Answer</summary>

The node at 0 receives $1 + 0.75 + 0.5 + 0.25 + 0 = 2.5$ N, and so does the other: 5 N in total, as on the fluid side. Copying gives 1 N at each, 2 N in total. Forces must not be interpolated like pressures; 60% of the load has disappeared.

</details>

**Exercise 4.** How thick would the steel plate on 0.2 m of water have to be for explicit coupling to be stable?

<details>
<summary>Answer</summary>

$`7850\,h > 572`$ gives $h > 73$ mm. Nobody will make the plate seven times thicker to please the solver. The coupling must change, not the plate.

</details>

**Exercise 5.** A cell has the faces $x_L = 0$ and $x_R = 1 + 0.5t^2$ (metres, seconds). Take one step from $t = 0$ to $0.2$ s in a uniform field $\phi = 1$. Compute the new $\phi$ with the face velocity at the start of the step, at the end, and with the swept distance.

<details>
<summary>Answer</summary>

The volume grows from 1 to 1.02. The face velocity is $t$: at the start 0, at the end 0.2 m/s. Then $\phi = 1/1.02 = 0.980$ with the first and $(1 + 0.2 \times 0.2)/1.02 = 1.020$ with the second. The swept distance is 0.02, so $\phi = 1.02/1.02 = 1$.

</details>

## References

- Bungartz, H.-J., and Schäfer, M. (eds.), *Fluid-Structure Interaction: Modelling, Simulation, Optimisation*, Lecture Notes in Computational Science and Engineering 53, Springer, 2006.
- Hou, G., Wang, J., and Layton, A., "Numerical methods for fluid-structure interaction: a review", *Communications in Computational Physics* 12(2), 337–377, 2012.
- Causin, P., Gerbeau, J.-F., and Nobile, F., "Added-mass effect in the design of partitioned algorithms for fluid-structure problems", *Computer Methods in Applied Mechanics and Engineering* 194(42–44), 4506–4527, 2005.
- Küttler, U., and Wall, W. A., "Fixed-point fluid-structure interaction solvers with dynamic relaxation", *Computational Mechanics* 43(1), 61–72, 2008.
- Degroote, J., Bathe, K.-J., and Vierendeels, J., "Performance of a new partitioned procedure versus a monolithic procedure in fluid-structure interaction", *Computers & Structures* 87(11–12), 793–801, 2009.
- Badia, S., Nobile, F., and Vergara, C., "Fluid-structure partitioned procedures based on Robin transmission conditions", *Journal of Computational Physics* 227(14), 7027–7051, 2008.
- Farhat, C., Lesoinne, M., and LeTallec, P., "Load and motion transfer algorithms for fluid/structure interaction problems with non-matching discrete interfaces", *Computer Methods in Applied Mechanics and Engineering* 157(1–2), 95–114, 1998.
- Farhat, C., Geuzaine, P., and Grandmont, C., "The discrete geometric conservation law and the nonlinear stability of ALE schemes for the solution of flow problems on moving grids", *Journal of Computational Physics* 174(2), 669–694, 2001.
- Thomas, P. D., and Lombard, C. K., "Geometric conservation law and its application to flow computations on moving grids", *AIAA Journal* 17(10), 1030–1037, 1979.
- Turek, S., and Hron, J., "Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow", in Bungartz, H.-J., and Schäfer, M. (eds.), *Fluid-Structure Interaction*, LNCSE 53, Springer, 371–385, 2006.
