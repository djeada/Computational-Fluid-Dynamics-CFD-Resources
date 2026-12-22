# The Finite Volume Method

Accountants do not try to know what every coin is doing. They draw a line around each account and record what crosses it. The finite volume method treats a fluid in the same way. It cuts the domain into cells, keeps one number per cell for the mass, momentum or energy inside it, and changes that number only by what flows through the faces.

The bookkeeping has a useful consequence. What leaves one cell enters its neighbour, so nothing can be created or lost inside the domain, however coarse the mesh and whatever the shape of the cells. This is why most general-purpose CFD codes, such as OpenFOAM, Fluent, STAR-CCM+ and SU2, are built on it.

It also has a difficulty. The numbers are kept inside the cells, but the fluxes are needed at the faces. This note derives the method, works through a problem with five cells by hand, and shows that the most natural guess for a face value can give a solution that is nonsense.

## The Balance of a Cell

Take a quantity $\phi$ carried by the fluid, per unit mass: a temperature, a concentration, a velocity component. It is swept along with velocity $\mathbf{u}$ and spreads by diffusion with a coefficient $\Gamma$. The total flux per unit area is

$$
\mathbf{J} = \rho\mathbf{u}\phi - \Gamma\nabla\phi
$$

Convection carries $\phi$ with the flow, diffusion carries it from high to low values. For a fixed cell of volume $V$ with faces $f$, the content changes by what the faces let in and by what a source $S$ produces inside:

```math
\frac{d}{dt}\int_V \rho\phi\, dV = -\sum_f \int_f \mathbf{J}\cdot\mathbf{n}\, dS +
\int_V S\, dV
```

The unit normal $\mathbf{n}$ points outward, so a positive $\mathbf{J}\cdot\mathbf{n}$ is a loss. Up to here nothing has been approximated. By the divergence theorem the statement is equivalent to the [transport equation](../cfd/governing_equations.md) $\partial(\rho\phi)/\partial t + \nabla\cdot\mathbf{J} = S$, but it makes sense even where $\phi$ jumps and has no derivative.

Two approximations are needed to compute with it. The integral over the cell is replaced by the value at the centroid times the volume. The integral over a face is replaced by the value at the face centre times the area. Both are midpoint rules. For a smooth function their errors are proportional to $h^2$, where $h$ is the cell size, because the linear variation on the two sides of the centre cancels. A finite volume scheme of this kind is therefore at most second order, no matter how cleverly the face values are found.

![A cell P with its neighbours W and E, and two polygonal cells sharing a face](../../../scripts/plots/control_volume_stencil/control_volume_stencil.png)

The upper part of the figure shows the notation in one dimension. The cell around the node $P$ has the neighbours $W$ (west) and $E$ (east) and the faces $w$ and $e$. The lower part, with cells of arbitrary shape, belongs to [Finite Volume Discretization on General Meshes](discretization.md).

Here the unknowns sit at the centres of the mesh cells. Some codes store them at the vertices instead and build a cell around each vertex. The balance is the same. On a mesh of tetrahedra there are five to six times as many cells as vertices, so the two choices differ in cost per mesh and in how boundaries are treated.

## Five Cells by Hand

Let $\phi$ be carried through a duct of length $L = 1\ \text{m}$ by a steady stream with constant $\rho u$. It is held at $\phi = 1$ at the inlet and $\phi = 0$ at the outlet. In the steady state the same amount must pass through every cross-section, so for each cell

$$
J_e - J_w = 0,
\qquad J = \rho u\phi - \Gamma \frac{d\phi}{dx}
$$

This is Example 5.1 of Versteeg and Malalasekera, with $\rho = 1\ \text{kg/m}^3$ and $\Gamma = 0.1\ \text{kg/(m s)}$. Five cells have the width $\Delta x = 0.2\ \text{m}$ and centres at $0.1, 0.3, \dots, 0.9\ \text{m}$.

The gradient at a face is easy: take the difference between the two neighbours. The value $\phi$ at a face lies halfway between two centres, so take the average. This is **central differencing**. For the face $e$,

```math
J_e = F\, \frac{\phi_P + \phi_E}{2} - D\,(\phi_E - \phi_P),
\qquad F = \rho u,
\qquad D = \frac{\Gamma}{\Delta x}
```

Here $F$ measures the strength of convection and $D$ that of diffusion. Insert this and the matching expression for $J_w$, and sort by unknowns:

$$
a_P\phi_P = a_W\phi_W + a_E\phi_E,
\qquad a_W = D + \frac{F}{2},
\qquad a_E = D - \frac{F}{2},
\qquad a_P = a_W + a_E
$$

At the ends the boundary value lies on the face itself, only half a cell from the nearest centre. The conductance there is $2D$ and the convected value is known. The inlet flux is $J = F\phi_{\text{in}} + 2D(\phi_{\text{in}} - \phi_1)$.

For a slow stream, $u = 0.1\ \text{m/s}$, we have $F = 0.1$ and $D = 0.5$. The five equations are

```math
\begin{aligned}
  1.55\,\phi_1 &= 0.45\,\phi_2 + 1.1 \\
  \phi_i &= 0.55\,\phi_{i-1} + 0.45\,\phi_{i+1}, \qquad i = 2, 3, 4 \\
  1.45\,\phi_5 &= 0.55\,\phi_4
\end{aligned}
```

and their solution can be compared with the exact one, $\phi = 1 - (e^{\rho ux/\Gamma} - 1)/(e^{\rho uL/\Gamma} - 1)$:

| $x$ \[m\] | $0.1$ | $0.3$ | $0.5$ | $0.7$ | $0.9$ |
| --- | --: | --: | --: | --: | --: |
| five cells | $0.9421$ | $0.8006$ | $0.6276$ | $0.4163$ | $0.1579$ |
| exact | $0.9388$ | $0.7964$ | $0.6225$ | $0.4100$ | $0.1505$ |

Five cells are enough to be right within $0.008$. Now check the books. Through the inlet passes $0.1 + (1 - 0.9421) = 0.1579$. Through the face between cells 1 and 2 passes

$$
0.1 \times \frac{0.9421 + 0.8006}{2} + 0.5 \times (0.9421 - 0.8006) = 0.0871 +
0.0708 = 0.1579
$$

Every other face gives the same number, to all digits the computer carries. The exact flux is $0.1582$. So the *amount* is slightly wrong, but it is the same amount everywhere. Conservation and accuracy are separate things.

### The Same Cells, a Faster Stream

Now raise the speed to $2.5\ \text{m/s}$, which makes $F = 2.5$. The exact solution stays close to $1$ almost to the end of the duct and drops to zero in a thin layer at the outlet, about $\Gamma/(\rho u) = 0.04\ \text{m}$ thick. Nothing else has changed. The result has:

![Central differencing and upwinding on 5 and on 20 cells against the exact solution](../../../scripts/algorithms/fvm_convection_diffusion_1d/fvm_convection_diffusion_1d.png)

| $x$ \[m\] | $0.1$ | $0.3$ | $0.5$ | $0.7$ | $0.9$ |
| --- | --: | --: | --: | --: | --: |
| exact | $1.0000$ | $1.0000$ | $1.0000$ | $0.9994$ | $0.9179$ |
| central | $1.0356$ | $0.8694$ | $1.2573$ | $0.3521$ | $2.4644$ |
| upwind | $0.9998$ | $0.9987$ | $0.9921$ | $0.9524$ | $0.7143$ |

Values of $1.26$ and $2.46$ are impossible. There is no source, and nothing larger than $1$ enters anywhere. The solver is not to blame either: these numbers solve the discrete equations exactly, and the flux through every face is the same, $2.4644$. The equations themselves are bad.

## Why the Average Fails

Look at the coefficient of the downstream neighbour, $a_E = D - F/2 = 0.5 - 1.25 = -0.75$. It is negative. Each equation now says that raising the value downstream *lowers* the value here. No physical process of convection or diffusion does that.

What matters is the ratio of the two effects over one cell, the **cell Péclet number**

```math
Pe_\Delta = \frac{F}{D} = \frac{\rho u\,\Delta x}{\Gamma}
```

Central differencing gives $a_E = D(1 - Pe_\Delta/2)$, which is negative as soon as $Pe_\Delta > 2$. In the slow stream $Pe_\Delta$ was $0.2$; in the fast one it is $5$.

When all coefficients are positive and $a_P$ is their sum, as in the slow case, each value is a weighted average of its neighbours. An average cannot lie outside the values that enter it, so no cell can exceed the boundary values. Such a scheme is called **bounded**. (In matrix language: positive coefficients and *diagonal dominance*, $\sum|a_{nb}| \le |a_P|$ with inequality in at least one row. This Scarborough criterion also guarantees that simple iterative solvers converge.)

We can even say what the wiggles look like. The interior equations have solutions of the form $\phi_i = A + B\lambda^i$. Substituting gives $a_E\lambda^2 - a_P\lambda + a_W = 0$, with the roots $1$ and $\lambda = a_W/a_E$. The exact solution has the same form with $\lambda = e^{Pe_\Delta}$: it grows by this factor from cell to cell. Compare:

| Scheme | $\lambda$ | $Pe_\Delta = 0.2$ | $Pe_\Delta = 5$ |
| --- | --- | --: | --: |
| exact | $e^{Pe_\Delta}$ | $1.2214$ | $148.4$ |
| central | $(2 + Pe_\Delta)/(2 - Pe_\Delta)$ | $1.2222$ | $-2.333$ |
| upwind | $1 + Pe_\Delta$ | $1.2000$ | $6.000$ |

For small $Pe_\Delta$ the central value is excellent. Beyond $2$ it is negative, and $\lambda^i$ changes sign from cell to cell. That is the sawtooth in the figure.

## Looking Upstream

In a fast stream, what is found at a face has come from upstream. A drop of dye shows up below the point where it was released, not above. The average gives both sides equal weight, even when the stream is so fast that nothing from downstream can reach the face.

The **upwind scheme** takes the hint literally and uses the value of the cell on the upstream side: $\phi_e = \phi_P$ for a flow from left to right. The coefficients become

$$
a_W = D + F,
\qquad a_E = D,
\qquad a_P = a_W + a_E
\qquad (F > 0)
$$

They are positive for any speed. The solution cannot leave the range of the boundary values, as the table and the figure confirm.

The price is accuracy. A one-sided value is only first-order accurate. Expand it about the face and the error of the convective flux turns out to be $`\frac12\rho u\,\Delta x\,d\phi/dx`$, which has the form of a diffusive flux. Upwinding behaves as if the fluid had an additional diffusivity

```math
\Gamma_{\text{num}} = \frac{\rho u\,\Delta x}{2} = \frac{Pe_\Delta}{2}\,\Gamma
```

On five cells that is $2.5$ times the real one, and it smears the outlet layer. The curve is smooth and looks plausible, which makes this error more dangerous than the sawtooth. Nobody overlooks a value of $2.46$.

The right panel of the figure offers the honest way out. With 20 cells $Pe_\Delta = 1.25$, and central differencing is bounded and close to the exact curve. Keeping $Pe_\Delta$ below $2$ needs $\Delta x < 0.08\ \text{m}$ here. In a real flow it is often out of reach. For air ($\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$) at $10\ \text{m/s}$ it would mean cells of $3\ \mu\text{m}$. For this reason a whole family of schemes has been invented between the two extremes, and [Convection Schemes](convection_schemes.md) describes them.

## What Conservation Is Good For

Add up the balances of all cells. Each interior face appears twice, once as a loss and once as a gain, and cancels. What is left is the balance of the whole domain:

```math
\frac{d}{dt}\sum_P \rho\phi_P V_P = -\sum_{f\,\in\,\text{boundary}} J_f A_f + \sum_P
S_PV_P
```

This holds for *any* formula for the face flux, good or bad, provided that both cells use the same one. Codes make sure of it by looping over the faces, computing each flux once, and subtracting it from one cell and adding it to the other.

Does it matter, if the scheme is accurate anyway? At a shock it does. The simplest equation that forms one is Burgers' equation, which can be written in two ways:

$$
\frac{\partial u}{\partial t} +
\frac{\partial}{\partial x}\left(\frac{u^2}{2}\right) = 0
\qquad \text{or}
\qquad \frac{\partial u}{\partial t} + u \frac{\partial u}{\partial x} = 0
$$

For smooth $u$ they are the same. Discretize both with upwind differences and let a jump from $1.2$ to $0.4\ \text{m/s}$ travel for one second. The flux balance across the jump requires the speed $(u_L + u_R)/2 = 0.8\ \text{m/s}$.

![A shock moved by a conservative and by a non-conservative scheme, on 100 and on 1600 cells](../../../scripts/algorithms/fvm_convection_diffusion_1d/fvm_conservation_burgers.png)

The scheme that balances the flux $u^2/2$ puts the jump at the right place even with 100 cells. The other one lets it travel at $0.66\ \text{m/s}$. With 1600 cells the jump is sharper and still in the wrong place, at $0.67\ \text{m/s}$. More cells do not help, because the scheme converges to something that is not a solution. A theorem of Lax and Wendroff (1960) gives the positive side: if a conservative and consistent scheme converges, its limit satisfies the integral balance, jumps included. This is the foundation of the [Riemann solvers](riemann_solvers.md) used for compressible flow.

## From One Balance to a Flow Solver

A finite volume code does for millions of cells what we did for five. It computes volumes, areas and centroids of the mesh. It approximates the fluxes on all faces, using face values for convection and gradients for diffusion, and puts the boundary conditions on the boundary faces. That gives one equation per cell, coupled to its direct neighbours, and the sparse system is handed to a [linear solver](../cfd/direct_and_iterative_solvers.md). In a flow problem the velocity in the coefficients is itself unknown, so the procedure is repeated until the [residuals](../cfd/iterative_convergence.md) are small. Incompressible flow needs an extra equation for the pressure, which is the topic of [Pressure–Velocity Coupling](pressure_velocity_coupling.md).

On a uniform rectangular grid the resulting equations are often identical to those of [finite differences](../fdm/intro.md). The methods part ways on irregular meshes, at boundaries and at shocks, where the balance still has a clear meaning and the derivative does not.

Two limits should be kept in mind. The midpoint rules restrict the method to second order; reaching higher orders requires several flux evaluations per face, which is what [discontinuous Galerkin methods](../high_order/intro.md) organise well. And exact conservation is no proof of a good answer. The absurd values of the central scheme conserved $\phi$ perfectly.

## Related Scripts

- [1D Finite-Volume Convection–Diffusion](../../../scripts/algorithms/fvm_convection_diffusion_1d/): solves steady 1D convection–diffusion with the finite volume method using central, upwind, hybrid, power-law and QUICK face values, and compares each with the exponential exact solution.
- [Control-Volume Stencil](../../../scripts/plots/control_volume_stencil/): draws the notation of the finite volume method: a 1D cell-centred grid with nodes W, P, E and faces w, e, and two unstructured 2D cells with the face area vector, the vector between the cell centroids and the split of the face area vector used to correct the diffusion flux on non-orthogonal meshes.
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [Raindrops on a Pond: Shallow-Water Ripples](../../../scripts/simulations/shallow_water_ripples/): simulates raindrops falling on a square basin of still water by solving the 2D shallow-water equations with a conservative finite-volume scheme, and animates the free surface as shaded relief.

## Exercises

**Exercise 1.** Pure convection, $`\partial\phi/\partial t + u\,\partial\phi/\partial x = 0`$ with $u = 1\ \text{m/s}$, is advanced with the explicit upwind balance on cells of $0.1\ \text{m}$ with $\Delta t = 0.05\ \text{s}$. The cells hold $(1, 1, 0, 0)$, and the first one is kept at $1$. Advance one step and check the balance of the last three cells.

<details>
<summary>Answer</summary>

Each cell receives $`u\,\Delta t\,\phi_{i-1}`$ and loses $`u\,\Delta t\,\phi_i`$, so $`\phi_i^{\text{new}} = \phi_i - 0.5(\phi_i - \phi_{i-1})`$. The new values are $1$, $1$, $0.5$, $0$. The content of the last three cells has grown by $0.1 \times 0.5 = 0.05$. The boundary fluxes brought in $0.05 \times 1$ and took out $0.05 \times 0$: the same.

</details>

**Exercise 2.** Water at $2\ \text{m/s}$ transports a tracer whose effective diffusivity is $\Gamma/\rho = 0.01\ \text{m}^2/\text{s}$. The cells are $20\ \text{mm}$ wide. Would you trust central differencing? How large is the numerical diffusivity of the upwind scheme? What cell size would make it 10% of the real one?

<details>
<summary>Answer</summary>

$Pe_\Delta = 2 \times 0.02/0.01 = 4$, above $2$, so central differencing can oscillate. The upwind scheme adds $`u\,\Delta x/2 = 0.02\ \text{m}^2/\text{s}`$, twice the real diffusivity. To bring it down to $0.001\ \text{m}^2/\text{s}$ the cells must be $1\ \text{mm}$ wide, twenty times smaller.

</details>

**Exercise 3.** Solve the slow case of this note ($F = 0.1$, $D = 0.5$) with three cells instead of five. Mind that $D$ changes. Compare the flux with the exact $0.1582$.

<details>
<summary>Answer</summary>

With $\Delta x = 1/3$, $D = 0.3$, so $a_W = 0.35$, $a_E = 0.25$ and the boundary conductance is $0.6$. The equations are $`0.95\phi_1 = 0.25\phi_2 + 0.7`$, $`0.6\phi_2 = 0.35\phi_1 + 0.25\phi_3`$ and $`0.85\phi_3 = 0.35\phi_2`$. From the third $`\phi_3 = 0.4118\phi_2`$, from the first $`\phi_1 = 0.7368 + 0.2632\phi_2`$. The second then gives $`\phi_2 = 0.6369`$, and so $\phi_1 = 0.9044$ and $\phi_3 = 0.2622$. The flux is $0.1 + 0.6(1 - 0.9044) = 0.1573$, about 0.5% too low. With five cells it was 0.2%.

</details>

**Exercise 4.** For $Pe_\Delta = 4$ find the growth factor $\lambda$ of the central and the upwind scheme and of the exact solution. What does the computed outlet layer look like in each case?

<details>
<summary>Answer</summary>

Central: $(2 + 4)/(2 - 4) = -3$. The deviation from the inlet value changes sign in each cell and triples towards the outlet, a sawtooth. Upwind: $1 + 4 = 5$. The profile is monotone, but one cell before the last it still deviates by a fifth of the last value. Exact: $e^4 = 54.6$. The layer is confined to the last cell.

</details>

**Exercise 5.** A student sets the diffusive conductance at the walls to $D$ instead of $2D$. Which boundary condition has actually been imposed, and does the scheme still conserve $\phi$?

<details>
<summary>Answer</summary>

A conductance $D = \Gamma/\Delta x$ belongs to a distance of a full cell. The diffusion acts as if the wall were half a cell farther away, outside the domain, and the same at the other end. For diffusion the duct has become longer by $\Delta x$, an error of first order. The scheme still conserves $\phi$, because interior faces are treated the same from both sides. Conservation does not detect a wrong boundary flux.

</details>

## References

- H. K. Versteeg, W. Malalasekera, *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd ed., Pearson Prentice Hall, 2007. Chapters 4 and 5.
- S. V. Patankar, *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
- J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- F. Moukalled, L. Mangani, M. Darwish, *The Finite Volume Method in Computational Fluid Dynamics: An Advanced Introduction with OpenFOAM and Matlab*, Springer, 2016.
- R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002.
- P. D. Lax, B. Wendroff, "Systems of conservation laws", *Communications on Pure and Applied Mathematics*, 13(2), 217–237, 1960.
