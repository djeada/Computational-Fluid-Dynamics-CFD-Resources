# Finite Volume Discretization on General Meshes

On a line, two neighbouring cells meet at a point and the difference of their values, divided by their distance, is the gradient there. On a mesh around a car, none of this is quite true any more. The cells are tetrahedra, prisms and polyhedra. The line from one cell centre to the next crosses the common face at an angle and misses its middle.

The balance of [The Finite Volume Method](intro.md) does not mind. It only wants the flux through every face. The question of this note is how to get a good flux from two cell values that sit in the wrong places. The answer is always the same: do the simple thing along the line between the centres, and add a correction built from the gradient in the cells. We will see that leaving out the correction does not merely make the result less accurate. It makes the computation converge to the wrong answer.

## What the Mesh Must Tell the Solver

The flux balance contains only a few geometric quantities. For every face these are the **area vector** $\mathbf{S}_f$, which points along the normal and is as long as the face is large, and the face centroid $\mathbf{x}_f$. For every cell they are the volume $V_P$ and the centroid $\mathbf{x}_P$. The volume follows from the faces: the divergence of the position vector $\mathbf{x}$ is $3$, so the divergence theorem gives

$$
V_P = \frac13\sum_f \mathbf{x}_f\cdot\mathbf{S}_f
$$

with $\frac12$ in place of $\frac13$ in two dimensions. The same theorem applied to a constant gives $\sum_f\mathbf{S}_f = 0$ for any closed cell. Mesh checkers test this, because a cell that violates it produces a flux out of a uniform field.

A face between two cells is stored once. One of the cells is called its *owner* $P$, the other its *neighbour* $N$, and $\mathbf{S}_f$ points from $P$ to $N$. The vector between the centroids is $\mathbf{d} = \mathbf{x}_N - \mathbf{x}_P$.

![Notation in one dimension, and two polygonal cells with the vectors used for the diffusion flux](../../../scripts/plots/control_volume_stencil/control_volume_stencil.png)

Look at the lower part. Two things are wrong with this pair of cells, and they have names. The dashed vector $\mathbf{d}$ is not perpendicular to the face; it makes an angle of $23^\circ$ with $`\mathbf{S}_f`$. This is **non-orthogonality**. And $`\mathbf{d}`$ crosses the face at $`\mathbf{x}_{f'}`$, not at the centroid $\mathbf{x}_f$. The offset $`\mathbf{m} = \mathbf{x}_f - \mathbf{x}_{f'}`$ is **skewness**.

With one value per face, the balance of a cell for the transport equation of a scalar $\phi$ reads

$$
\frac{\partial(\rho\phi)_P}{\partial t}V_P + \sum_f
F_f\phi_f = \sum_f\Gamma_f(\nabla\phi)_f\cdot\mathbf{S}_f + S_PV_P,
\qquad F_f = (\rho\mathbf{u})_f\cdot\mathbf{S}_f
$$

where $F_f$ is the mass flow rate through the face, $\Gamma$ the diffusion coefficient and $S$ a source. The sections below take these terms one after the other. The choice of $\phi_f$ in the convection term has a note of its own, [Convection Schemes](convection_schemes.md).

## Diffusion Through a Slanted Face

The diffusive flux needs the derivative of $\phi$ along the normal of the face. The two cell values give the derivative along $\mathbf{d}$. On an orthogonal mesh these are the same thing, and the flux is $|\mathbf{S}_f|(\phi_N - \phi_P)/|\mathbf{d}|$.

If they differ, split the area vector into a part along $\mathbf{d}$ and a remainder, $\mathbf{S}_f = \boldsymbol\Delta + \mathbf{k}$. For the first part the cell values suffice. For the second we need the gradient:

```math
(\nabla\phi)_f\cdot\mathbf{S}_f \approx |\boldsymbol\Delta|\,
\frac{\phi_N - \phi_P}{|\mathbf{d}|} + \mathbf{k}\cdot(\nabla\phi)_f
```

The first term couples only the two cells and goes into the matrix. The second involves the neighbours of the neighbours through the gradient. It is computed from the previous iterate and moved to the right-hand side.

The length of $\boldsymbol\Delta$ is free, since $\mathbf{k}$ makes up for whatever is chosen. Jasak (1996) compared three choices. Let $\theta$ be the angle between $\mathbf{d}$ and $\mathbf{S}_f$:

| Approach | $\lvert\boldsymbol\Delta\rvert$ | Property |
| --- | --- | --- |
| minimum correction | $\lvert\mathbf{S}_f\rvert\cos\theta$ | $\mathbf{k}$ is as short as possible |
| orthogonal correction | $\lvert\mathbf{S}_f\rvert$ | same matrix as on an orthogonal mesh |
| over-relaxed | $\lvert\mathbf{S}_f\rvert/\cos\theta$ | $\mathbf{k}$ is perpendicular to $\mathbf{S}_f$ |

**Example.** A face has $\mathbf{S}_f = (0.1, 0)\ \text{m}^2$ and the centres are $\mathbf{d} = (0.2, 0.05)\ \text{m}$ apart, an angle of $14^\circ$. The temperature rises linearly with the gradient $\mathbf{g} = (4, 8)\ \text{K/m}$. The exact answer is $\mathbf{g}\cdot\mathbf{S}_f = 0.4\ \text{K m}$. The cell values differ by $\mathbf{g}\cdot\mathbf{d} = 1.2\ \text{K}$.

| Approach | $\boldsymbol\Delta$ | $\mathbf{k}$ | along $\mathbf{d}$ | correction | sum |
| --- | --- | --- | --: | --: | --: |
| minimum | $(0.0941, 0.0235)$ | $(0.0059, -0.0235)$ | $0.565$ | $-0.165$ | $0.400$ |
| orthogonal | $(0.0970, 0.0243)$ | $(0.0030, -0.0243)$ | $0.582$ | $-0.182$ | $0.400$ |
| over-relaxed | $(0.1000, 0.0250)$ | $(0, -0.0250)$ | $0.600$ | $-0.200$ | $0.400$ |

All three are exact once the correction is included. Without it they overestimate the flux by 41% to 50%, at an angle of only $14^\circ$. The two-point difference mistakes the strong variation along the face for a variation across it.

### What Happens Without the Correction

One might hope that such an error disappears when the mesh is refined. It cannot, because refining a mesh of slanted cells makes smaller slanted cells with the same angle. The test below solves $-\nabla^2\phi = f$ with a known smooth solution of height $1$ on a sheared square.

![A mesh sheared by 45 degrees, the error with and without correction, and the number of corrector iterations against the angle](../../../scripts/plots/control_volume_stencil/control_volume_sheared_mesh.png)

In the middle panel the error without correction is $0.32$ on $8 \times 8$ cells and $0.34$ on $64 \times 64$. The scheme converges, but to the solution of a different equation. With the correction the error falls from $0.029$ to $0.0006$, by nearly four with each halving of $h$.

The right panel shows the price. The correction uses an old gradient, so the system is solved repeatedly until nothing changes. On this mesh of $16 \times 16$ cells the minimum-correction split stops converging just above $30^\circ$ and the orthogonal one just above $40^\circ$; the red crosses mark the last angle that worked. The over-relaxed split converges at every angle shown. It moves the largest part of the flux into the matrix, where it is treated implicitly. This is why it is the usual default.

The uniform shear of this test is a mild case. On real meshes with angles beyond about $70^\circ$ the corrections often destabilise the solution, and codes offer to limit them. A limited correction buys stability with exactly the error of the red curve. It is better to repair the mesh; see [Mesh Quality](../../../practice/mesh_generation/mesh_quality.md).

## The Gradient in a Cell

The corrections need $\nabla\phi$ in each cell, and so do second-order convection schemes. There are two common ways to get it.

**Green–Gauss.** The divergence theorem turns the mean gradient into a sum over the faces:

```math
(\nabla\phi)_P \approx \frac{1}{V_P}\sum_f\phi_f\,\mathbf{S}_f
```

It is exact for a linear field if the face values are exact at the centroids. Interpolated values are not, as soon as the mesh is skewed. The gradient then has an error that does not vanish with refinement.

**Least squares.** Ask for the vector $\mathbf{g}$ that best explains the differences to all neighbours, the minimum of $\sum_N w_N(\phi_N - \phi_P - \mathbf{g}\cdot\mathbf{d}_N)^2$. Setting the derivative to zero gives a small system for each cell:

```math
\left(\sum_N w_N\,\mathbf{d}_N\mathbf{d}_N^T\right)\mathbf{g} = \sum_N
w_N\,\mathbf{d}_N(\phi_N - \phi_P)
```

The matrix depends only on the mesh and is inverted once. Try it on a triangular cell whose neighbours lie at $\mathbf{d} = (1, 0)$, $(0, 2)$ and $(-1, -1)$, with $\phi_N - \phi_P = 4$, $16$ and $-12$. With equal weights,

```math
\begin{pmatrix} 2 & 1 \\ 1 & 5 \end{pmatrix}\mathbf{g} = \begin{pmatrix} 4 + 12 \\ 32 + 12 \end{pmatrix} = \begin{pmatrix} 16 \\ 44 \end{pmatrix}
\quad\Longrightarrow\quad \mathbf{g} = \begin{pmatrix} 4 \\ 8 \end{pmatrix}
```

The three differences were taken from a linear field with this gradient, and the method recovers it on this irregular arrangement. That is its strength. Its weakness is the boundary layer. In flat cells on a curved wall, the distant neighbours along the wall dominate the fit unless they are given small weights, commonly $w_N = 1/|\mathbf{d}_N|^2$, and even then the gradient can be badly wrong (Mavriplis 2003).

## The Value at a Face

Linear interpolation between the two centres gives

```math
\phi_{f'} = w_f\,\phi_P + (1 - w_f)\,\phi_N,
\qquad
w_f = \frac{(\mathbf{x}_N - \mathbf{x}_f)\cdot\mathbf{S}_f}{\mathbf{d}\cdot\mathbf{S}_f}
```

The nearer cell gets the larger weight. The result belongs to the point $\mathbf{x}_{f'}$, where $\mathbf{d}$ crosses the face. The midpoint rule wants the value at the centroid. The **skewness correction** walks the remaining distance with the gradient:

$$
\phi_f = \phi_{f'} + \mathbf{m}\cdot(\nabla\phi)_{f'}
$$

A diffusion coefficient that jumps at the face needs another kind of average. Let steel ($50\ \text{W/(m K)}$) touch insulation ($0.04$), with the face halfway between the centres. The arithmetic mean says $25$, and the insulation has lost its effect. But heat has to pass through both halves one after the other, like a current through two resistors in series. The resistances add, which gives the harmonic mean

$$
\Gamma_f = \frac{2}{1/50 + 1/0.04} = 0.080\ \text{W/(m K)}
$$

(Patankar 1980). For unequal distances each resistance is weighted with its distance to the face.

## Source Linearization

Sources often depend on the unknown itself: a reaction consumes what is there, turbulent energy is destroyed in proportion to its amount. Suppose the balance of a cell, with its neighbours held fixed, is

$$
\phi - 1 = S(\phi),
\qquad S = 3 - 2\phi^2
$$

The solution is $\phi = 1.1861$. An obvious iteration computes the source from the old value. Starting at $\phi = 1$ it gives $1 + 3 - 2 = 2$, then $1 + 3 - 8 = -4$, then $-28$. It explodes.

Now replace the source by its tangent at the old value $\phi^*$,

```math
S \approx S_c + S_p\,\phi,
\qquad S_p = \left(\frac{dS}{d\phi}\right)^*,
\qquad S_c = S^* - S_p\,\phi^*
```

Here $S_p = -4\phi^*$ and $`S_c = 3 + 2\phi^{*2}`$. Moving the part with $`\phi`$ to the left gives $`(1 + 4\phi^*)\phi = 4 + 2\phi^{*2}`$, and from the same start the values are $1.2$, $1.18621$ and $1.18614$. Three steps are enough.

In the matrix, $-S_pV_P$ is added to the diagonal. If $S_p$ is negative the diagonal grows and the system becomes easier to solve. If the slope is positive, the same recipe would weaken it. The rule is therefore to linearize sinks and to leave growing sources on the right-hand side.

## Time Terms and Under-Relaxation

An implicit Euler step contributes $\rho V_P/\Delta t$ to the diagonal and the same amount times the old value to the right-hand side. Like a sink, it strengthens the diagonal, the more so the smaller $\Delta t$ is. This is why transient equations are easier for an iterative solver than steady ones. More accurate formulas are compared in [Time Integration](../cfd/time_integration.md).

Steady solvers borrow the trick. **Under-relaxation** with a factor $0 < \alpha \le 1$ divides the diagonal coefficient $a_P$ by $\alpha$ and adds $\frac{1 - \alpha}{\alpha}a_P\phi_P^{\text{old}}$ on the right. When the iteration has converged the two additions cancel, so the solution does not depend on $\alpha$. Along the way they act like a time step.

## Assembly into a Sparse Matrix

All pieces come together in two loops, one over cells and one over faces. With upwind convection and the implicit part of diffusion:

```text
A = 0, b = 0
for each cell P:
    A[P,P] += rho_P V_P / dt - S_p,P V_P
    b[P]   += S_c,P V_P + rho_P V_P / dt * phi_P_old
for each interior face f with owner O and neighbour N:
    F   = mass flux from O to N through f
    aD  = Gamma_f |Delta_f| / |d_f|
    A[O,O] += aD + max(F, 0);   A[O,N] += -aD + min(F, 0)
    A[N,N] += aD + max(-F, 0);  A[N,O] += -aD - max(F, 0)
    c = explicit part of the flux out of O (non-orthogonal correction,
        deferred correction of the convection scheme)
    b[O] -= c;  b[N] += c
for each boundary face b with owner P:
    add the boundary-condition terms to A[P,P] and b[P]
```

The explicit flux `c` is subtracted from one cell and added to the other, so corrections cannot spoil conservation. A row has one entry for the cell and one for each neighbour: 7 on hexahedra, 5 on tetrahedra. A million-cell hexahedral mesh has about seven million non-zero entries out of $10^{12}$.

With diffusion alone the matrix is symmetric, and conjugate gradients or multigrid can be used. Convection makes it unsymmetric. The upwind form keeps the off-diagonal entries negative and the diagonal dominant, which guarantees a bounded solution. See [Direct and Iterative Solvers](../cfd/direct_and_iterative_solvers.md).

### Boundary Faces

A boundary face has an owner but no neighbour. With $\mathbf{d}_b = \mathbf{x}_b - \mathbf{x}_P$, the distance from the centre to the face, the usual conditions become:

| Condition | Diffusive flux into the cell | Convected value |
| --- | --- | --- |
| fixed value $\phi_b$ | $`\Gamma_b\lvert\boldsymbol\Delta_b\rvert(\phi_b - \phi_P)/\lvert\mathbf{d}_b\rvert`$ plus correction | $\phi_b$ at an inflow, $\phi_P$ at an outflow |
| fixed flux $q_b$ | $q_b\lvert\mathbf{S}_b\rvert$ | $\phi_P + q_b\lvert\mathbf{d}_b\rvert/\Gamma_b$ |
| zero gradient (outflow) | $0$ | $\phi_P$ |
| symmetry plane | $0$ | none, no mass crosses |

[Boundary Conditions](../cfd/boundary_conditions.md) discusses which of them a flow problem needs.

## How Far This Can Be Trusted

On a smooth mesh the scheme is second order. A mesh spoils this in three ways. Skewness that is not corrected leaves an error of first order in the face values. Sudden jumps in cell size prevent errors on opposite faces from cancelling; a growth of 20% per cell is a common limit. Very flat cells make the matrix ill-conditioned and gradients unreliable.

The corrections themselves need care. They lag one iteration behind, so a transient computation with a single corrector per time step is less accurate than its formal order on a slanted mesh. And they are not bounded: $\mathbf{k}\cdot\nabla\phi$ can push a concentration below zero even when every matrix coefficient has the right sign. For this reason gradients are often limited near steep fronts (Barth and Jespersen 1989).

## Related Scripts

- [Control-Volume Stencil](../../../scripts/plots/control_volume_stencil/): draws the notation of the finite volume method: a 1D cell-centred grid with nodes W, P, E and faces w, e, and two unstructured 2D cells with the face area vector, the vector between the cell centroids and the split of the face area vector used to correct the diffusion flux on non-orthogonal meshes.
- [1D Finite-Volume Convection–Diffusion](../../../scripts/algorithms/fvm_convection_diffusion_1d/): solves steady 1D convection–diffusion with the finite volume method using central, upwind, hybrid, power-law and QUICK face values, and compares each with the exponential exact solution.
- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [Raindrops on a Pond: Shallow-Water Ripples](../../../scripts/simulations/shallow_water_ripples/): simulates raindrops falling on a square basin of still water by solving the 2D shallow-water equations with a conservative finite-volume scheme, and animates the free surface as shaded relief.
- [Rayleigh-Taylor Instability](../../../scripts/simulations/rayleigh_taylor_instability/): simulates the Rayleigh-Taylor instability of heavy fluid resting on light fluid in a tall 2D box and animates how a rippled interface grows into rising bubbles and falling mushroom-shaped spikes.
- [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/): solves the 2D compressible Euler equations for a Mach 3 stream that meets a forward-facing step in a wind tunnel, the benchmark of Woodward and Colella (1984), and animates the shock pattern that forms.
- [Checkerboard Pressure on a Collocated Grid](../../../scripts/plots/checkerboard_pressure/): shows why a collocated finite-volume grid with linearly interpolated face pressures cannot see a checkerboard pressure field: the cell pressure gradient and the pressure equation built from it both vanish for $p_i = (-1)^i$.
- [SIMPLE in a 1D Converging Nozzle](../../../scripts/algorithms/simple_1d_nozzle/): solves steady, incompressible, frictionless flow through a converging nozzle with the SIMPLE and SIMPLEC pressure–velocity coupling algorithms on a staggered grid, and compares the converged mass flow and pressure with Bernoulli's equation.
- [Sod Shock Tube](../../../scripts/simulations/sod_shock_tube/): animates Sod's shock tube, the standard test of compressible-flow solvers, computed with a first-order Godunov scheme and a second-order MUSCL–Hancock scheme and compared with the exact Riemann solution at every frame.

## Exercises

**Exercise 1.** A triangular cell has the corners $(0,0)$, $(2,0)$ and $(0,1)$. Write down the three area vectors (unit depth), check that they add up to zero, and compute the area from $\frac12\sum\mathbf{x}_f\cdot\mathbf{S}_f$.

<details>
<summary>Answer</summary>

The outward vectors are $(0, -2)$ for the bottom, $(1, 2)$ for the slanted side and $(-1, 0)$ for the left side. Their sum is zero. The face centres are $(1, 0)$, $(1, 0.5)$ and $(0, 0.5)$, and the products are $0$, $2$ and $0$. Half the sum is $1$, the area of the triangle.

</details>

**Exercise 2.** Cell centres lie at $x_P = 0$ and $x_N = 0.3$, the face at $x_f = 0.1$. With $\phi_P = 2$ and $\phi_N = 5$, find the interpolated face value. What is wrong with the simple average?

<details>
<summary>Answer</summary>

$w_f = (0.3 - 0.1)/0.3 = \frac23$, so $`\phi_f = \frac23 \times 2 + \frac13 \times 5 = 3`$. The average $3.5$ is the value at $x = 0.15$, not at the face.

</details>

**Exercise 3.** Heat flows along a rod of length $0.5\ \text{m}$ with $k = 1000\ \text{W/(m K)}$ and cross-section $10^{-2}\ \text{m}^2$. The ends are at $100\ ^\circ\text{C}$ and $500\ ^\circ\text{C}$. Solve with five equal cells and check the heat flow.

<details>
<summary>Answer</summary>

The coefficient between neighbours is $kA/\Delta x = 1000 \times 0.01/0.1 = 100\ \text{W/K}$, and $200\ \text{W/K}$ at the ends, where the distance is half a cell. The first cell obeys $`300T_1 = 100T_2 + 200 \times 100`$, the interior ones $`T_i = (T_{i-1} + T_{i+1})/2`$, the last $`300T_5 = 100T_4 + 200 \times 500`$. The solution is $T = 140, 220, 300, 380, 460\ ^\circ\text{C}$, which is the exact linear profile. The heat entering on the hot side is $200 \times (500 - 460) = 8000\ \text{W}$ and the heat leaving on the cold side is $200 \times (140 - 100) = 8000\ \text{W}$.

</details>

**Exercise 4.** For the two cells in the figure, $\mathbf{S}_f = (3.2, -0.7)$ and $\mathbf{d} = (2.252, 0.435)$. Compute $\boldsymbol\Delta$ and $\mathbf{k}$ for the over-relaxed split and check that $\mathbf{k}$ is perpendicular to $\mathbf{S}_f$.

<details>
<summary>Answer</summary>

$\mathbf{S}_f\cdot\mathbf{S}_f = 10.73$ and $\mathbf{d}\cdot\mathbf{S}_f = 6.90$, so $`\boldsymbol\Delta = 1.555\,\mathbf{d} = (3.50, 0.68)`$ and $\mathbf{k} = (-0.30, -1.38)$. The product $`\mathbf{k}\cdot\mathbf{S}_f = -0.96 + 0.96 = 0`$. The matrix coefficient is $1/\cos 23.3^\circ = 1.09$ times what it would be for the same face on an orthogonal mesh with the same distance between centres.

</details>

**Exercise 5.** Turbulent kinetic energy is destroyed at the rate $\rho\varepsilon$. Codes write the sink as $`-(\rho\varepsilon^*/k^*)\,k`$ instead of $`-\rho\varepsilon^*`$. Show that both are the same at convergence, and explain why only the first keeps $k$ positive.

<details>
<summary>Answer</summary>

At convergence $`k = k^*`$, so the first form reduces to $`-\rho\varepsilon^*`$. In the first form the sink is proportional to the new $k$ and goes to the diagonal with a positive sign. All coefficients and the remaining right-hand side stay positive, so $k$ is positive. In the second form a fixed amount is subtracted from the right-hand side. If it exceeds what the neighbours and the production supply, the equation has a negative solution.

</details>

## References

- H. Jasak, *Error Analysis and Estimation for the Finite Volume Method with Applications to Fluid Flows*, PhD thesis, Imperial College of Science, Technology and Medicine, University of London, 1996.
- H. K. Versteeg, W. Malalasekera, *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd ed., Pearson Prentice Hall, 2007. Chapter 11.
- J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- F. Moukalled, L. Mangani, M. Darwish, *The Finite Volume Method in Computational Fluid Dynamics: An Advanced Introduction with OpenFOAM and Matlab*, Springer, 2016.
- S. V. Patankar, *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
- I. Demirdžić, S. Muzaferija, "Numerical method for coupled fluid flow, heat transfer and stress analysis using unstructured moving meshes with cells of arbitrary topology", *Computer Methods in Applied Mechanics and Engineering*, 125, 235–255, 1995.
- T. J. Barth, D. C. Jespersen, "The design and application of upwind schemes on unstructured meshes", AIAA Paper 89-0366, 1989.
- D. J. Mavriplis, "Revisiting the least-squares procedure for gradient reconstruction on unstructured meshes", AIAA Paper 2003-3986, 2003.
