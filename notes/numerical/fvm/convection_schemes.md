# Convection Schemes for Finite Volume Methods

A puff of smoke drifting in a steady wind should arrive downstream looking exactly as it left. Move it across a grid with the simplest reliable scheme and it arrives as a wide, pale cloud. Move it with a more accurate scheme and it keeps its shape, but there are ripples around it, some of them with less than no smoke in them.

[The Finite Volume Method](intro.md) met the same two failures in a steady problem. The value at a face can be the average of the two cells, which is accurate but may oscillate, or the value of the upstream cell, which is safe but smears. This note asks how bad the smearing is, proves that no simple formula can avoid both faults, and then shows the way out: a scheme that looks at the solution and decides for itself.

Throughout, $U$ is the cell upstream of a face, $D$ the cell downstream, and $UU$ the one before $U$. The flow has speed $u$ and moves by $`C = u\,\Delta t/\Delta x`$ cells in a time step. This is the **Courant number**.

## How Much Upwinding Smears

Take a sharp step, $\phi = 1, 1, 1, 0, 0, 0$, and let it move half a cell per time step. With the upwind value, each cell gives away half of its content to the right and receives half of what is on its left:

$$
\phi_i^{\text{new}} = \phi_i - C(\phi_i - \phi_{i-1}) = \tfrac12\phi_i +
\tfrac12\phi_{i-1}
$$

After one step the front reads $1, \frac12, 0$. After two it reads $1, \frac34, \frac14, 0$. After $n$ steps it is spread over $n$ cells. The front travels at the right speed and never leaves the range from $0$ to $1$, but it is averaged away.

A Taylor series says what the averaging amounts to. Insert $`\phi_{i-1} = \phi - \Delta x\,\phi_x + \frac12\Delta x^2\phi_{xx} - \dots`$ and the corresponding series in time, and replace the time derivatives with the help of $\phi_t = -u\phi_x$. To leading order the scheme solves

```math
\frac{\partial\phi}{\partial t} + u
\frac{\partial\phi}{\partial x} = \frac{u\,\Delta x}{2}(1 - C)\,
\frac{\partial^2\phi}{\partial x^2}
```

The right-hand side is a diffusion term that nobody asked for. In a steady computation the factor $(1 - C)$ is absent and the **numerical diffusivity** is $`\frac12u\,\Delta x`$.

**Example.** A smoke puff with the profile $e^{-(x/w)^2}$ and $w = 0.05\ \text{m}$ is carried around a loop of $1\ \text{m}$ at $1\ \text{m/s}$, on 200 cells and with $C = 0.5$. The numerical diffusivity is $\frac12 \times 1 \times 0.005 \times 0.5 = 1.25\times10^{-3}\ \text{m}^2/\text{s}$, some 80 times that of air. Diffusion widens a Gaussian according to $w^2 \to w^2 + 4\Gamma t$, here from $0.0025$ to $0.0075\ \text{m}^2$, and its peak falls to

$$
\sqrt{\frac{0.0025}{0.0075}} = 0.577
$$

The computed peak, in the first panel of the figure further below, is $0.577$. The scheme really behaves like a thick fluid.

### False Diffusion Across the Stream

Diffusion along the stream often does little harm, because $\phi$ varies slowly in that direction. The damage is done when the flow crosses the grid at an angle. Upwinding then mixes along both grid directions and so also across the streamlines.

Let the flow run at $45^\circ$ over square cells. Each cell receives equal amounts from the west and from the south, so without any physical diffusion

$$
\phi_P = \frac{\phi_W + \phi_S}{2}
$$

With $\phi = 1$ entering from the left side and $\phi = 0$ from below, this can be filled in by hand from the corner outward. The exact solution is $1$ above the diagonal and $0$ below it. The first three rows and columns come out as

|  | first column | second | third |
| --- | --: | --: | --: |
| third row | $0.875$ | $0.6875$ | $0.5$ |
| second row | $0.75$ | $0.5$ | $0.3125$ |
| first row | $0.5$ | $0.25$ | $0.125$ |

![A step carried at 45 degrees across a 40 by 40 grid, with upwinding and with the van Leer limiter](../../../scripts/algorithms/tvd_limiters_advection/tvd_diagonal_flow.png)

On $40 \times 40$ cells the sharp edge has become a broad band after a few dozen cells. De Vahl Davis and Mallinson (1976) estimated this *false diffusion* for a flow at an angle $\theta$ to the grid:

```math
\Gamma_{\text{false}} = \frac{\rho U\,\Delta x\,\Delta y\,\sin 2\theta}{4\left(\Delta y\sin^3\theta + \Delta x\cos^3\theta\right)}
```

It vanishes when the flow follows the grid and is largest at $45^\circ$, where it is $\rho U\Delta x/(2\sqrt2)$ on square cells. For the figure ($U = 1$, $\Delta x = 1/40$) that is $\Gamma/\rho = 8.8\times10^{-3}$. By the middle of the diagonal, $0.707\ \text{m}$ from the corner, the edge should have the standard width $\sqrt{2 \times 0.0088 \times 0.707} = 0.112\ \text{m}$. The computed one is $0.112\ \text{m}$. The blue curve shows what a better scheme can do on the same grid.

## Better Formulas, New Trouble

The obvious remedy is a face value that uses more information. The common ones are fixed weighted sums of the three cells:

| Scheme | $\phi_f$ | Order |
| --- | --- | --: |
| upwind | $\phi_U$ | $1$ |
| central | $\frac12(\phi_U + \phi_D)$ | $2$ |
| linear upwind | $\frac32\phi_U - \frac12\phi_{UU}$ | $2$ |
| QUICK (Leonard 1979) | $\frac68\phi_U + \frac38\phi_D - \frac18\phi_{UU}$ | $3$ |

Linear upwind extends the straight line through $UU$ and $U$ to the face. QUICK puts a parabola through all three cells. (The order is that of the face value. With one value per face, the finite volume scheme as a whole stays second order.) On unstructured meshes, where there is no cell $UU$, linear upwind uses the gradient in the upstream cell: $\phi_f = \phi_U + (\nabla\phi)_U\cdot(\mathbf{x}_f - \mathbf{x}_U)$.

The last three belong to one family, $`\phi_f = \phi_U + \frac{1 + \kappa}{4}(\phi_D - \phi_U) + \frac{1 - \kappa}{4}(\phi_U - \phi_{UU})`$, with $\kappa = 1$, $-1$ and $\frac12$. Many codes let the user set $\kappa$.

An older idea is to switch. The *hybrid* scheme is central where the cell Péclet number $`Pe_\Delta = \rho u\,\Delta x/\Gamma`$ is below $2$ and upwind, without physical diffusion, where it is above. The *power-law* scheme (Patankar 1980) makes the transition smooth. Both are always bounded.

![Upwind, hybrid and QUICK on the convection-diffusion problem with 5 and 20 cells](../../../scripts/algorithms/fvm_convection_diffusion_1d/fvm_schemes_outlet_layer.png)

This is the five-cell duct of the introduction with $u = 2.5\ \text{m/s}$. QUICK follows the plateau better than upwinding, but on the coarse grid it overshoots to $2.50$ in the last cell. More accuracy has not bought any safety.

![Error of central, upwind, hybrid and QUICK against the number of cells](../../../scripts/algorithms/fvm_convection_diffusion_1d/fvm_schemes_convergence.png)

The error plot has two regimes. To the right of the dashed line the cells resolve the outlet layer, and everything except upwinding converges with second order. With 1280 cells upwinding has the error $9.7\times10^{-4}$ and QUICK $5.8\times10^{-6}$. To the left of the line, where most industrial meshes live, the ranking is reversed. The bounded schemes are the better ones, and hybrid behaves like upwind there.

## Godunov's Barrier

Is there a cleverer choice of weights that is second order *and* never overshoots? Godunov showed in 1959 that there is not. The argument fits on half a page.

Any scheme with fixed weights can be written $\phi_i^{\text{new}} = \sum_k c_k\phi_{i+k}$. Give it a step, zero on the left and one on the right. As $i$ increases, the new values are partial sums of the $c_k$. If one weight is negative, these sums go down at some point, and a wiggle has appeared where there was none. So all weights must be non-negative.

Second order requires that the scheme moves the functions $1$, $x$ and $x^2$ exactly by $C$ cells:

```math
\sum_k c_k = 1,
\qquad \sum_k k\, c_k = -C,
\qquad \sum_k k^2c_k = C^2
```

Read the $c_k$ as probabilities of the positions $k$. The mean is $-C$ and the mean square is $C^2$, so the variance is $C^2 - C^2 = 0$. All the weight must sit at the single position $k = -C$. This is only possible if $C$ is a whole number, and then the scheme merely copies cells.

The Lax–Wendroff scheme is the standard second-order formula for this equation. For $C = \frac12$ its weights are $\frac38, \frac34, -\frac18$. The last one is negative, and it shows at once: in the step $1, 1, 0, 0$ the cell just before the edge becomes $\frac38 + \frac34 - 0 = 1.125$.

## Letting the Solution Decide

The proof assumed that the weights are fixed. A scheme whose weights depend on the solution is not bound by it. Use the accurate formula where the solution is smooth and fall back to upwinding where it is not. To tell the two apart, compare neighbouring differences:

$$
r = \frac{\phi_U - \phi_{UU}}{\phi_D - \phi_U}
$$

On a smooth slope the two differences are nearly the same and $r \approx 1$. At a peak they have opposite signs and $r < 0$. At the foot of a step one of them is zero.

Now write the flux as the upwind flux plus a correction towards Lax–Wendroff, multiplied by a **limiter** $\psi(r)$:

```math
F = u\,\phi_U + \frac u2(1 - C)\,\psi(r)\,(\phi_D - \phi_U)
```

With $\psi = 0$ this is upwind, with $\psi = 1$ Lax–Wendroff. In the example above, the cell before the edge has $\phi_U - \phi_{UU} = 0$, hence $r = 0$. If $\psi(0) = 0$, the correction vanishes and the cell stays at $1$.

### Which Limiters Are Allowed

A useful measure of wiggles is the **total variation**, the sum of all jumps:

$$
TV = \sum_i|\phi_{i+1} - \phi_i|
$$

A new peak or valley raises it. A scheme for which it never grows is called *total variation diminishing*, TVD (Harten 1983), and cannot create wiggles. To find the condition for our flux, collect everything in the update into the form $`\phi_i^{\text{new}} = \phi_i - A(\phi_i - \phi_{i-1})`$. This gives

$$
A = C\left[1 + \frac{1 - C}{2}\left(\frac{\psi(r_i)}{r_i} - \psi(r_{i-1})\right)\right]
$$

If $0 \le A \le 1$, the new value lies between the old values of the cell and its upstream neighbour, and no new extreme can arise. This is certain if the difference in the inner bracket lies between $-2$ and $2$, for which it suffices that

$$
0 \le \psi(r) \le \min(2r, 2) \quad \text{for } r > 0,
\qquad \psi(r) = 0 \quad \text{for } r \le 0
$$

Second order on smooth data asks for $\psi(1) = 1$. Sweby (1984) drew this as a map:

![Sweby's diagram with three limiters, and their convergence on a smooth wave](../../../scripts/algorithms/tvd_limiters_advection/sweby_diagram.png)

A limiter must stay inside the gray and blue regions to be bounded, and inside the blue one to be second order as well. The usual ones are

| Limiter | $\psi(r)$ for $r > 0$ | Character |
| --- | --- | --- |
| minmod | $\min(1, r)$ | lower edge of the blue region, most diffusive |
| superbee | $\max[\min(2r, 1), \min(r, 2)]$ | upper edge, sharpest |
| van Leer | $2r/(1 + r)$ | smooth curve in between |
| MC | $\min[2r, (1 + r)/2, 2]$ | central slope wherever allowed |
| van Albada | $(r^2 + r)/(r^2 + 1)$ | smooth, close to central near $r = 1$ |

The dashed line of Lax–Wendroff leaves the map for $r < \frac12$. That is where it overshoots.

### The Test

The [TVD script](../../../scripts/algorithms/tvd_limiters_advection/) sends a Gaussian, a square and a triangle once around the loop, 200 cells and 400 steps.

![Five schemes after one trip around a periodic domain, and the history of the total variation](../../../scripts/algorithms/tvd_limiters_advection/tvd_advection_profiles.png)

| Scheme | mean error | largest $\phi$ | smallest $\phi$ | $TV/TV_0$ |
| --- | --: | --: | --: | --: |
| upwind | $0.165$ | $0.954$ | $0.024$ | $0.644$ |
| Lax–Wendroff | $0.069$ | $1.232$ | $-0.231$ | $1.259$ |
| minmod | $0.049$ | $1.000$ | $0.000$ | $0.904$ |
| van Albada | $0.035$ | $1.000$ | $0.000$ | $0.929$ |
| van Leer | $0.028$ | $1.000$ | $0.000$ | $0.945$ |
| MC | $0.022$ | $1.000$ | $0.000$ | $0.959$ |
| superbee | $0.016$ | $1.000$ | $0.000$ | $0.972$ |

Lax–Wendroff overshoots by 23% and produces a "concentration" of $-0.23$. All limited schemes stay within the initial range and are more accurate at the same time. In the last panel their total variation only falls, while that of Lax–Wendroff jumps up in the first few steps.

Limiters are not free of vices. Since $\psi = 0$ at every maximum, they shave smooth peaks: minmod cuts the Gaussian down to $0.86$, van Leer to $0.93$. Superbee has the smallest error here because the test has many sharp edges. On a smooth wave it steepens the slopes and flattens the top, turning a hill into a plateau. Van Leer and MC are sensible defaults.

## Using a Limiter in a Flow Solver

In a steady or implicit code the factor $(1 - C)$ is dropped and the limiter acts directly on the face value:

$$
\phi_f = \phi_U + \tfrac12\psi(r)(\phi_D - \phi_U)
$$

On an unstructured mesh, with $\mathbf{d}$ the vector from $U$ to $D$, the missing cell $UU$ is replaced by the gradient: $r = 2\mathbf{d}\cdot(\nabla\phi)_U/(\phi_D - \phi_U) - 1$. The proof of boundedness holds for one dimension. In three it is an experience, not a theorem.

These face values should not be put into the matrix, whose entries would become negative and change with every iteration. **Deferred correction** (Khosla and Rubin 1974) keeps the upwind scheme in the matrix and moves the difference to the right-hand side, evaluated with old values:

$$
F_f\phi_f^{\text{new}} \approx F_f\phi_{f,\text{upwind}}^{\text{new}} +
F_f\left(\phi_f - \phi_{f,\text{upwind}}\right)^{\text{old}}
$$

When the iteration has converged, old and new agree and the two upwind terms cancel. The matrix was upwind, the answer is not. For QUICK in the duct this takes 10 to 27 iterations.

With limiters it may not converge at all. The van Leer solution in the $45^\circ$ figure needed 173 corrections before the changes fell below $10^{-5}$. On $80 \times 80$ cells it had not got there after 1000. The limiter switches back and forth in a few cells at the edge, and the residual hangs. In practice one watches the quantities of interest and accepts the plateau, or chooses another limiter; minmod converges in 80 iterations on the same grid.

### Normalized Variables

Some codes describe their schemes in another picture. Leonard's normalized variable $\tilde\phi = (\phi - \phi_{UU})/(\phi_D - \phi_{UU})$ maps the three cells to $0$, $\tilde\phi_U$ and $1$, so that any scheme becomes a curve $\tilde\phi_f(\tilde\phi_U)$. Upwind is $\tilde\phi_f = \tilde\phi_U$, central $(1 + \tilde\phi_U)/2$, QUICK $\frac38 + \frac34\tilde\phi_U$. Gaskell and Lau (1988) showed that an implicit steady scheme is bounded if $\tilde\phi_U \le \tilde\phi_f \le 1$ for $0 < \tilde\phi_U < 1$ and $\tilde\phi_f = \tilde\phi_U$ elsewhere. This is their *convection boundedness criterion*. The TVD condition translates to $\tilde\phi_U \le \tilde\phi_f \le \min(2\tilde\phi_U, 1)$, which is stricter. Their scheme SMART is QUICK, bent where necessary to stay inside the wider region.

### Which Scheme to Choose

Start a steady computation with upwinding, because it converges, and switch to linear upwind or a limited scheme for the final result. Quantities that must not become negative, such as a volume fraction or a turbulent energy, need a bounded scheme from the start. In a large-eddy simulation the numerical diffusion of a limiter competes with the subgrid model, so central or lightly limited schemes are used for momentum and the grid is made fine enough for them.

In compressible flow the limiters are applied to the states on both sides of a face, which then enter a [Riemann solver](riemann_solvers.md). At a shock every one of these schemes drops to first order locally. The aim is only to keep that loss confined to a few cells.

A final warning concerns smooth pictures. An upwind solution looks clean, converges to machine precision and conserves everything. Whether it is also right can only be found out by refining the grid or changing the scheme.

## Related Scripts

- [1D Finite-Volume Convection–Diffusion](../../../scripts/algorithms/fvm_convection_diffusion_1d/): solves steady 1D convection–diffusion with the finite volume method using central, upwind, hybrid, power-law and QUICK face values, and compares each with the exponential exact solution.
- [TVD Limiters for Linear Advection](../../../scripts/algorithms/tvd_limiters_advection/): advects a Gaussian, a square wave and a triangle once around a periodic domain with first-order upwind, Lax–Wendroff and flux-limited TVD schemes, and shows the trade-off that Godunov's theorem forces on linear schemes.
- [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/): solves the 2D compressible Euler equations for a Mach 3 stream that meets a forward-facing step in a wind tunnel, the benchmark of Woodward and Colella (1984), and animates the shock pattern that forms.
- [Riemann Solver Comparison](../../../scripts/algorithms/riemann_solver_comparison/): compares five Riemann solvers inside the same first-order Godunov finite-volume scheme for the 1D Euler equations: the exact solver, Rusanov (local Lax–Friedrichs), HLL, HLLC and Roe with Harten's entropy fix.
- [Sod Shock Tube](../../../scripts/simulations/sod_shock_tube/): animates Sod's shock tube, the standard test of compressible-flow solvers, computed with a first-order Godunov scheme and a second-order MUSCL–Hancock scheme and compared with the exact Riemann solution at every frame.

## Exercises

**Exercise 1.** A face has $\phi_{UU} = 0.2$, $\phi_U = 0.6$ and $\phi_D = 0.8$. Compute the face value with the four linear schemes, and with the steady limited form for minmod, van Leer and superbee.

<details>
<summary>Answer</summary>

Upwind $0.6$, central $0.7$, linear upwind $1.5 \times 0.6 - 0.5 \times 0.2 = 0.8$, QUICK $0.75 \times 0.6 + 0.375 \times 0.8 - 0.125 \times 0.2 = 0.725$.

The ratio is $r = 0.4/0.2 = 2$. Minmod has $\psi = 1$ and gives $0.7$, van Leer $\psi = 4/3$ and $0.733$, superbee $\psi = 2$ and $0.8$. All of them lie between $\phi_U$ and $\phi_D$. Superbee reaches the upper limit, where the face value equals $\phi_D$.

</details>

**Exercise 2.** Warm air ($\Gamma/\rho = 2\times10^{-5}\ \text{m}^2/\text{s}$) moves at $1\ \text{m/s}$ over cells of $1\ \text{cm}$. Compare the numerical diffusivity of steady upwinding with the real one. How small must the cells be for central differencing to be bounded?

<details>
<summary>Answer</summary>

$`\frac12u\,\Delta x = 5\times10^{-3}\ \text{m}^2/\text{s}`$, which is 250 times the real value. The cell Péclet number is $`1 \times 0.01/(2\times10^{-5}) = 500`$. Boundedness needs $Pe_\Delta \le 2$ and therefore cells of $0.04\ \text{mm}$. Neither is acceptable, which is why limited schemes exist.

</details>

**Exercise 3.** Continue the Lax–Wendroff example for the step $1, 1, 1, 0, 0, 0$ with $C = \frac12$ (weights $\frac38, \frac34, -\frac18$) and compute the first new value behind and ahead of the edge. Then do the same with minmod.

<details>
<summary>Answer</summary>

Lax–Wendroff: the last cell with $1$ becomes $\frac38 + \frac34 = 1.125$, and the first cell with $0$ becomes $\frac38$. The sum of the changes, $0.125 + 0.375 = 0.5$, is right: half a cell of material has passed. But one cell now holds more than was ever there.

With minmod, the flux out of the last full cell has $r = 0/(-1) = 0$ and $\psi = 0$. The flux out of the first empty cell has $\phi_D - \phi_U = 0$, so it needs no correction. Both are upwind fluxes, and the values are $1$ and $\frac12$.

</details>

**Exercise 4.** A shear layer crosses a grid of $1\ \text{cm}$ cells at $45^\circ$ with $1\ \text{m/s}$. How thick has upwinding made it (standard width) after $1\ \text{m}$? How does this compare with real diffusion in air, $\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$?

<details>
<summary>Answer</summary>

$`\Gamma_{\text{false}}/\rho = 1 \times 0.01/(2\sqrt2) = 3.5\times10^{-3}\ \text{m}^2/\text{s}`$. The transit takes $1\ \text{s}$, so the width is $`\sqrt{2 \times 3.5\times10^{-3} \times 1} = 0.084\ \text{m}`$, more than eight cells. Real diffusion gives $`\sqrt{2 \times 1.5\times10^{-5}} = 5.5\ \text{mm}`$, half a cell.

</details>

**Exercise 5.** Show with the formula for $A$ that $\psi = 1$ (Lax–Wendroff) can give $A > 1$ if $r_i$ is small and positive. Which value of $r_i$ is the limit for $C = \frac12$ if $r_{i-1}$ is large?

<details>
<summary>Answer</summary>

With $\psi = 1$ everywhere, $A = C\left[1 + \frac{1 - C}{2}\left(\frac{1}{r_i} - 1\right)\right]$. For $C = \frac12$ the condition $A \le 1$ becomes $\frac14\left(\frac1{r_i} - 1\right) \le 1$, that is $r_i \ge \frac15$. Below that the cell overshoots. The TVD condition $\psi \le 2r$ is stricter ($r \ge \frac12$), because it must hold for every Courant number between $0$ and $1$ and every neighbour.

</details>

## References

- H. K. Versteeg, W. Malalasekera, *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd ed., Pearson Prentice Hall, 2007. Chapter 5.
- R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002. Chapter 6.
- B. P. Leonard, "A stable and accurate convective modelling procedure based on quadratic upstream interpolation", *Computer Methods in Applied Mechanics and Engineering*, 19(1), 59–98, 1979.
- S. K. Godunov, "A difference method for numerical calculation of discontinuous solutions of the equations of hydrodynamics", *Matematicheskii Sbornik*, 47(89), 271–306, 1959.
- A. Harten, "High resolution schemes for hyperbolic conservation laws", *Journal of Computational Physics*, 49(3), 357–393, 1983.
- P. K. Sweby, "High resolution schemes using flux limiters for hyperbolic conservation laws", *SIAM Journal on Numerical Analysis*, 21(5), 995–1011, 1984.
- S. V. Patankar, *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980.
- P. H. Gaskell, A. K. C. Lau, "Curvature-compensated convective transport: SMART, a new boundedness-preserving transport algorithm", *International Journal for Numerical Methods in Fluids*, 8(6), 617–641, 1988.
- P. K. Khosla, S. G. Rubin, "A diagonally dominant second-order accurate implicit scheme", *Computers & Fluids*, 2(2), 207–209, 1974.
- G. de Vahl Davis, G. D. Mallinson, "An evaluation of upwind and central difference approximations by a study of recirculating flow", *Computers & Fluids*, 4(1), 29–43, 1976.
