# Systematic Finite-Difference Discretization

In [Finite Difference Method](./intro.md) the formulas for derivatives came from adding and subtracting Taylor series until the unwanted terms dropped out. That works for two or three points. What about the slope at a wall from the wall value and two points inside, or a second derivative from five points, or from points that are not evenly spaced?

This note replaces the inspired guess by a recipe that finds the best formula for any derivative on any set of points. Then it asks a question that the order of a formula does not answer. A flow contains large and small eddies, long and short waves, all on the same grid. A Taylor series tells us what happens to each of them as the grid becomes infinitely fine. But how well is a wave treated that is only eight points long, or four? The answer decides how many points a computation of sound or turbulence really needs.

## The Method of Undetermined Coefficients

We want the $m$-th derivative at $x_i$ as a weighted sum of values at the points $x_i + s_jh$. The offsets $s_j$ are given, for example $-1, 0, 1$, and need not be whole numbers. The weights $w_j$ are unknown:

```math
\phi^{(m)}_i \approx \frac{1}{h^m}\sum_{j=0}^{n-1} w_j\,\phi(x_i + s_j h)
```

Expand each sample in a Taylor series and collect equal powers of $h$. The $k$-th derivative appears with the factor $\sum_j w_js_j^k/k!$. We want this factor to be one for $k = m$ and zero for the others:

```math
\sum_{j=0}^{n-1} w_j\,\frac{s_j^k}{k!} = \begin{cases} 1 & k = m \\ 0 & k \neq m \end{cases}
\qquad k = 0, 1, \dots, n-1
```

With $n$ points there are $n$ weights, so $n$ conditions can be met. They are linear equations, and they have exactly one solution as long as no two points coincide.

**Example.** Find the slope at a wall ($s = 0$) from the points $0, 1, 2$. The conditions for $k = 0, 1, 2$ are

$$
w_0 + w_1 + w_2 = 0,
\qquad w_1 + 2w_2 = 1,
\qquad \tfrac12 w_1 + 2w_2 = 0
$$

Subtracting the third from the second gives $w_1 = 2$. Then $w_2 = -\frac12$ and $w_0 = -\frac32$:

$$
\phi'_i \approx \frac{-3\phi_i + 4\phi_{i+1} - \phi_{i+2}}{2h}
$$

The first condition we could *not* satisfy tells the error. For $k = 3$ the sum is $\frac{2 \times 1}{6} - \frac{\frac12 \times 8}{6} = -\frac13$, so the error is $-\frac13h^2\phi'''_i$. The formula is second order.

Compare it with the central difference, whose error is $+\frac16h^2\phi'''$. Both have the same order and use two neighbours, but looking to one side only doubles the error.

### Common Stencils

The set of points used by a formula is called its **stencil**. The [Finite-Difference Stencils](../../../scripts/algorithms/finite_difference_stencils/) script solves the system above for any offsets and prints the weights as fractions:

| Derivative | Offsets | Weights | Leading error |
| --- | --- | --- | --- |
| $\phi'$ | $-1, 0, 1$ | $-\tfrac12, 0, \tfrac12$ | $\tfrac16 h^2\phi'''$ |
| $\phi'$ | $-2, \dots, 2$ | $\tfrac{1}{12}, -\tfrac23, 0, \tfrac23, -\tfrac{1}{12}$ | $-\tfrac{1}{30}h^4\phi^{(5)}$ |
| $\phi'$ | $-3, \dots, 3$ | $-\tfrac{1}{60}, \tfrac{3}{20}, -\tfrac34, 0, \tfrac34, -\tfrac{3}{20}, \tfrac{1}{60}$ | $\tfrac{1}{140}h^6\phi^{(7)}$ |
| $\phi'$ | $-2, -1, 0$ | $\tfrac12, -2, \tfrac32$ | $-\tfrac13 h^2\phi'''$ |
| $\phi'$ | $-2, -1, 0, 1$ | $\tfrac16, -1, \tfrac12, \tfrac13$ | $\tfrac{1}{12}h^3\phi''''$ |
| $\phi''$ | $-1, 0, 1$ | $1, -2, 1$ | $\tfrac{1}{12}h^2\phi''''$ |
| $\phi''$ | $-2, \dots, 2$ | $-\tfrac{1}{12}, \tfrac43, -\tfrac52, \tfrac43, -\tfrac{1}{12}$ | $-\tfrac{1}{90}h^4\phi^{(6)}$ |
| $\phi''$ | $0, 1, 2, 3$ | $2, -5, 4, -1$ | $-\tfrac{11}{12}h^2\phi''''$ |

In general $n$ points give the $m$-th derivative with order $n - m$. Symmetric stencils sometimes do one better, because every second condition is met for free: the three-point second derivative has $n - m = 1$ and is nevertheless second order. The formula with offsets $-2, -1, 0, 1$ leans to one side. It is popular for flows that come from the left, for reasons that will become clear below.

For wide stencils the linear system becomes sensitive to rounding. Fornberg (1988) found a recursion that adds the points one at a time and produces the weights of all derivatives at once, for points at arbitrary positions. It is the usual way to generate formulas on stretched grids. The script contains it as `fornberg_weights` and checks it against the direct solution.

## Order Is Not Enough: a Marching Problem

Try three formulas from the table on the simplest equation there is,

$$
\frac{d\phi}{dx} + \phi = 0,
\qquad \phi(0) = 1,
\qquad \text{exact solution } \phi = e^{-x}
$$

With the first-order backward difference each value follows from the one before it:

$$
\frac{\phi_i - \phi_{i-1}}{h} + \phi_i = 0 \quad\Longrightarrow\quad
\phi_i = \frac{\phi_{i-1}}{1 + h}
$$

For $h = 1/3$ this multiplies by $\frac34$ in each step and gives $0.75$, $0.5625$, $0.4219$. The exact end value is $0.3679$.

The second-order one-sided formula needs two old values:

$$
\phi_i = \frac{4\phi_{i-1} - \phi_{i-2}}{3 + 2h}
$$

Take the first from the exact solution, $\phi_1 = 0.7165$. Then $\phi_2 = (4 \times 0.7165 - 1)/3.6667 = 0.5089$ and $\phi_3 = (4 \times 0.5089 - 0.7165)/3.6667 = 0.3598$. The error has dropped from $0.054$ to $-0.0081$. Refinement widens the gap:

| $h$ | error at $x = 1$, first order | error at $x = 1$, second order |
| --- | --: | --: |
| $1/3$ | $5.40 \times 10^{-2}$ | $-8.09 \times 10^{-3}$ |
| $1/12$ | $1.48 \times 10^{-2}$ | $-7.92 \times 10^{-4}$ |
| $1/48$ | $3.80 \times 10^{-3}$ | $-5.24 \times 10^{-5}$ |

The central difference has an error constant half as large as the one-sided formula. It should be better still. It leads to $\phi_{i+1} = \phi_{i-1} - 2h\phi_i$.

![Two second-order formulas marching along exp(-x); the central one develops a growing sawtooth](../../../scripts/plots/numerical_vs_exact_solution/numerical_vs_exact_long_march.png)

It starts well and ends in a sawtooth. Look for solutions of the form $\phi_i = \lambda^i$. The recursion requires $\lambda^2 + 2h\lambda - 1 = 0$, which has *two* roots. For $h = 0.25$ they are

$$
\lambda = -h \pm \sqrt{1 + h^2} = 0.7808 \quad \text{and} \quad - 1.2808
$$

The first is a good approximation of $e^{-0.25} = 0.7788$. The second has nothing to do with the differential equation. It exists only because the recursion looks back two steps, and it grows by 28% per step with alternating sign. The truncation error of the first few steps contains a little of it, and that is enough. The one-sided formula also has a second root, but a small one, $0.37$ here, which dies out at once. It is known as BDF2 when $x$ is time; see [Time Integration](../cfd/time_integration.md).

## Compact Schemes

Each two extra orders on a central stencil cost two extra points, which is awkward near walls and at the borders between processors. There is another way to gain accuracy. Relate the unknown *derivatives* at neighbouring points to each other:

```math
\alpha\,\phi'_{i-1} + \phi'_i + \alpha\,\phi'_{i+1} = a\,
\frac{\phi_{i+1} - \phi_{i-1}}{2h} + b\, \frac{\phi_{i+2} - \phi_{i-2}}{4h}
```

Matching Taylor series works as before and gives one condition for each order (Lele 1992):

$$
a + b = 1 + 2\alpha \quad (\text{2nd}),
\qquad a + 4b = 6\alpha \quad (\text{4th}),
\qquad a + 16b = 10\alpha \quad (\text{6th})
$$

With $b = 0$ the first two are solved by $\alpha = \frac14$, $a = \frac32$. This classical Padé scheme is fourth order on only three points. All three conditions give $\alpha = \frac13$, $a = \frac{14}{9}$, $b = \frac19$, sixth order on five points.

The price is that the derivatives at all points of a grid line must be found together, by solving a tridiagonal system. That costs little, a few operations per point. The reward is a smaller error. For $e^{\sin x}$ on 64 points of a periodic interval, the largest errors are

| scheme | points in the stencil | error |
| --- | --: | --: |
| central, 2nd order | 3 | $6.5\times10^{-3}$ |
| central, 4th order | 5 | $7.6\times10^{-5}$ |
| compact, 4th order | 3 | $1.3\times10^{-5}$ |
| central, 6th order | 7 | $1.6\times10^{-6}$ |
| compact, 6th order | 5 | $1.1\times10^{-7}$ |

At the same order the compact formula is six to fourteen times more accurate. At a wall it needs a one-sided closure, for instance Lele's third-order relation $\phi'_1 + 2\phi'_2 = (-5\phi_1 + 4\phi_2 + \phi_3)/(2h)$.

## Modified Wavenumber Analysis

Sample a sine wave at four points per wavelength: $0, 1, 0, -1$. At the first point the central difference gives $(1 - (-1))/(2h) = 1/h$. The true slope is $k = 2\pi/(4h) = 1.571/h$. Now take two points per wavelength, $1, -1, 1, -1$. The central difference subtracts equal numbers and finds no slope at all. The shorter the wave, the flatter it appears to the formula.

To make this precise for every wave and every formula, apply a stencil to $\phi = e^{\mathrm{i}kx}$, whose exact derivative is $\mathrm{i}k\phi$. The stencil returns the same wave with another factor, $\mathrm{i}k_{\mathrm{eff}}\phi$, where

```math
k_{\mathrm{eff}}h = -\mathrm{i}\sum_j w_j\, e^{\mathrm{i}s_j\theta},
\qquad \theta = kh
```

The formula differentiates the wave as if its wavenumber were $k_{\mathrm{eff}}$ instead of $k$. This **modified wavenumber** contains everything there is to know about the scheme on a uniform grid. The angle $\theta = 2\pi h/\lambda$ measures the resolution; it reaches $\pi$ for the sawtooth with two points per wavelength, the shortest wave a grid can hold. For the schemes above,

```math
k_{\mathrm{eff}}h =
\begin{cases}
\sin\theta & \text{central, 2nd order} \\
\left(8\sin\theta - \sin 2\theta\right)/6 & \text{central, 4th order} \\
\dfrac{a\sin\theta + (b/2)\sin 2\theta}{1 + 2\alpha\cos\theta} & \text{compact} \\
\sin\theta - \mathrm{i}\,(1 - \cos\theta) & \text{backward, 1st order}
\end{cases}
```

![Real and imaginary parts of the modified wavenumber for central, compact and one-sided schemes](../../../scripts/algorithms/finite_difference_stencils/finite_difference_stencils.png)

In the left panel every curve follows the black line for long waves and falls back to zero at the sawtooth. A higher order postpones the departure. The compact scheme stays on the line longest.

### What It Does to a Moving Wave

Consider pure transport with speed $c$, $`\partial\phi/\partial t + c\,\partial\phi/\partial x = 0`$. Every wave should travel at speed $c$ and keep its height. With the stencil in place of the derivative, a wave becomes

```math
\exp\left[\mathrm{i}k\left(x - c\, \frac{\mathrm{Re}\,k_{\mathrm{eff}}}{k}\,
t\right)\right]\,\exp\left(c\, t\,\mathrm{Im}\, k_{\mathrm{eff}}\right)
```

The real part of $k_{\mathrm{eff}}$ sets the speed. Since it is too small, short waves lag behind long ones, and a disturbance made of many waves falls apart. This is **dispersion**. The imaginary part changes the height. Central formulas have none. Formulas that look upstream have a negative one for $c > 0$ and damp the short waves; this is numerical **dissipation**. A formula that looks downstream has a positive one. It amplifies them exponentially and is useless.

A group of waves moves with a speed of its own, the *group velocity* $`c\,d(\mathrm{Re}\,k_{\mathrm{eff}}h)/d\theta`$, the slope of the curves in the left panel. For the central second-order scheme this is $c\cos\theta$. Past $\theta = \pi/2$ it is negative.

![Wave packets with 8 and 3 points per wavelength after travelling 160 cells](../../../scripts/algorithms/finite_difference_stencils/finite_difference_wave_packets.png)

Both packets started at the dotted line and should now fill the gray outline, 160 cells farther. Time was integrated exactly, so everything wrong in the figure is due to the difference formula. With 8 points per wavelength ($\theta = \pi/4$) the second-order scheme moves the packet at $0.707c$ and leaves it 47 cells behind. Fourth order loses 9 cells. The compact scheme is where it should be.

With 3 points per wavelength ($\theta = 2\pi/3$) the group velocity of both explicit schemes is $-0.5c$. The packets have travelled 80 cells *upstream*. This is seen in practice as grid-scale ripples that run away from a shock or an outflow boundary against the flow. The compact scheme at least sends the packet the right way, at less than half the proper speed. No scheme in the figure can treat such a short wave; it must not be there.

This is the use of a little dissipation. The third-order upwind-biased formula reduces a wave with 8 points per wavelength by 20% while it travels one wavelength, and shorter waves much faster. First-order upwinding is far cruder: it reduces the same wave by 90%.

## Resolution Per Wavelength

Now the order can be turned into a number of grid points. Let $\mathrm{PPW} = 2\pi/\theta$ be the points per wavelength at which the wave speed is wrong by a given fraction:

| Scheme | 1% speed error | 0.1% speed error |
| --- | --: | --: |
| Central, 2nd order | $25.6$ | $81.1$ |
| Central, 4th order | $8.3$ | $15.0$ |
| Central, 6th order | $5.7$ | $8.6$ |
| Compact, 6th order | $4.0$ | $5.7$ |

How much error is acceptable depends on how far the wave has to go, since the lag accumulates. Sound with a wavelength of $0.1\ \text{m}$ that crosses $10\ \text{m}$ covers 100 wavelengths. An error of 1% in its speed puts it a full wavelength out of place; crests may fall on troughs long before that. With 0.1% it arrives a tenth of a wavelength late, which is usually tolerable. The second-order scheme then needs 81 points per wavelength, $h = 1.2\ \text{mm}$. The fourth-order scheme needs 15, $h = 6.7\ \text{mm}$. In three dimensions the difference is a factor of $(81.1/15.0)^3 = 158$ in the number of points.

This is why direct simulation of turbulence and aeroacoustics use high-order schemes, a subject continued in [High-Order Methods](../high_order/intro.md). For a steady flow computed for its pressure forces, with a mesh limited by geometry, the advantage is much smaller.

## Where the Analysis Stops Helping

Taylor series and single waves both assume a smooth solution on a uniform grid without boundaries. At a shock all wavelengths are present, down to the shortest, and high-order central schemes surround it with ripples. [Convection Schemes](../fvm/convection_schemes.md) deals with this case.

Near a wall the stencil has to become one-sided. A closure that is accurate may still make a time-dependent computation unstable, because one-sided formulas on the wrong side amplify waves. The combination has to be checked, usually by computing the eigenvalues of the complete operator.

In a nonlinear flow, waves interact and create shorter ones that the grid cannot hold. A central scheme has no way of removing them, and their energy piles up near $\theta = \pi$. Codes with such schemes filter the solution slightly in every step or write the convection term in a form that conserves kinetic energy.

## Related Scripts

- [Finite-Difference Stencils](../../../scripts/algorithms/finite_difference_stencils/): computes finite-difference weights for any set of stencil offsets by solving the Taylor-series (Vandermonde) system, then measures how the error of each stencil depends on the grid spacing and how well it represents each Fourier wavenumber.
- [Spectral vs Finite-Difference Differentiation](../../../scripts/algorithms/spectral_vs_finite_difference/): differentiates a smooth periodic function with the Fourier spectral method and with second- and fourth-order central finite differences, and shows that the spectral error falls exponentially with the number of points while the finite-difference errors fall algebraically.
- [Numerical vs. Exact Solution Comparison](../../../scripts/plots/numerical_vs_exact_solution/): solves $du/dx + u = 0$ with $u(0) = 1$ by a first-order finite-difference scheme and compares the result with the exact solution $u(x) = e^{-x}$, plotting the pointwise error.
- [Grid Convergence Comparison](../../../scripts/plots/comparing_grid_convergence/): solves the laminar flow through a square duct on successively finer grids and compares velocity and flow rate with the exact series solution.
- [2D Wave Equation Simulation](../../../scripts/simulations/2d_wave_simulation/): solves the 2D scalar wave equation on a square domain with an explicit leapfrog finite difference scheme and animates the result as a 3D surface.
- [1D Heat and Wave Equation Simulations](../../../scripts/simulations/1d_heat_and_wave_equations/): solves the 1D heat equation with the implicit Crank–Nicolson scheme and the 1D wave equation with the explicit leapfrog scheme, animating both from the same initial Gaussian pulse.
- [2D Schrödinger Equation Simulation](../../../scripts/simulations/schroedinger_equation/): solves the time-dependent Schrödinger equation for a free particle in two dimensions with the split-step Fourier method and animates the probability density of the spreading wavepacket as a 3D surface.
- [Gray-Scott Reaction-Diffusion Simulation](../../../scripts/simulations/gray_scott_reaction_diffusion/): simulates the Gray-Scott reaction-diffusion system, in which two chemicals that react and diffuse on a periodic square turn a small seeded square into self-replicating spots or branching coral, and animates the concentration of one of them with Matplotlib.
- [Laplace Equation Maze Solver](../../../scripts/simulations/laplace_equation_maze_solver/): solves a randomly generated maze by computing a potential that satisfies Laplace's equation in the maze passages and then following the potential uphill from the entrance to the exit.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [Mach Cone of a Moving Sound Source](../../../scripts/simulations/mach_cone_moving_source/): simulates the sound of a small source that accelerates from rest to twice the speed of sound and animates its pressure field, from the Doppler-compressed wavefronts of a subsonic source through the pile-up at Mach 1 to the Mach cone of a supersonic one.

## Exercises

**Exercise 1.** Find the best formula for $\phi'_i$ from the offsets $-2, -1, 0$ and its leading error.

<details>
<summary>Answer</summary>

The conditions are $w_{-2} + w_{-1} + w_0 = 0$, $-2w_{-2} - w_{-1} = 1$ and $2w_{-2} + \frac12w_{-1} = 0$. The last gives $`w_{-1} = -4w_{-2}`$, the second then $w_{-2} = \frac12$. So $w = (\frac12, -2, \frac32)$ and

```math
\phi'_i \approx \frac{\phi_{i-2} - 4\phi_{i-1} + 3\phi_i}{2h}
```

For $k = 3$ the sum is $`(-8 \times \frac12 + 1 \times 2)/6 = -\frac13`$, so the error is $-\frac13h^2\phi'''_i$. Mirroring a stencil changes the sign of the weights of a first derivative but not its error term.

</details>

**Exercise 2.** Solve $d\phi/dx + \phi^2 = 0$, $\phi(0) = 1$, up to $x = 1$ with the first-order backward difference and $h = 1/3$. The exact solution is $1/(1 + x)$.

<details>
<summary>Answer</summary>

Each step is a quadratic equation, $`h\phi_i^2 + \phi_i - \phi_{i-1} = 0`$, with the positive root

```math
\phi_i = \frac{-1 + \sqrt{1 + 4h\,\phi_{i-1}}}{2h}
```

This gives $0.7913$, $0.6503$ and $0.5496$, against $0.75$, $0.6$ and $0.5$. In a nonlinear problem an algebraic equation has to be solved at each point. When it has no closed solution, one iterates; see [Dealing with Nonlinearity](../cfd/dealing_with_nonlinearity.md).

</details>

**Exercise 3.** How fast does a wave with 10 points per wavelength travel in the second- and fourth-order central schemes? How far has each fallen behind after 20 wavelengths?

<details>
<summary>Answer</summary>

$\theta = 2\pi/10 = 0.6283$. Second order: $\sin\theta/\theta = 0.9355$, so the wave is $`6.45\%`$ too slow and lags by $20 \times 0.0645 = 1.3$ wavelengths. Fourth order: $(8 \times 0.5878 - 0.9511)/(6 \times 0.6283) = 0.9950$, too slow by $`0.50\%`$, a lag of $0.1$ wavelength.

</details>

**Exercise 4.** Compare the slopes that the explicit fourth-order scheme, the fourth-order Padé scheme and the sixth-order compact scheme assign to a wave with four points per wavelength.

<details>
<summary>Answer</summary>

At $\theta = \pi/2$ we have $\sin\theta = 1$, $\sin2\theta = 0$ and $\cos\theta = 0$. The modified wavenumbers are $k_{\mathrm{eff}}h = 8/6 = 1.333$, $3/2 = 1.500$ and $14/9 = 1.556$, against $\pi/2 = 1.571$. The errors are $`15.1\%`$, $`4.5\%`$ and $`0.97\%`$. The three-point Padé scheme is three times better than the five-point explicit scheme of the same order.

</details>

**Exercise 5.** For $`\partial\phi/\partial t + c\,\partial\phi/\partial x = 0`$ with $c > 0$, someone uses the forward (downstream) difference $(\phi_{i+1} - \phi_i)/h$. Find $k_{\mathrm{eff}}$. By what factor does the sawtooth grow while the flow crosses a single cell?

<details>
<summary>Answer</summary>

$`k_{\mathrm{eff}}h = -\mathrm{i}(e^{\mathrm{i}\theta} - 1) = \sin\theta + \mathrm{i}(1 - \cos\theta)`$. The imaginary part is positive, so waves are amplified. For $\theta = \pi$ it equals $2$. Crossing one cell takes $t = h/c$, and the growth factor is $`e^{2} = 7.4`$. The exact solution does not grow at all.

</details>

## References

- B. Fornberg, "Generation of finite difference formulas on arbitrarily spaced grids", *Mathematics of Computation*, 51(184), 699–706, 1988.
- S. K. Lele, "Compact finite difference schemes with spectral-like resolution", *Journal of Computational Physics*, 103(1), 16–42, 1992.
- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations: Steady-State and Time-Dependent Problems*, SIAM, 2007.
- C. K. W. Tam and J. C. Webb, "Dispersion-relation-preserving finite difference schemes for computational acoustics", *Journal of Computational Physics*, 107(2), 262–281, 1993.
- L. N. Trefethen, "Group velocity in finite difference schemes", *SIAM Review*, 24(2), 113–136, 1982.
- J. H. Ferziger, M. Perić and R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- J. D. Anderson, *Computational Fluid Dynamics: The Basics with Applications*, McGraw-Hill, 1995.
