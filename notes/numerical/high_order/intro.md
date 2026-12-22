# High-Order Methods: Spectral and Discontinuous Galerkin

To compute the slope of $e^{\sin x}$ to six digits, second-order differences need 5176 points around the circle. Fourth-order differences need 190. A third method needs 16.

In three dimensions these numbers are cubed. The first becomes $1.4\times10^{11}$ points, a terabyte for a single variable. The last becomes $4096$, which fits on a telephone. This is the promise of high-order methods, and it explains why nearly all fundamental simulations of turbulence use them.

There is a catch, of course, for otherwise nobody would use anything else. This note explains where the enormous gain comes from, when it vanishes, and how one can carry a part of it over to real geometries. It builds on [Systematic Finite-Difference Discretization](../fdm/discretization.md#modified-wavenumber-analysis) and [Finite Element Method](../fem/intro.md).

## Why Order Pays

A method of order $p$ has an error of about $`C\,N^{-p}`$ with $N$ points. Ten times the accuracy costs a factor $10^{1/p}$ in points: 3.2 for second order, 1.8 for fourth. What happens if $p$ keeps growing?

A difference formula differentiates the polynomial through a few neighbouring points. The wider the stencil, the higher the order. In the end the stencil contains *all* points, and one differentiates a single smooth curve through the entire data. That is a **spectral method**. It has no fixed order at all. Every added point also raises the degree, and the error falls faster than any power of $1/N$.

![Error of the derivative of a smooth function, and the derivative of a function with a kink](../../../scripts/algorithms/spectral_vs_finite_difference/spectral_vs_finite_difference.png)

In the left panel, the difference formulas follow straight lines with the slopes $-2$ and $-4$. The Fourier method falls off a cliff. At $N = 16$ its error is $1.8\times10^{-7}$ and at $N = 32$ it has reached $3\times10^{-15}$, which is all that double precision has to offer. The right panel shows the catch. We will come to it.

## Differentiating With Fourier

On a periodic domain of length $2\pi$, write the function as a sum of waves:

```math
u(x) = \sum_{k=-N/2}^{N/2}\hat u_k\, e^{\mathrm{i}kx}
```

The derivative of $e^{\mathrm{i}kx}$ is $`\mathrm{i}k\,e^{\mathrm{i}kx}`$. So to differentiate means to multiply each coefficient by $\mathrm{i}k$:

1. Transform the $N$ values into the coefficients $\hat u_k$. The fast Fourier transform needs about $N\log_2N$ operations.
2. Multiply by $\mathrm{i}k$, and set the coefficient with $k = N/2$ to zero.
3. Transform back.

Every wave the grid can hold is differentiated *exactly*. There is no dispersion, and no wave is too fast or too slow. The highest one, $\cos(Nx/2)$, takes the values $+1, -1, +1, \dots$ on the grid. Its slope is zero at each grid point, which is why step 2 deletes it.

**Example.** Four points $x = 0, \frac\pi2, \pi, \frac{3\pi}2$ and the function $u = \sin x + \cos2x$ with the values $1, 0, 1, -2$. The part $\sin x$ becomes $\cos x$. The part $\cos 2x$ is the highest wave and is dropped. The result is $1, 0, -1, 0$. The true derivative $\cos x - 2\sin2x$ has the same values at these points, since $\sin2x$ vanishes on all of them.

Where does the error come from, then? From the waves the grid cannot hold. It is as large as the coefficients with $|k| > N/2$, and these depend on the function. For a function with a jump they fall like $1/k$, for one with a kink like $1/k^2$. If a function is infinitely smooth (more precisely, analytic) they fall exponentially, and so does the error.

## When It Fails

### Kinks and Shocks

Now look at the right panel of the figure above. The function $|\sin x|$ has kinks, so its slope jumps. The Fourier derivative overshoots at the jumps, to $1.36$ instead of $1$. With 1024 points the overshoot is $1.39$. It gets narrower but not smaller. This is the **Gibbs phenomenon**. And the ripples extend over the entire domain, because each wave does.

Measured by the mean error, all three methods converge equally slowly for this function, like $N^{-1/2}$. The Fourier method is even slightly the worst. High order is a reward for smoothness, nothing else. It is useless at shocks and wasted on grids that are too coarse for the smooth parts.

### Aliasing

The second problem hides in the nonlinear term. When two waves are multiplied, their wavenumbers add up:

```math
\cos5x\,\cos6x = \tfrac12\left(\cos x + \cos11x\right)
```

On 16 points the wave $\cos11x$ is too short. The grid cannot tell it from $\cos5x$, since at all points $x_j = 2\pi j/16$ the two agree: $11 = 16 - 5$.

![A product and its alias on 16 points, and the energy of Burgers' equation with and without de-aliasing](../../../scripts/algorithms/spectral_vs_finite_difference/spectral_aliasing.png)

On the left, both curves go through the same sixteen dots. The energy that belongs to wavenumber 11 has been credited to wavenumber 5. This is **aliasing**, the effect that makes wheels turn backward in films.

On the right you see the consequences. Burgers' equation, $u_t + uu_x = \nu u_{xx}$, is solved with $\nu = 0.01$. Its energy can only decrease. On 64 points it falls at first, then turns around at $t \approx 0.8$ and explodes at $t = 1.01$. A smaller time step does not help. The product feeds waves near the grid limit, and these are folded back, where they feed others.

The cure is simple. The **2/3 rule** discards all waves with $|k| \ge N/3$ in the product. The sum of two retained wavenumbers is less than $2N/3$, and its alias lies beyond $2N/3 - N = -N/3$, among those that are discarded. With this rule the same 64 points give a sensible result (orange), close to that of 512 points. The *3/2 rule* does the same without giving up waves. It computes the product on a grid 1.5 times finer (Orszag 1971).

## Without Periodicity: Chebyshev

Few flows are periodic. Near a wall one needs another smooth curve through all points, a polynomial. On equal spacing this fails badly, as polynomials of high degree swing wildly near the ends. The remedy is to crowd the points there:

$$
x_j = \cos \frac{\pi j}{N},
\qquad j = 0, \dots, N
$$

These are the shadows of equally spaced points on a semicircle. With $x = \cos\theta$ a polynomial in $x$ becomes a sum of cosines in $\theta$, so we are back at Fourier with all its accuracy.

Differentiation is now multiplication by a full matrix $D$, and boundary conditions are imposed by replacing rows. For $u'' = e^{4x}$ with $u(\pm1) = 0$ the largest error is $2.2\times10^{-4}$ with $N = 8$, $1.9\times10^{-11}$ with $N = 16$, and at round-off with $N = 20$.

The crowding has its price. With $N = 16$ the first interval is $1 - \cos(\pi/16) = 0.019$ long, against $0.125$ for equal spacing. In general it shrinks like $N^{-2}$, and so does the explicit time step for convection. For diffusion it shrinks like $N^{-4}$, so viscous terms are treated implicitly. Simulations of turbulent channels use Chebyshev polynomials between the walls and Fourier waves along them.

## Real Geometries: Discontinuous Galerkin

A car is neither a periodic box nor a channel. To keep something of the high order one can divide the domain into elements and use polynomials of a moderate degree $p$ in each. If they are joined continuously, this is the *spectral element method* (Patera 1984), a finite element method of high degree. If they are allowed to jump at the faces, it is the **discontinuous Galerkin method**, DG.

Jumps seem a strange thing to allow. But they make each element independent, and a jump at a face is something we know how to handle, from the [Riemann solvers](../fvm/riemann_solvers.md) of finite volumes.

Take the conservation law $u_t + f(u)_x = 0$. Multiply by a polynomial $v$, integrate over a single element from $x_l$ to $x_r$, and integrate by parts:

```math
\int u_t\, v\, dx = \int f(u)\, v_x\, dx - \hat f_r\, v(x_r) + \hat f_l\, v(x_l)
```

At each face there are two values of $u$, so the flux is replaced by a *numerical flux* $\hat f(u^-, u^+)$ that depends on both. For transport with speed $a > 0$ it is the upwind value $`a\,u^-`$.

Choose $v = 1$. The first term on the right vanishes, and what remains is the balance of a finite volume. With $p = 0$ DG *is* the first-order finite volume method. With higher $p$, the additional test functions give equations for the slope, the curvature and so on. A finite volume scheme guesses these from the neighbours. DG computes them.

### Straight Lines by Hand

On an element of length $h$ let $\xi$ run from $-1$ to $1$, and $u = c_0 + c_1\xi$. The mean is $c_0$, and the value at the right face is $c_0 + c_1$. Let $U$ be the value that arrives from the element on the left. The test functions $1$ and $\xi$ give

$$
\frac{dc_0}{dt} = -\frac ah\left[(c_0 + c_1) - U\right],
\qquad \frac{dc_1}{dt} = \frac{3a}{h}\left[2c_0 - (c_0 + c_1) - U\right]
$$

As a check, take $u = x$, whose exact rate of change is $-a$ everywhere. With the element from $0$ to $h$: $c_0 = c_1 = h/2$ and $U = 0$. The first equation gives $-\frac ah \times h = -a$, and the second $\frac{3a}h(h - h - 0) = 0$. The line moves down without changing its slope, exactly right.

### What It Delivers

![A Gaussian and a square pulse after one period, computed with 80 unknowns in two ways](../../../scripts/algorithms/dg_linear_advection/dg_linear_advection.png)

Both computations use 80 unknowns. Forty elements with straight lines lower the Gaussian to $0.87$. Twenty elements with cubics leave it nearly untouched, at $0.99$. At the square pulse the cubics oscillate, between $-0.10$ and $1.10$. But unlike Fourier's ripples these are confined to a few elements. For gas flows with shocks one adds a limiter in the affected elements, or some artificial viscosity (Persson and Peraire 2006).

![Error against the number of unknowns, and energy with an upwind and a central flux](../../../scripts/algorithms/dg_linear_advection/dg_convergence.png)

For a smooth wave the error falls like $h^{p+1}$. On 256 elements the errors for $p = 0$ to $3$ are $5\times10^{-2}$, $3\times10^{-5}$, $5\times10^{-8}$ and $8\times10^{-11}$. The horizontal axis counts unknowns, so the comparison is fair: with some 250 of them, cubics are five thousand times more accurate than straight lines.

The right panel shows how DG keeps itself stable. Setting $v = u$ gives the change of energy for the upwind flux:

```math
\frac{d}{dt}\int u^2\, dx = -a\sum_{\text{faces}}\left(u^+ -u^-\right)^2
```

Energy is lost only at jumps, and jumps are large only where the solution is badly resolved. The dissipation switches itself on where it is needed. In the figure, 2% go in the first tenth of a period, when the square pulse is smoothed, and little after that. A central flux loses nothing, and its oscillations stay forever.

### The Price

The explicit time step shrinks with the degree, about as $\Delta t \le h/[a(2p + 1)]$ for the three-stage Runge–Kutta scheme used here. With twice this step the computation explodes. In three dimensions a cubic element carries $4^3 = 64$ unknowns per variable. Curved walls need curved elements, for otherwise the geometry limits the accuracy to second order. And products inside an element cause aliasing just as in Fourier methods, unless the integrals are computed with enough points.

## Which Method Where

| Method | Geometry | Smooth solution | At a jump |
| --- | --- | --- | --- |
| second-order finite volumes | any | error $\sim h^2$ | limiter, 2 to 3 cells wide |
| compact or high-order differences | structured grid | $h^4$ to $h^6$ | filter needed |
| Fourier | periodic box | exponential | ripples everywhere |
| Chebyshev | box, channel | exponential | ripples everywhere |
| spectral elements, DG | any, with curved elements | $h^{p+1}$, exponential in $p$ | ripples in a few elements |

The question to ask is not how accurate a method can be, but how smooth the solution is *on the grid you can afford*. A wave with 4 points per wavelength is not smooth for any practical purpose. For moderate accuracy, say 1%, second order is often the cheapest way. The higher the demands, and the longer a wave or a vortex has to travel, the more the order pays.

## Related Scripts

- [Spectral vs Finite-Difference Differentiation](../../../scripts/algorithms/spectral_vs_finite_difference/): differentiates a smooth periodic function with the Fourier spectral method and with second- and fourth-order central finite differences, and shows that the spectral error falls exponentially with the number of points while the finite-difference errors fall algebraically.
- [Discontinuous Galerkin Linear Advection](../../../scripts/algorithms/dg_linear_advection/): solves the 1D periodic linear advection equation $`u_t + a\,u_x = 0`$ with the discontinuous Galerkin (DG) method, using Legendre polynomials of degree $p = 0$ to 3 in every element, an upwind numerical flux and the three-stage SSP Runge–Kutta method, and confirms that the error falls as $h^{p+1}$.
- [Finite-Difference Stencils](../../../scripts/algorithms/finite_difference_stencils/): computes finite-difference weights for any set of stencil offsets by solving the Taylor-series (Vandermonde) system, then measures how the error of each stencil depends on the grid spacing and how well it represents each Fourier wavenumber.
- [Decaying 2D Turbulence](../../../scripts/simulations/decaying_2d_turbulence/): simulates freely decaying two-dimensional turbulence in a doubly periodic box and animates how a random vorticity field organises itself into coherent vortices that merge into ever larger ones.
- [2D Schrödinger Equation Simulation](../../../scripts/simulations/schroedinger_equation/): solves the time-dependent Schrödinger equation for a free particle in two dimensions with the split-step Fourier method and animates the probability density of the spreading wavepacket as a 3D surface.

## Exercises

**Exercise 1.** With second-order differences the error for $e^{\sin x}$ is $3.99\times10^{-7}$ on 8192 points, with fourth-order ones $1.17\times10^{-9}$ on 1024. How many points does each need for $10^{-10}$?

<details>
<summary>Answer</summary>

Second order: $`8192\sqrt{3.99\times10^{-7}/10^{-10}} = 5.2\times10^5`$. Fourth order: $`1024 \times (1.17\times10^{-9}/10^{-10})^{1/4} = 1.9\times10^3`$. In three dimensions that is $10^{17}$ against $7\times10^9$. The Fourier method needs about 24 points.

</details>

**Exercise 2.** The function $\sin^23x$ is computed on 8 points. Which wave appears wrongly, and with which amplitude? What does the 2/3 rule do here?

<details>
<summary>Answer</summary>

$`\sin^23x = \frac12 - \frac12\cos6x`$. On 8 points, $\cos6x$ looks like $\cos2x$, since $6 = 8 - 2$. A false wave $-\frac12\cos2x$ appears.

The rule keeps only $|k| < 8/3$, that is $0$, $1$ and $2$. The wave $\sin3x$ is discarded from the outset. On 12 points $|k| < 4$ is kept, and $\sin3x$ survives. The product wave $6$ is then the highest one of the grid and is discarded.

</details>

**Exercise 3.** Show that $\cos11x$ and $\cos5x$ agree at all points $x_j = 2\pi j/16$.

<details>
<summary>Answer</summary>

$\cos11x_j = \cos(16x_j - 5x_j) = \cos(2\pi j - 5x_j) = \cos5x_j$.

</details>

**Exercise 4.** Two elements of length $h$ carry the constant values $1$ (left) and $0$ (right), with $c_1 = 0$ in both and $1$ arriving from further left. Compute $dc_0/dt$ and $dc_1/dt$ in the right element for $a = 1$ and interpret the signs.

<details>
<summary>Answer</summary>

In the right element $c_0 = c_1 = 0$ and $U = 1$: $dc_0/dt = 1/h$ and $dc_1/dt = -3/h$. The mean grows because material flows in. The slope becomes negative because it arrives at the left face first. In the left element nothing changes: $`2c_0 - (c_0 + c_1) - U = 2 - 1 - 1 = 0`$.

</details>

**Exercise 5.** Derive the energy equation of DG for transport with $a > 0$ on a periodic domain, for the upwind and for the central flux.

<details>
<summary>Answer</summary>

With $v = u$, $`\int a\,u\,u_x\,dx = \frac a2\left[u(x_r)^2 - u(x_l)^2\right]`$ in each element. Sum over all elements and sort the terms by faces, with $u^-$ on the left and $u^+$ on the right of each face:

```math
\frac12\frac{d}{dt}\int u^2\,dx = \sum_{\text{faces}}\left[\frac a2\left((u^-)^2 - (u^+)^2\right) + \hat f\,(u^+ - u^-)\right]
```

For $\hat f = au^-$ the bracket is $-\frac a2(u^+ - u^-)^2$, which gives the equation of the text. For $\hat f = \frac a2(u^- + u^+)$ it is $`\frac a2\left[(u^-)^2 - (u^+)^2 + (u^+)^2 - (u^-)^2\right] = 0`$.

</details>

## References

- C. Canuto, M. Y. Hussaini, A. Quarteroni and T. A. Zang, *Spectral Methods: Fundamentals in Single Domains*, Springer, 2006.
- L. N. Trefethen, *Spectral Methods in MATLAB*, SIAM, 2000.
- J. P. Boyd, *Chebyshev and Fourier Spectral Methods*, 2nd ed., Dover, 2001.
- J. S. Hesthaven and T. Warburton, *Nodal Discontinuous Galerkin Methods: Algorithms, Analysis, and Applications*, Springer, 2008.
- G. E. Karniadakis and S. J. Sherwin, *Spectral/hp Element Methods for Computational Fluid Dynamics*, 2nd ed., Oxford University Press, 2005.
- S. A. Orszag, "On the elimination of aliasing in finite-difference schemes by filtering high-wavenumber components", *Journal of the Atmospheric Sciences*, 28(6), 1074, 1971.
- A. T. Patera, "A spectral element method for fluid dynamics: laminar flow in a channel expansion", *Journal of Computational Physics*, 54(3), 468–488, 1984.
- B. Cockburn and C.-W. Shu, "Runge–Kutta discontinuous Galerkin methods for convection-dominated problems", *Journal of Scientific Computing*, 16(3), 173–261, 2001.
- P.-O. Persson and J. Peraire, "Sub-cell shock capturing for discontinuous Galerkin methods", AIAA Paper 2006-112, 44th AIAA Aerospace Sciences Meeting, 2006.
- W. H. Reed and T. R. Hill, "Triangular mesh methods for the neutron transport equation", Los Alamos Scientific Laboratory Report LA-UR-73-479, 1973.
