# Time Integration

A vortex turns in place. In reality it turns forever, or nearly so. Compute it with the simplest formula and it spirals outward, gaining energy from nowhere, until the numbers overflow. Compute it with the second simplest and it spirals inward and dies. Neither program contains a mistake. The time step is a source of physics of its own, and this note is about choosing one that does no harm.

The question comes up in every unsteady calculation, and also in steady ones that are reached by marching. First we follow the vortex with three formulas. That leads to a picture, the stability region, from which the largest permissible time step can be read. Then we look at accuracy, at problems in which one process is a thousand times faster than the rest, and at what codes do in practice.

## From a Flow to a Set of Rotating and Fading Numbers

Discretize space first and leave time alone. The unknowns in the cells, collected in a vector $\boldsymbol\varphi$, then satisfy a large system of ordinary differential equations,

$$
\frac{d\boldsymbol\varphi}{dt} = \mathbf{L}(\boldsymbol\varphi)
$$

where $\mathbf{L}$ contains all fluxes and sources. This separation is called the **method of lines**. For a linear system with a complete set of eigenvectors, the solution is a sum of modes, and each mode follows its own small equation:

$$
\frac{dy}{dt} = \lambda y,
\qquad y(t) = y_0e^{\lambda t}
$$

If $\lambda$ is real and negative, the mode fades. That is what friction and conduction do. If $\lambda = i\omega$ is imaginary, the mode rotates at constant size in the complex plane. That is what waves and transport do. A flow contains millions of such modes, and a time integrator has to treat all of them decently, including those nobody is interested in.

## A Vortex Under Three Formulas

Take the rotating mode with $\omega = 1\ \text{s}^{-1}$, so $y' = iy$, start at $y = 1$ and choose the step $\Delta t = 0.5\ \text{s}$. One turn lasts $6.28\ \text{s}$, so this is about 13 steps per turn.

**Explicit Euler** moves along the tangent at the old point: $`y^{new} = y + \Delta t\,iy = (1 + 0.5i)y`$. The size of the factor is $\sqrt{1 + 0.25} = 1.118$. The radius grows by 11.8% per step, since a tangent always leads out of the circle.

**Implicit Euler** uses the slope at the new point: $`y^{new} = y + \Delta t\,iy^{new}`$, so $y^{new} = y/(1 - 0.5i)$. The factor has size $1/1.118 = 0.894$. The radius shrinks by 10.6% per step.

**Crank–Nicolson** averages the two slopes: $`y^{new} = \dfrac{1 + 0.25i}{1 - 0.25i}\,y`$. Numerator and denominator have the same size, so the factor is exactly 1.

![Orbits of a rotating mode under three integrators, and the amplitude against time](../../../scripts/algorithms/time_integrator_stability/time_integrator_orbits.png)

After 12 steps the amplitudes are 3.81, 0.26 and 1.00. Crank–Nicolson stays on the circle, but it does not keep the right time. Its angle per step is $2\arctan0.25 = 0.490$ instead of $0.5$, so it lags by 2%.

A smaller step helps Euler less than one might hope. The factor is $\sqrt{1 + (\omega\Delta t)^2}$, always larger than 1. Growth over a fixed time can be made small, but every step still adds energy.

## Stability Regions

Every formula in this note turns $y' = \lambda y$ into multiplication by a number that depends only on the product $z = \lambda\Delta t$. For one-step methods we write $y^{n+1} = R(z)y^n$. The **stability region** is the set of complex $z$ with $\lvert R(z)\rvert \le 1$, where modes do not grow.

For explicit Euler, $R = 1 + z$, and the region is a disc of radius 1 around $-1$. **Runge–Kutta methods** of order $p$ up to 4 with as many stages have the first $p + 1$ terms of the exponential series,

$$
R(z) = 1 + z + \frac{z^2}{2} + \dots + \frac{z^p}{p!}
$$

and their regions grow with $p$. The classical fourth-order method (RK4) evaluates the right-hand side four times per step:

```math
\begin{aligned}
\mathbf{k}_1 &= \mathbf{L}(\boldsymbol\varphi^n), &
\mathbf{k}_2 &= \mathbf{L}(\boldsymbol\varphi^n + \tfrac{\Delta t}{2}\mathbf{k}_1), \\
\mathbf{k}_3 &= \mathbf{L}(\boldsymbol\varphi^n + \tfrac{\Delta t}{2}\mathbf{k}_2), &
\mathbf{k}_4 &= \mathbf{L}(\boldsymbol\varphi^n + \Delta t\,\mathbf{k}_3), \\
\boldsymbol\varphi^{n+1} &= \boldsymbol\varphi^n + \tfrac{\Delta t}{6}(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4)
\end{aligned}
```

![Stability regions of Runge–Kutta and two-step methods, and the eigenvalues of three operators](../../../scripts/algorithms/time_integrator_stability/time_integrator_stability.png)

To use such a picture, one needs to know where the flow puts its eigenvalues. On a uniform grid with periodic ends the modes are waves, and a wave with phase angle $\theta$ per cell gives

| Operator | $\lambda\Delta t$ | Where it lies |
| --- | --- | --- |
| Advection, central differences | $-iC\sin\theta$ | Imaginary axis, up to $\pm iC$ |
| Advection, first-order upwind | $-C(1 - e^{-i\theta})$ | Circle of radius $C$ around $-C$ |
| Diffusion, central differences | $-4r\sin^2(\theta/2)$ | Negative real axis, down to $-4r$ |

Here $C = u\Delta t/\Delta x$ is the **Courant number**, the number of cells the flow crosses in one step, and $r = \nu\Delta t/\Delta x^2$ is the diffusion number.

The right panel of the figure lays these over two of the regions. The calculation is stable if all marks lie inside. Upwind advection at $C = 0.8$ (circles) fits into Euler's disc, and it would just fit at $C = 1$. Diffusion at $r = 0.5$ (triangles) reaches exactly to the edge at $-2$. Central advection (diamonds) lies on the imaginary axis, which Euler's disc touches only at zero. No time step makes that pair stable, a famous trap for beginners. RK4 covers a long piece of the axis and handles it easily.

The script finds these limits:

| Method | Order | Reach on the negative real axis | Reach on the imaginary axis |
| --- | --: | --: | --: |
| Explicit Euler | 1 | 2 | 0 |
| RK2 | 2 | 2 | 0 |
| RK3 | 3 | 2.513 | 1.732 |
| RK4 | 4 | 2.785 | 2.828 |
| AB2 (Adams–Bashforth) | 2 | 1 | 0 |
| Implicit Euler | 1 | unlimited | unlimited |
| Crank–Nicolson | 2 | unlimited | unlimited |
| BDF2 (backward differences) | 2 | unlimited | unlimited |

The two-step methods use the previous step as well. AB2 is $\boldsymbol\varphi^{n+1} = \boldsymbol\varphi^n + \Delta t(\tfrac32\mathbf{L}^n - \tfrac12\mathbf{L}^{n-1})$ and needs only one evaluation per step. BDF2 is $`\tfrac32\boldsymbol\varphi^{n+1} - 2\boldsymbol\varphi^n + \tfrac12\boldsymbol\varphi^{n-1} = \Delta t\,\mathbf{L}^{n+1}`$ and is implicit. In the middle panel of the figure, BDF2 is unstable only inside the violet shape, on the side where the exact solution grows anyway.

**A time step from the table.** Air moves at $20\ \text{m/s}$ over cells of $2\ \text{mm}$, with central differences and RK4. The imaginary limit gives $C \le 2.83$, so $\Delta t \le 2.83\times0.002/20 = 0.28\ \text{ms}$. For the viscous terms $4r \le 2.785$ gives $r \le 0.696$ and $\Delta t \le 0.696\times(0.002)^2/(1.5\times10^{-5}) = 186\ \text{ms}$. Convection sets the step. At a wall with cells $10\ \mu\text{m}$ thin the viscous limit falls to $4.6\ \mu\text{s}$, and the roles are reversed.

Two cautions. RK2 and AB2 have no reach on the imaginary axis either, but for them the growth is very slow, $\lvert R\rvert \approx 1 + \lvert z\rvert^4/8$ for RK2, and a little dissipation in the space scheme hides it. And the picture is exact only when the eigenvectors are orthogonal. With inflow and outflow boundaries, errors may grow for a while before they decay, even if every eigenvalue lies inside.

## Accuracy

Stability only says that a solution is not absurd. The **order** says how fast its error shrinks. A method of order $p$ makes an error of size $\Delta t^{p+1}$ in each step. The number of steps grows as $1/\Delta t$, so the error at a fixed time is of size $\Delta t^p$.

![Error against time step and against work for four explicit methods](../../../scripts/algorithms/time_integrator_stability/time_integrator_order.png)

The test equation is $y' = y\cos t$ with the solution $e^{\sin t}$. On the left the slopes are the orders. On the right the same errors are plotted against the number of evaluations of the right-hand side, which is what a flow solver spends its time on. For an error of $10^{-2}$, all methods are within reach. For $10^{-4}$, Euler would need about 15,000 evaluations, RK4 fewer than 40. Four stages per step pay for themselves.

In a flow calculation the space error is usually of second order and sets the floor. High order in time then buys mainly a longer stable step and accurate phases of waves.

Compressible solvers with shocks have another wish. Their space schemes are designed so that one explicit Euler step cannot create new maxima or negative densities. The three-stage method of Shu and Osher (1988) consists of nothing but weighted averages of Euler steps,

```math
\begin{aligned}
\boldsymbol\varphi^{(1)} &= \boldsymbol\varphi^n + \Delta t\,\mathbf{L}(\boldsymbol\varphi^n) \\
\boldsymbol\varphi^{(2)} &= \tfrac34\boldsymbol\varphi^n + \tfrac14\left(\boldsymbol\varphi^{(1)} + \Delta t\,\mathbf{L}(\boldsymbol\varphi^{(1)})\right) \\
\boldsymbol\varphi^{n+1} &= \tfrac13\boldsymbol\varphi^n + \tfrac23\left(\boldsymbol\varphi^{(2)} + \Delta t\,\mathbf{L}(\boldsymbol\varphi^{(2)})\right)
\end{aligned}
```

so it inherits the property and is of third order at the same time. Such methods are called strong-stability-preserving (Gottlieb, Shu and Tadmor, 2001).

## Stiffness: One Fast Process Spoils the Day

Near a wall, momentum diffuses across a cell of $1\ \mu\text{m}$ in about $0.07\ \mu\text{s}$. The flow outside changes in milliseconds. Nobody wants to follow the first process; it only keeps the thin cells in equilibrium with their surroundings. But an explicit method must take steps shorter than its time scale or blow up. A problem is called **stiff** when the step is dictated by stability and not by anything one wants to see. Thin cells, sound at low Mach number, chemical reactions and the source terms of turbulence models all make a problem stiff.

An **A-stable** method has the whole left half-plane in its stability region. It never blows up on a decaying mode, whatever the step. No explicit method is A-stable. But is that enough? The following test has the solution $\cos t + e^{-1000t}$, a slow motion plus a transient that lasts a millisecond:

```math
y' = -1000\,(y - \cos t) - \sin t,
\qquad y(0) = 2
```

![Three implicit methods on a stiff problem, and the factor per step against the stiffness](../../../scripts/algorithms/time_integrator_stability/time_integrator_stiff.png)

The step is $\Delta t = 50\ \text{ms}$, so $z = -50$. RK4 is not in the left panel because it cannot be: its factor is $2.4\times10^5$ per step and it overflows. Implicit Euler and BDF2 forget the transient within two or three steps and follow the slow motion. Crank–Nicolson also stays bounded, but look at the zigzag. Its factor is

$$
R(-50) = \frac{1 - 25}{1 + 25} = -0.923
$$

so the transient changes sign in every step and loses only 8% of its size. The right panel shows why no step size cures this: for very fast modes the factor tends to $-1$, while those of implicit Euler and BDF2 tend to 0. A method that is A-stable and whose factor vanishes for $z \to -\infty$ is called **L-stable**. If a computed force oscillates from step to step and the pattern has a period of exactly two steps, suspect Crank–Nicolson.

The price of implicit methods is that $\mathbf{L}$ is evaluated at the unknown new state. Each step requires the solution of a large nonlinear system, as described in [Dealing with Nonlinearity](./dealing_with_nonlinearity.md) and [Direct and Iterative Solvers](./direct_and_iterative_solvers.md).

And stability without accuracy is of little use. In the vortex example, implicit Euler with a step of half a turn would be perfectly stable. The vortex would lose 70% of its strength in that single step.

## What Codes Do

Unsteady flows in engineering are mostly computed with BDF2 and large steps. Each step has to solve $\tfrac{1}{2\Delta t}(3\boldsymbol\varphi - 4\boldsymbol\varphi^n + \boldsymbol\varphi^{n-1}) - \mathbf{L}(\boldsymbol\varphi) = 0$. **Dual time stepping** (Jameson, 1991) treats this as a steady problem and marches it to convergence in an artificial time $\tau$,

$$
\frac{d\boldsymbol\varphi}{d\tau} = -\left(\frac{3\boldsymbol\varphi - 4\boldsymbol\varphi^n + \boldsymbol\varphi^{n-1}}{2\Delta t} - \mathbf{L}(\boldsymbol\varphi)\right)
$$

with all the shortcuts that are allowed when only the end state counts. If the inner iteration converges, the result is BDF2, whatever path led to it. If it is cut off after a few iterations, the scheme becomes something unknown with a large error, and no warning is printed. Pressure-based codes use outer iterations of the PISO or PIMPLE type for the same purpose ([Pressure–Velocity Coupling](../fvm/pressure_velocity_coupling.md)).

| Situation | Common choice | What sets the step |
| --- | --- | --- |
| Compressible flow with shocks | Strong-stability-preserving RK2 or RK3 | Sound, $C \lesssim 1$ |
| Resolved turbulence (DNS, LES) | RK3, RK4 or AB2 for convection, Crank–Nicolson for diffusion | Convection, $C$ about 1 |
| Vortex shedding, moving parts | BDF2 with inner iterations | Accuracy: 50 or more steps per period |
| Steady flow by marching | Implicit Euler, a different step in each cell | The largest stable step |
| Chemistry, turbulence sources | Implicit in the source terms only | The flow |

The second row splits the equation: the harmless part is explicit, the stiff part implicit. Kim and Moin (1985) made this combination popular for incompressible flow.

Whatever the choice, halve the step once and compare. It is the same test as refining the grid, and it is skipped more often.

## Related Scripts

- [Stability Regions of Time Integrators](../../../scripts/algorithms/time_integrator_stability/): draws the absolute-stability regions of explicit Euler, RK2, RK3, RK4, AB2 and BDF2 and overlays the eigenvalues of semi-discrete advection and diffusion operators, so the stable pairings of a spatial scheme and a time integrator can be read off directly.
- [Von Neumann Amplification Factors](../../../scripts/algorithms/von_neumann_amplification/): computes the von Neumann amplification factor $G(\theta)$ of the classic finite-difference schemes for linear advection and diffusion and checks the predictions by marching a square wave with each scheme.
- [Decaying 2D Turbulence](../../../scripts/simulations/decaying_2d_turbulence/): simulates freely decaying two-dimensional turbulence in a doubly periodic box and animates how a random vorticity field organises itself into coherent vortices that merge into ever larger ones.
- [Raindrops on a Pond: Shallow-Water Ripples](../../../scripts/simulations/shallow_water_ripples/): simulates raindrops falling on a square basin of still water by solving the 2D shallow-water equations with a conservative finite-volume scheme, and animates the free surface as shaded relief.
- [1D Heat and Wave Equation Simulations](../../../scripts/simulations/1d_heat_and_wave_equations/): solves the 1D heat equation with the implicit Crank–Nicolson scheme and the 1D wave equation with the explicit leapfrog scheme, animating both from the same initial Gaussian pulse.

## Exercises

**Exercise 1.** Heun's method (RK2) first takes an Euler step to $\varphi^\ast$ and then uses the average of the slopes at both ends. Derive $R(z)$ and show that $\lvert R(iy)\rvert > 1$ for every real $y \ne 0$. How much does the vortex of this note grow in 12 steps?

<details>
<summary>Answer</summary>

$\varphi^\ast = (1 + z)\varphi$ and $\varphi^{new} = \varphi + \tfrac z2(\varphi + (1 + z)\varphi)$, so $R = 1 + z + z^2/2$.

On the imaginary axis $\lvert R\rvert^2 = (1 - y^2/2)^2 + y^2 = 1 + y^4/4$.

For $y = 0.5$ this is $1.0156$, a factor $1.0078$ per step and $1.098$ after 12 steps. Euler gave 3.81. The method is formally unstable but may be usable for short runs.

</details>

**Exercise 2.** Diffusion with $\nu = 10^{-3}\ \text{m}^2/\text{s}$ is computed on 1 mm cells. Find the largest stable step for explicit Euler, RK3 and RK4, and the number of right-hand-side evaluations per second of simulated time. Which is cheapest?

<details>
<summary>Answer</summary>

$\Delta x^2/\nu = 1\ \text{ms}$. The limits are $r = 2/4$, $2.513/4$ and $2.785/4$, so the steps are 0.500, 0.628 and 0.696 ms.

The evaluations per second are $1/0.0005 = 2000$, $3/0.000628 = 4780$ and $4/0.000696 = 5750$.

Euler is cheapest. For pure diffusion the higher methods pay only through accuracy.

</details>

**Exercise 3.** How many steps do Crank–Nicolson, BDF2 and implicit Euler need to reduce the transient at $z = -50$ to one thousandth?

<details>
<summary>Answer</summary>

Crank–Nicolson: $\ln1000/\lvert\ln0.923\rvert = 86.3$, so 87 steps.

BDF2: the factor $\xi$ solves $(1.5 + 50)\xi^2 - 2\xi + 0.5 = 0$, with roots of size $\sqrt{0.5/51.5} = 0.0985$. That takes 3 steps.

Implicit Euler: the factor is $1/51 = 0.0196$. That takes 2 steps.

</details>

**Exercise 4.** A cylinder sheds vortices at 20 Hz. The smallest cells measure 1 mm, where the flow moves at 15 m/s. Compare the step that gives 100 steps per period with the step for $C = 1$. Which kind of method fits?

<details>
<summary>Answer</summary>

The period is 50 ms, so 100 steps per period means $\Delta t = 0.5$ ms.

$C = 1$ requires $0.001/15 = 0.067$ ms. An explicit method would need 7.5 times as many steps as the physics asks for, and far more if the cells at the wall are thinner still. An implicit second-order method at a Courant number of 7.5 is the natural choice, provided that the inner iterations are converged.

</details>

**Exercise 5.** Compute $R(i)$ for RK4. By how much do amplitude and phase err in one step, and after how many steps has the amplitude fallen by 10%?

<details>
<summary>Answer</summary>

$R(i) = 1 + i - \tfrac12 - \tfrac i6 + \tfrac1{24} = 0.54167 + 0.83333i$.

The size is $0.9939$, a loss of 0.61% per step. The angle is $0.9944$ instead of 1, a lag of 0.56%.

$\ln0.9/\ln0.9939 = 17.3$, so after about 17 steps. This is less than three turns. A mode with $\omega\Delta t = 1$ has only 6 steps per turn, and even RK4 cannot carry it far.

</details>

## References

- Hairer, E., and Wanner, G., *Solving Ordinary Differential Equations II: Stiff and Differential-Algebraic Problems*, 2nd ed., Springer, 1996.
- Hairer, E., Nørsett, S. P., and Wanner, G., *Solving Ordinary Differential Equations I: Nonstiff Problems*, 2nd ed., Springer, 1993.
- LeVeque, R. J., *Finite Difference Methods for Ordinary and Partial Differential Equations*, SIAM, 2007.
- Shu, C.-W., and Osher, S., "Efficient implementation of essentially non-oscillatory shock-capturing schemes", *Journal of Computational Physics* 77(2), 439–471, 1988.
- Gottlieb, S., Shu, C.-W., and Tadmor, E., "Strong stability-preserving high-order time discretization methods", *SIAM Review* 43(1), 89–112, 2001.
- Jameson, A., "Time dependent calculations using multigrid, with applications to unsteady flows past airfoils and wings", AIAA Paper 91-1596, 1991.
- Kim, J., and Moin, P., "Application of a fractional-step method to incompressible Navier–Stokes equations", *Journal of Computational Physics* 59(2), 308–323, 1985.
- Ferziger, J. H., Perić, M., and Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
