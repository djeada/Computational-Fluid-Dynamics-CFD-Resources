# Numerical Stability

A computer stores the number 0.1 with an error of about $10^{-17}$. It seems absurd to worry about that. But suppose a program multiplies the error by 1.2 in every time step. After 200 steps it has grown by a factor of nearly $10^{16}$ and rivals the solution itself.

![A sine wave after 205 steps of explicit diffusion for two time steps, and the growth of the round-off error](../../../scripts/algorithms/von_neumann_amplification/von_neumann_round_off.png)

This is not a thought experiment. Both runs in the figure start from the same smooth sine wave and solve the same diffusion equation with the same formula. The time steps differ by about 20%. In one run the wave fades gently. In the other, a sawtooth rises out of nothing and destroys it. The right panel shows that it did not come from nowhere: it grew at a constant rate from the first step on, and for 150 steps nobody could have seen it.

A scheme that amplifies errors is **unstable**. This note shows how to find out beforehand, with a line or two of algebra, whether a scheme is stable and for which time steps.

## A Spike on Five Points

Diffusion obeys $`\partial\varphi/\partial t = \nu\,\partial^2\varphi/\partial x^2`$. The simplest scheme for it takes a forward difference in time and a central one in space, and is known by the initials FTCS:

```math
\varphi_j^{new} = \varphi_j + r\,(\varphi_{j+1} - 2\varphi_j + \varphi_{j-1}),
\qquad r = \frac{\nu\,\Delta t}{\Delta x^2}
```

Put a spike of height 1 on five points arranged in a ring, and take two steps.

|  | $r = 0.25$ | $r = 0.6$ |
| --- | --- | --- |
| Start | 0, 0, 1, 0, 0 | 0, 0, 1, 0, 0 |
| Step 1 | 0, 0.25, 0.5, 0.25, 0 | 0, 0.6, −0.2, 0.6, 0 |
| Step 2 | 0.0625, 0.25, 0.375, 0.25, 0.0625 | 0.36, −0.24, 0.76, −0.24, 0.36 |

Both columns keep the sum at 1, as they should. The left one looks like heat spreading. On the right the hottest point has become the coldest in one step, and in the next step the pattern flips again. Values that alternate from point to point are the signature of trouble.

A pure sawtooth, $\varphi_j = (-1)^j$, shows the reason. Both neighbours have the opposite sign, so $\varphi_j^{new} = \varphi_j + r(-1 - 2 - 1)\varphi_j = (1 - 4r)\varphi_j$. For $r = 0.6$ the factor is $-1.4$. The sawtooth changes sign and grows by 40% in every step.

## Every Wavelength at Once

The sawtooth is only one possible error. But on a periodic grid any error is a sum of waves, and a linear scheme with constant coefficients treats each wave separately. That is the idea of **von Neumann analysis**. Insert one wave and see by what factor it changes.

Write the wave as $\varphi_j = e^{\mathrm{i}j\theta}$, where $\mathrm{i}$ is the imaginary unit and $\theta$ the phase angle from one grid point to the next. A wave with $n$ points per wavelength has $\theta = 2\pi/n$; the sawtooth, with two points, has $\theta = \pi$ and is the shortest the grid can carry. Moving one point to the right multiplies the wave by $e^{\mathrm{i}\theta}$, so for FTCS diffusion one step multiplies it by

$$
G(\theta) = 1 + r\left(e^{\mathrm{i}\theta} - 2 + e^{-\mathrm{i}\theta}\right) = 1 -
4r\sin^2 \frac{\theta}{2}
$$

This is the **amplification factor**. The scheme is stable if $\lvert G\rvert \le 1$ for every $\theta$. Here $G$ never exceeds 1, and it is most negative for the sawtooth, where $G = 1 - 4r$. So the condition is

$$
r = \frac{\nu\Delta t}{\Delta x^2} \le \frac12
$$

In the opening figure $r = 0.55$ gives $1 - 2.2 = -1.2$, which is the growth rate drawn as a dotted line. The other run had $r = 0.45$ and a factor of $-0.8$ for the sawtooth.

Notice what the limit says about cost. Halve the grid spacing and the time step must be divided by four.

## Moving Things Along

For transport at a speed $u$, $`\partial\varphi/\partial t + u\,\partial\varphi/\partial x = 0`$, the exact solution moves without changing shape. The important number is the **Courant number** $C = u\Delta t/\Delta x$, the distance travelled per step in units of the cell size.

**The obvious scheme fails.** Take forward differences in time and central ones in space:

$$
\varphi_j^{new} = \varphi_j - \frac C2(\varphi_{j+1} - \varphi_{j-1}),
\qquad G = 1 - \mathrm{i}C\sin\theta,
\qquad \lvert G\rvert^2 = 1 + C^2\sin^2\theta
$$

This is larger than 1 for almost every wave and every time step. The scheme is accurate in the sense of Taylor series, and useless.

**Upwind.** The flow comes from the left, so take the difference to the left:

$$
\varphi_j^{new} = (1 - C)\varphi_j + C\varphi_{j-1},
\qquad \lvert G\rvert^2 = 1 - 2C(1 - C)(1 - \cos\theta)
$$

For $0 \le C \le 1$ the new value is a weighted average of two old ones. An average cannot exceed the larger of the two, and so nothing can grow. At $C = 1$ it is an exact shift by one cell. Beyond that one weight becomes negative, and the scheme is unstable.

**Lax–Friedrichs** makes FTCS stable by replacing $\varphi_j$ with the mean of its neighbours. **Lax–Wendroff** adds the next term of the Taylor series in time and is second-order accurate. All of these are summed up here:

| Scheme | For | $G(\theta)$ | Stable for |
| --- | --- | --- | --- |
| FTCS | Advection | $1 - \mathrm{i}C\sin\theta$ | Never |
| Upwind | Advection | $1 - C(1 - e^{-\mathrm{i}\theta})$ | $0 \le C \le 1$ |
| Lax–Friedrichs | Advection | $\cos\theta - \mathrm{i}C\sin\theta$ | $\lvert C\rvert \le 1$ |
| Lax–Wendroff | Advection | $1 - \mathrm{i}C\sin\theta - C^2(1 - \cos\theta)$ | $\lvert C\rvert \le 1$ |
| FTCS | Diffusion | $1 - 4r\sin^2(\theta/2)$ | $r \le 1/2$ |
| Implicit Euler (BTCS) | Diffusion | $1/(1 + 4r\sin^2(\theta/2))$ | Always |
| Crank–Nicolson | Diffusion | $(1 - 2r\sin^2(\theta/2))/(1 + 2r\sin^2(\theta/2))$ | Always |

![Amplitude factor and relative wave speed of four advection schemes at C = 0.8](../../../scripts/algorithms/von_neumann_amplification/von_neumann_amplification.png)

The factor $G$ says more than stable or unstable. Its size tells how much a wave is damped in each step, and its angle how far the wave moves. The exact solution has size 1 and angle $-C\theta$. In the figure, all curves are right at the left edge, for long waves, and all are wrong at the right edge. How many cells a wavelength needs depends on where on this axis one is willing to live.

Some numbers for upwind at $C = 0.8$. A wave of 10 cells is multiplied by 0.969 in each step. That sounds harmless, but one trip across 100 cells takes 125 steps, and $0.969^{125} = 0.019$. The wave is gone. A wave of 50 cells keeps 85% of its height.

![A square wave after one period, and the growth of the largest value for stable and unstable runs](../../../scripts/algorithms/von_neumann_amplification/von_neumann_square_wave.png)

A square wave contains all wavelengths, so it shows all defects together. After one trip upwind (orange) has rounded it off. Lax–Friedrichs (aqua) is worse and leaves stairs, because at $\theta = \pi$ its $\lvert G\rvert$ is 1 and the sawtooth survives. Lax–Wendroff (blue) keeps the edges but rings behind them, since its short waves travel too slowly and fall back. On the right, FTCS grows by up to 28% per step. Upwind at $C = 1.1$ explodes too. Its factor for the sawtooth is $1 - 2.2 = -1.2$, so before long it grows by almost 20% per step.

## Why Speed Limits Exist

There is a deeper reason for $C \le 1$, found by Courant, Friedrichs and Lewy in 1928, before computers existed. The exact solution at a point is the old value at a distance $u\Delta t$ upstream. If that place lies outside the points the scheme looks at, the scheme does not have the information it needs, and no choice of coefficients can make up for it. This is the **CFL condition**: the data the scheme uses must include the data the physics uses.

It is necessary but not sufficient. FTCS advection looks at the right points and is unstable all the same.

In several dimensions the contributions add up. First-order upwind needs $C_x + C_y + C_z \le 1$, and FTCS diffusion needs $r_x + r_y + r_z \le 1/2$.

What has stability to do with being right? A scheme is **consistent** if its equations turn into the differential equation when $\Delta x$ and $\Delta t$ go to zero. For a well-posed linear initial-value problem, a consistent scheme converges to the exact solution if and only if it is stable (Lax and Richtmyer, 1956). Consistency is checked with a Taylor series. Stability is the part that surprises people.

## Implicit Schemes Have No Limit, at a Price

If the space differences are taken at the new time, every new value depends on its new neighbours. A linear system has to be solved in each step, and in exchange the limit disappears. For diffusion, $G = 1/(1 + 4r\sin^2(\theta/2))$ lies between 0 and 1 for any $r$.

![Amplification factors at r = 5, and a square pulse after two large steps](../../../scripts/algorithms/von_neumann_amplification/von_neumann_implicit.png)

At $r = 5$, ten times the explicit limit, the FTCS curve (red) leaves the shaded band almost at once. The implicit curves stay inside. But compare them with the exact factor (dotted). For short waves the exact value is practically zero, implicit Euler (BTCS) gives 0.048, and Crank–Nicolson gives $-0.82$. The sawtooth survives there, with its sign flipping in each step. In the right panel this appears as spikes at the edges of the pulse. The scheme is stable and second-order accurate, and the picture is still wrong. [Time Integration](./time_integration.md) explains which methods avoid this.

For advection the price is damping. Implicit upwind has $\lvert G\rvert^2 = 1/(1 + 2C(1 + C)(1 - \cos\theta))$, always below 1. At $C = 5$ a wave of four cells keeps 13% of its height per step. On the way to a steady state that is welcome. For a vortex street it is a disaster. A stable time step is one at which the program survives, not one at which it is accurate.

## The Equation the Computer Really Solves

The behaviour of a scheme can also be read from a differential equation. Expand the upwind formula in Taylor series and keep one more term than usual. The result is the **modified equation** (Warming and Hyett, 1974):

```math
\frac{\partial\varphi}{\partial t} + u \frac{\partial\varphi}{\partial x} = \nu_{num}
\frac{\partial^2\varphi}{\partial x^2} + \dots,
\qquad \nu_{num} = \frac{u\,\Delta x}{2}(1 - C)
```

First-order upwind solves an equation with extra viscosity. For $C > 1$ this viscosity is negative, and a negative viscosity sharpens every bump without end. That is the instability again, seen from another side.

How large is it? Air at $30\ \text{m/s}$ on cells of $1\ \text{cm}$ with $C = 0.5$ gives $\nu_{num} = 0.075\ \text{m}^2/\text{s}$, five thousand times the viscosity of air. A car 4 m long has a Reynolds number of 8 million. Where the grid is that coarse and oblique to the flow, a first-order scheme computes something like $30\times4/0.075 = 1600$. The result may look smooth and convincing.

For Lax–Wendroff the leading term is a third derivative, $`-\tfrac16u\,\Delta x^2(1 - C^2)\,\partial^3\varphi/\partial x^3`$. Even derivatives damp; odd ones give each wavelength its own speed. That is the ringing. Godunov proved that a linear scheme cannot be better than first order and free of wiggles at the same time. The nonlinear limiters in [Convection Schemes](../fvm/convection_schemes.md) are the way around this theorem.

## Time Steps for Real Solvers

Real flow equations are nonlinear and have boundaries, so the analysis is applied with coefficients frozen at their local values. The result is a good guide and not a guarantee.

In a compressible flow the fastest signal is a sound wave travelling with the stream. In three dimensions a common estimate for a cell is

```math
\Delta t \le \frac{C_{max}}{\dfrac{\lvert u\rvert + c}{\Delta x} + \dfrac{\lvert v\rvert + c}{\Delta y} + \dfrac{\lvert w\rvert + c}{\Delta z}}
```

with $c$ the speed of sound and $C_{max}$ about 1 for the simplest explicit scheme. Viscosity adds the limit $\Delta t \le \tfrac12\Delta y^2/\nu$. For thin cells at a wall it is by far the stricter one, and codes treat viscous terms across the layer implicitly.

**An example.** Air flows at $30\ \text{m/s}$ along a wall. The cells are 1 mm long and 0.02 mm high. Sound along the wall gives $10^{-3}/(30 + 340) = 2.7\ \mu\text{s}$. Sound across the cell gives $2\times10^{-5}/340 = 0.06\ \mu\text{s}$. Viscosity across the cell gives $\tfrac12\times(2\times10^{-5})^2/(1.5\times10^{-5}) = 13\ \mu\text{s}$. To simulate one second an explicit code needs about 17 million steps, and the culprit is sound bouncing between the faces of thin cells. An incompressible solver has no sound. It needs $10^{-3}/30 = 33\ \mu\text{s}$ along the wall and can treat the rest implicitly.

Implicit solvers for the nonlinear equations are not unlimited in practice either. The linearization is only good for small changes, and a strong transient at the start can wreck a large step. Codes begin with a small Courant number and raise it as the solution settles.

**Steady flows.** If only the end state matters, the path to it may be nonsense. Then each cell can advance with its own largest stable step. This is called **local time stepping**. On a mesh with cells from 1 mm to 1 m the step varies by a factor of 1000, and the large cells no longer wait for the small ones. The converged solution makes all fluxes balance, and the time step has dropped out of it. The intermediate states mean nothing, so the trick must not be used for unsteady flow. A version whose steps grow as the residual falls appears again in [Dealing with Nonlinearity](./dealing_with_nonlinearity.md).

**What the analysis misses.** Boundaries can destabilize a scheme that passes the test, and there is a separate theory for them (Strikwerda, 2004). Nonlinear equations can feed short waves by themselves and blow up at time steps that the linear theory allows. If a run diverges, look where it starts: at a boundary, at a bad cell or everywhere at once. Only the last points to the time step alone.

## Related Scripts

- [Von Neumann Amplification Factors](../../../scripts/algorithms/von_neumann_amplification/): computes the von Neumann amplification factor $G(\theta)$ of the classic finite-difference schemes for linear advection and diffusion and checks the predictions by marching a square wave with each scheme.
- [Stability Regions of Time Integrators](../../../scripts/algorithms/time_integrator_stability/): draws the absolute-stability regions of explicit Euler, RK2, RK3, RK4, AB2 and BDF2 and overlays the eigenvalues of semi-discrete advection and diffusion operators, so the stable pairings of a spatial scheme and a time integrator can be read off directly.
- [1D Heat and Wave Equation Simulations](../../../scripts/simulations/1d_heat_and_wave_equations/): solves the 1D heat equation with the implicit Crank–Nicolson scheme and the 1D wave equation with the explicit leapfrog scheme, animating both from the same initial Gaussian pulse.
- [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/): solves the 2D compressible Euler equations for a Mach 3 stream that meets a forward-facing step in a wind tunnel, the benchmark of Woodward and Colella (1984), and animates the shock pattern that forms.
- [Lid-Driven Cavity Flow Simulation](../../../scripts/simulations/lid_driven_cavity/): solves the 2D incompressible Navier-Stokes equations for flow in a square cavity driven by a moving lid at a Reynolds number of 100 and animates the velocity field.
- [2D Schrödinger Equation Simulation](../../../scripts/simulations/schroedinger_equation/): solves the time-dependent Schrödinger equation for a free particle in two dimensions with the split-step Fourier method and animates the probability density of the spreading wavepacket as a 3D surface.
- [2D Wave Equation Simulation](../../../scripts/simulations/2d_wave_simulation/): solves the 2D scalar wave equation on a square domain with an explicit leapfrog finite difference scheme and animates the result as a 3D surface.
- [Decaying 2D Turbulence](../../../scripts/simulations/decaying_2d_turbulence/): simulates freely decaying two-dimensional turbulence in a doubly periodic box and animates how a random vorticity field organises itself into coherent vortices that merge into ever larger ones.
- [Gray-Scott Reaction-Diffusion Simulation](../../../scripts/simulations/gray_scott_reaction_diffusion/): simulates the Gray-Scott reaction-diffusion system, in which two chemicals that react and diffuse on a periodic square turn a small seeded square into self-replicating spots or branching coral, and animates the concentration of one of them with Matplotlib.
- [Kelvin-Helmholtz Instability Simulation](../../../scripts/simulations/kelvin_helmholtz_instability/): simulates the Kelvin-Helmholtz instability, the rolling-up of a shear layer between fluid streams moving in opposite directions, in a periodic 2D incompressible flow animated with Matplotlib.
- [Mach Cone of a Moving Sound Source](../../../scripts/simulations/mach_cone_moving_source/): simulates the sound of a small source that accelerates from rest to twice the speed of sound and animates its pressure field, from the Doppler-compressed wavefronts of a subsonic source through the pile-up at Mach 1 to the Mach cone of a supersonic one.
- [Picard Iteration and Newton's Method for Steady Burgers](../../../scripts/algorithms/picard_vs_newton/): solves the discretized steady viscous Burgers equation, a 1D model of the convective nonlinearity in the Navier–Stokes equations, with Picard iteration and Newton's method and compares their convergence.
- [Raindrops on a Pond: Shallow-Water Ripples](../../../scripts/simulations/shallow_water_ripples/): simulates raindrops falling on a square basin of still water by solving the 2D shallow-water equations with a conservative finite-volume scheme, and animates the free surface as shaded relief.
- [Rayleigh-Bénard Convection Simulation](../../../scripts/simulations/rayleigh_benard_convection/): simulates Rayleigh-Bénard convection, the buoyancy-driven flow in a fluid layer heated from below and cooled from above, and animates the temperature field with Matplotlib.
- [Rayleigh-Taylor Instability](../../../scripts/simulations/rayleigh_taylor_instability/): simulates the Rayleigh-Taylor instability of heavy fluid resting on light fluid in a tall 2D box and animates how a rippled interface grows into rising bubbles and falling mushroom-shaped spikes.
- [Simplified Real-Time Fluid Dynamics Simulator](../../../scripts/simulations/simplified_real_time_fluid_dynamics_simulator/): is an interactive 2D smoke simulation that uses Jos Stam's Stable Fluids algorithm (1999) to approximate the incompressible Navier-Stokes equations fast enough to run in real time in a Matplotlib window.
- [TVD Limiters for Linear Advection](../../../scripts/algorithms/tvd_limiters_advection/): advects a Gaussian, a square wave and a triangle once around a periodic domain with first-order upwind, Lax–Wendroff and flux-limited TVD schemes, and shows the trade-off that Godunov's theorem forces on linear schemes.

## Exercises

**Exercise 1.** A sound pulse in still air ($c = 340\ \text{m/s}$, $\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$) is computed explicitly on a one-dimensional grid of 1 mm. How many steps does it take to simulate 10 ms? Does viscosity limit the step? At which grid spacing would the two limits be equal?

<details>
<summary>Answer</summary>

$\Delta t = 10^{-3}/340 = 2.94\ \mu\text{s}$, so 3400 steps.

The viscous limit is $\tfrac12\times10^{-6}/(1.5\times10^{-5}) = 33\ \text{ms}$, which is irrelevant here.

They are equal when $\Delta x/c = \Delta x^2/2\nu$, so $\Delta x = 2\nu/c = 0.088\ \mu\text{m}$. This is about the mean free path of air molecules. In a compressible explicit code with equal cells in all directions, sound always sets the step.

</details>

**Exercise 2.** At $r = 0.6$ a round-off error of $10^{-16}$ sits in the sawtooth mode. After how many steps does it reach 1? And at $r = 0.51$?

<details>
<summary>Answer</summary>

At $r = 0.6$ the factor is $1.4$: $16\ln10/\ln1.4 = 109.5$, so 110 steps.

At $r = 0.51$ it is $1.04$: $36.84/\ln1.04 = 939.3$, so 940 steps. A test run of 500 steps would look perfect.

</details>

**Exercise 3.** Apply two upwind steps with $C = 0.5$ to the spike $0, 0, 1, 0, 0$ with the flow to the right. Compute the variance of the result and compare it with $2\nu_{num}t$.

<details>
<summary>Answer</summary>

Each step gives half of a value to the next point: $0, 0, 0.5, 0.5, 0$, then $0, 0, 0.25, 0.5, 0.25$.

The centre has moved one cell, as it should. The variance is $0.25\times1 + 0.25\times1 = 0.5$ cells squared.

In units of cells and steps, $\nu_{num} = \tfrac12C(1 - C) = 0.125$, and $2\nu_{num}t = 2\times0.125\times2 = 0.5$. The spreading is exactly the numerical viscosity.

</details>

**Exercise 4.** A wave of 20 cells is transported over 200 cells with upwind at $C = 0.5$. How much of its height is left?

<details>
<summary>Answer</summary>

$\theta = 2\pi/20$ and $\cos\theta = 0.9511$. Then $\lvert G\rvert^2 = 1 - 2\times0.5\times0.5\times0.0489 = 0.97553$.

The trip takes $200/0.5 = 400$ steps. The height left is $0.97553^{200} = 0.007$. Less than 1% survives, with 20 cells per wavelength.

</details>

**Exercise 5.** Someone replaces the forward time step in FTCS advection by the midpoint of the two neighbouring time levels: $\varphi_j^{n+1} = \varphi_j^{n-1} - C(\varphi_{j+1}^n - \varphi_{j-1}^n)$ (leapfrog). Show that $\lvert G\rvert = 1$ for $C \le 1$.

<details>
<summary>Answer</summary>

Insert $\varphi_j^n = G^ne^{\mathrm{i}j\theta}$: $G^2 = 1 - 2\mathrm{i}CG\sin\theta$. With $s = C\sin\theta$ the solutions are

```math
G = -\mathrm{i}s \pm \sqrt{1 - s^2}
```

For $\lvert s\rvert \le 1$ the root is real and $\lvert G\rvert^2 = s^2 + 1 - s^2 = 1$. No wave is damped and none grows. The [2D wave simulation](../../../scripts/simulations/2d_wave_simulation/) uses the same idea. The lack of damping also means that errors, once made, stay forever.

</details>

## References

- Courant, R., Friedrichs, K., and Lewy, H., "Über die partiellen Differenzengleichungen der mathematischen Physik", *Mathematische Annalen* 100, 32–74, 1928.
- Lax, P. D., and Richtmyer, R. D., "Survey of the stability of linear finite difference equations", *Communications on Pure and Applied Mathematics* 9(2), 267–293, 1956.
- Charney, J. G., Fjørtoft, R., and von Neumann, J., "Numerical integration of the barotropic vorticity equation", *Tellus* 2(4), 237–254, 1950.
- Warming, R. F., and Hyett, B. J., "The modified equation approach to the stability and accuracy analysis of finite-difference methods", *Journal of Computational Physics* 14(2), 159–179, 1974.
- Strikwerda, J. C., *Finite Difference Schemes and Partial Differential Equations*, 2nd ed., SIAM, 2004.
- LeVeque, R. J., *Finite Difference Methods for Ordinary and Partial Differential Equations*, SIAM, 2007.
- LeVeque, R. J., *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press, 2002.
- Hirsch, C., *Numerical Computation of Internal and External Flows*, Vol. 1, 2nd ed., Butterworth-Heinemann, 2007.
- Ferziger, J. H., Perić, M., and Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
