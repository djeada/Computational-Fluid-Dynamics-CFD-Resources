# Riemann Solvers and Godunov Methods

A finite volume scheme stores one state per cell. At the face between two cells it therefore finds two different gases: one density, velocity and pressure on the left, another on the right. What flows through the face?

An average of the two sides is a poor guess. In [Convection Schemes](convection_schemes.md) the answer was to look upstream, but a gas has no single upstream side. Sound runs both ways through it, and the flow carries its density along at yet another speed. In 1959 Godunov proposed to ask physics instead. Two gases that meet at a plane form a small shock tube, whose diaphragm has just been removed. That problem has an exact solution, and the solution contains the flux.

This is the **Riemann problem**, and a function that turns two states into one flux is a *Riemann solver*. The note begins with an equation simple enough to do by hand, moves on to gas dynamics, and ends with the practical question of how much of the exact answer one can leave out.

## The Idea on One Equation

Burgers' equation is the simplest model of a gas that can form shocks:

$$
\frac{\partial u}{\partial t} +
\frac{\partial}{\partial x}\left(\frac{u^2}{2}\right) = 0
$$

Each value of $u$ travels with its own speed, which is $u$ itself. Let $u$ jump from $u_L$ on the left to $u_R$ on the right.

If $u_L > u_R$, the fast part runs into the slow part. The jump stays sharp, a shock. A balance over the jump, flux difference divided by the difference of the states, gives its speed:

$$
s = \frac{\frac12u_L^2 - \frac12u_R^2}{u_L - u_R} = \frac{u_L + u_R}{2}
$$

If $u_L < u_R$, the two sides move apart. The gap is filled by all values in between, each at its place $x = ut$. This is a fan, $u = x/t$ for $u_L < x/t < u_R$.

In both cases the solution depends on $x/t$ only. At the face, $x = 0$, it has the same value at all times, and so has the flux. A scheme needs just this one number.

**Example.** For $u_L = 2$, $u_R = -1$ the shock moves with $s = 0.5$ to the right. The face is behind it, sees $u = 2$, and the flux is $\frac12 \times 2^2 = 2$. For $u_L = -1$, $u_R = 2$ the fan covers the face. There $u = x/t = 0$, and the flux is $0$. The mean of the two physical fluxes, $\frac12(2 + 0.5) = 1.25$, would be wrong both times.

## Godunov's Method

Now regard the cell averages as a staircase, with a Riemann problem at every step. Integrating the conservation law over a cell and a time step gives, without any approximation,

$$
\mathbf{U}_i^{n+1} = \mathbf{U}_i^n -
\frac{\Delta t}{\Delta x}\left(\mathbf{F}_{i+1/2} - \mathbf{F}_{i-1/2}\right)
$$

with the time-averaged fluxes $\mathbf{F}$. The fluxes come from the Riemann problems, and they are constant as long as no wave from the neighbouring face arrives. That limits the time step:

```math
C = \frac{\Delta t\,S_{\max}}{\Delta x} \le 1
```

where $S_{\max}$ is the speed of the fastest wave. The only approximation is the staircase itself, since at the end of each step the solution is averaged over the cell again. This makes the method first-order accurate. It is conservative by construction, so shocks move at the right speed.

## Three Waves in a Gas

The Euler equations carry mass, momentum and energy:

```math
\mathbf{U} = \begin{pmatrix} \rho \\ \rho u \\ E \end{pmatrix},
\qquad
\mathbf{F} = \begin{pmatrix} \rho u \\ \rho u^2 + p \\ (E + p)u \end{pmatrix},
\qquad
p = (\gamma - 1)\left(E - \tfrac12\rho u^2\right)
```

Small disturbances travel with three speeds, the eigenvalues of $\partial\mathbf{F}/\partial\mathbf{U}$: $u - c$, $u$ and $u + c$, where $c = \sqrt{\gamma p/\rho}$ is the speed of sound. A jump therefore breaks into three waves:

| Wave | What it is | What changes across it |
| --- | --- | --- |
| left and right | a shock if it compresses the gas, a fan if it expands it | $\rho$, $u$ and $p$ |
| middle, the *contact* | the boundary between the two gases, moving with them | only $\rho$ and the temperature |

Between the outer waves, pressure and velocity are the same on both sides of the contact. These two numbers, $`p^*`$ and $`u^*`$, are the key to the whole solution.

### Finding the Star State

Suppose we knew $`p^*`$. If it is higher than $p_L$, the left gas has been compressed by a shock, and the relations of [Shock Waves](../../fluid_mechanics/compressible_flow/shock_waves.md) give the velocity behind it. If it is lower, the gas has expanded isentropically. Written as the velocity change $f_K$ across the wave on side $K$ (L or R):

```math
f_K(p) =
\begin{cases}
(p - p_K)\sqrt{\dfrac{A_K}{p + B_K}} & p > p_K \text{ (shock)} \\[2ex]
\dfrac{2c_K}{\gamma - 1}\left[\left(\dfrac{p}{p_K}\right)^{(\gamma - 1)/(2\gamma)} - 1\right] & p \le p_K \text{ (fan)}
\end{cases}
```

with $A_K = 2/[(\gamma + 1)\rho_K]$ and $B_K = p_K(\gamma - 1)/(\gamma + 1)$. Both sides must arrive at the same velocity, which leads to one equation for one unknown:

```math
f_L(p^*) + f_R(p^*) + u_R - u_L = 0
```

The function rises steadily and curves downward, and Newton's method finds the root quickly. One precaution is needed. From a start above the root the first step can lead to a negative pressure, so the iterate has to be limited.

**Example: Sod's shock tube.** Dense gas at rest, $(\rho, u, p) = (1, 0, 1)$, meets thin gas at rest, $(0.125, 0, 0.1)$, with $\gamma = 1.4$. Start with the mean pressure:

```math
p = 0.55 \;\to\; 0.2455 \;\to\; 0.2984 \;\to\; 0.3031
```

So $`p^* = 0.3031`$ and $`u^* = 0.9275`$. This pressure is lower than $1$ and higher than $0.1$, so a fan runs to the left and a shock to the right. Starting from $p = 1$ instead, the first Newton step would give $-0.014$.

The densities on both sides of the contact are $0.426$ and $0.266$. The shock moves at $1.752$. If the two gases separate faster than $2(c_L + c_R)/(\gamma - 1)$, there is no solution with gas in the middle: a vacuum opens.

## How Much Can Be Left Out?

The exact solution costs a Newton iteration at every face, and most of what it computes is thrown away by the averaging. Approximate solvers keep only the essentials. Most need estimates for the fastest signals to the left and to the right. The simplest are those of Davis (1988):

$$
S_L = \min(u_L - c_L,\ u_R - c_R),
\qquad S_R = \max(u_L + c_L,\ u_R + c_R)
$$

### One Speed: Rusanov

$$
\mathbf{F} = \tfrac12(\mathbf{F}_L + \mathbf{F}_R) -
\tfrac12S(\mathbf{U}_R - \mathbf{U}_L),
\qquad S = \max(|S_L|, |S_R|)
$$

An average plus diffusion, with the fastest speed used for everything. It is simple, reliable, and works for any system of equations. Its weakness is that slow waves are smeared as if they were fast.

### Two Waves: HLL

Harten, Lax and van Leer (1983) put a single uniform state between the waves $S_L$ and $S_R$. Conservation fixes this state, and with it the flux:

$$
\mathbf{F} = \frac{S_R\mathbf{F}_L - S_L\mathbf{F}_R + S_LS_R(\mathbf{U}_R - \mathbf{U}_L)}{S_R - S_L}
\qquad (S_L < 0 < S_R)
$$

If both speeds have the same sign, the flow is supersonic across the face and the flux is that of the upstream side. A single state in the middle cannot hold the density jump of the contact, so contacts are smeared.

### Three Waves: HLLC

Toro, Spruce and Speares (1994) put the contact back (the C). Its speed follows from requiring equal pressure on both sides:

$$
S_* = \frac{p_R - p_L + \rho_Lu_L(S_L - u_L) - \rho_Ru_R(S_R - u_R)}{\rho_L(S_L - u_L) - \rho_R(S_R - u_R)}
$$

The jump conditions across $S_L$ and $S_R$ then give the states on both sides of the contact:

```math
\mathbf{U}_{*K} = \rho_K\frac{S_K - u_K}{S_K - S_*}
\begin{pmatrix}
1 \\ S_* \\ \dfrac{E_K}{\rho_K} + (S_* - u_K)\left(S_* + \dfrac{p_K}{\rho_K(S_K - u_K)}\right)
\end{pmatrix}
```

If the contact moves to the right, the face lies in the left star region and the flux is $`\mathbf{F}_L + S_L(\mathbf{U}_{*L} - \mathbf{U}_L)`$. Otherwise the same formula holds with $R$.

For Sod's diaphragm this is a short calculation. The sound speeds are $c_L = 1.1832$ and $c_R = 1.0583$, so $S_L = -1.1832$ and $S_R = 1.1832$.

```math
S_* = \frac{0.1 - 1}{-1.1832 - 0.125 \times 1.1832} = 0.676,
\qquad \rho_{*L} = \frac{-1.1832}{-1.1832 - 0.676} = 0.636
```

The mass flux is $-1.1832 \times (0.636 - 1) = 0.430$. The exact value is $0.395$.

### Linearized: Roe

Roe (1981) replaced the nonlinear equations at each face by linear ones with constant coefficients, chosen so cleverly that a single shock or contact is still reproduced exactly. The coefficients are evaluated at averages weighted with $\sqrt\rho$:

$$
\tilde u = \frac{\sqrt{\rho_L}u_L + \sqrt{\rho_R}u_R}{\sqrt{\rho_L} + \sqrt{\rho_R}},
\qquad \tilde
H = \frac{\sqrt{\rho_L}H_L + \sqrt{\rho_R}H_R}{\sqrt{\rho_L} + \sqrt{\rho_R}},
\qquad \tilde c^2 = (\gamma - 1)\left(\tilde H - \tfrac12\tilde u^2\right)
$$

where $H = (E + p)/\rho$. The jump $\mathbf{U}_R - \mathbf{U}_L$ is decomposed into the three waves $\tilde\alpha_k\tilde{\mathbf{K}}_k$ (the eigenvectors with their strengths), and each is upwinded with its own speed $\tilde\lambda_k$, which is $\tilde u - \tilde c$, $\tilde u$ or $\tilde u + \tilde c$:

$$
\mathbf{F} = \tfrac12(\mathbf{F}_L + \mathbf{F}_R) -
\tfrac12\sum_{k=1}^3\tilde\alpha_k|\tilde\lambda_k|\tilde{\mathbf{K}}_k
$$

A linear equation knows only jumps. It has no fans, and that can go badly wrong. For Burgers' equation the Roe speed is $\frac12(u_L + u_R)$. With $u_L = -1$ and $u_R = 1$ it is zero, both physical fluxes are $\frac12$, and nothing happens:

![An expansion computed with Godunov's flux and with Roe's flux](../../../scripts/algorithms/fvm_convection_diffusion_1d/fvm_expansion_burgers.png)

The exact solution opens into a fan, and Godunov's flux follows it. Roe's flux leaves the jump standing forever. Such an expansion shock balances all fluxes, yet it violates the second law of thermodynamics. The cure is an **entropy fix**. Harten (1983) replaces $|\lambda|$ by $(\lambda^2 + \delta^2)/(2\delta)$ where $|\lambda| < \delta$, which means that a little diffusion always remains. In a gas this matters where an expansion passes through the speed of sound.

A second weakness is that Roe's solver may produce negative densities when two gases rush apart. Solvers of the HLL family stay positive there, provided the wave speeds are estimated suitably (Einfeldt et al. 1991).

## Does the Choice Matter?

The mass flux at Sod's diaphragm already shows the ranking:

| Exact | Roe | HLLC | HLL | Rusanov |
| --: | --: | --: | --: | --: |
| $0.395$ | $0.391$ | $0.430$ | $0.518$ | $0.518$ |

HLL and Rusanov agree here because $S_L = -S_R$. The [comparison script](../../../scripts/algorithms/riemann_solver_comparison/) uses the five fluxes in the same first-order scheme on 100 cells.

![Sod's problem and a blast wave with five Riemann solvers](../../../scripts/algorithms/riemann_solver_comparison/riemann_solver_comparison.png)

In the fan (top, middle) all agree. At the contact (top right) they do not. The three solvers that know about the contact lie on top of each other, HLL is wider and Rusanov wider still. The lower row is a blast wave with a pressure ratio of $10^5$. The dense shell between contact and shock is less than five cells thick, and no first-order scheme reaches its density of $6$. The better ones come to $4.4$, Rusanov to $3.7$.

![Error in density against the number of cells](../../../scripts/algorithms/riemann_solver_comparison/riemann_solver_convergence.png)

The errors fall with slopes between $0.45$ and $0.66$, not with the slope $1$ one might expect of a first-order method. The contact is responsible. Nothing steepens it, so numerical diffusion widens it like $`\sqrt{t\,\Delta x}`$. A shock is different: it runs into itself from both sides and stays a few cells wide.

On 1600 cells Rusanov's error for Sod's problem is $4.2\times10^{-3}$, against $2.3$ to $2.6\times10^{-3}$ for the others. The gap between good and simple solvers is real, but it is smaller than the gain from the next step.

## Second Order: MUSCL

The largest error comes from the staircase, not from the solver. Van Leer (1979) replaced the constant state in each cell by a sloped line,

$$
\mathbf{U}_{i+1/2}^L = \mathbf{U}_i + \tfrac12\boldsymbol\Delta_i,
\qquad \mathbf{U}_{i+1/2}^R = \mathbf{U}_{i+1} - \tfrac12\boldsymbol\Delta_{i+1}
$$

and gave the values at the face to the Riemann solver. The slopes $\boldsymbol\Delta$ are limited exactly as in [Convection Schemes](convection_schemes.md), so that no new peaks arise. It is best to reconstruct $\rho$, $u$ and $p$, since that keeps the pressure positive more easily than reconstructing energies.

The time step must be second order as well. MUSCL–Hancock advances the face values by half a step before it calls the solver. The alternative is a two-stage Runge–Kutta scheme, see [Time Integration](../cfd/time_integration.md).

![Sod's shock tube with a first-order and a second-order scheme](../../../scripts/simulations/sod_shock_tube/sod_shock_tube.png)

On the same 200 cells, the first-order scheme spreads the contact over 15 cells and the second-order scheme over 5. The mean density error falls from $0.0115$ to $0.0031$. Look also at the internal energy in the last panel. The small overshoot at the contact shows that limiting each variable separately guarantees less for a system than for a single equation.

## In Practice

**The first steps.** At the start of a shock tube the gas is at rest, and $|u| + c$ is at most $1.18$. The signal behind the shock that is about to form travels at $2.19$. A time step computed from the initial state is too long by almost a factor of two. Codes start with a small Courant number, or a fixed one with a wide margin.

**More dimensions.** At each face the velocity is split into its normal and tangential parts. The normal part enters the one-dimensional Riemann problem, and the tangential part is carried along with the contact. The [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/) is computed this way, with HLLC and limited slopes.

**A known illness.** Strong shocks aligned with the grid can grow a bulge, the *carbuncle*, with exactly those solvers that resolve contacts well, Roe and HLLC. The diffusion of HLL suppresses it, and many codes switch to HLL at strong shocks.

**Slow flow.** At low Mach numbers the acoustic diffusion, proportional to $c$, swamps a flow moving at $u \ll c$. Below about Mach $0.1$ these methods need special corrections, or one turns to the incompressible methods of [Pressure–Velocity Coupling](pressure_velocity_coupling.md).

HLLC with limited linear reconstruction is a sound default. Rusanov is a good choice for a first version, for unusual equations of state, and within high-order methods, where the jumps at the faces are small.

## Related Scripts

- [Sod Shock Tube](../../../scripts/simulations/sod_shock_tube/): animates Sod's shock tube, the standard test of compressible-flow solvers, computed with a first-order Godunov scheme and a second-order MUSCL–Hancock scheme and compared with the exact Riemann solution at every frame.
- [Riemann Solver Comparison](../../../scripts/algorithms/riemann_solver_comparison/): compares five Riemann solvers inside the same first-order Godunov finite-volume scheme for the 1D Euler equations: the exact solver, Rusanov (local Lax–Friedrichs), HLL, HLLC and Roe with Harten's entropy fix.
- [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/): solves the 2D compressible Euler equations for a Mach 3 stream that meets a forward-facing step in a wind tunnel, the benchmark of Woodward and Colella (1984), and animates the shock pattern that forms.
- [TVD Limiters for Linear Advection](../../../scripts/algorithms/tvd_limiters_advection/): advects a Gaussian, a square wave and a triangle once around a periodic domain with first-order upwind, Lax–Wendroff and flux-limited TVD schemes, and shows the trade-off that Godunov's theorem forces on linear schemes.
- [1D Finite-Volume Convection–Diffusion](../../../scripts/algorithms/fvm_convection_diffusion_1d/): solves steady 1D convection–diffusion with the finite volume method using central, upwind, hybrid, power-law and QUICK face values, and compares each with the exponential exact solution.

## Exercises

**Exercise 1.** Give the Godunov flux of Burgers' equation for (a) $u_L = 1$, $u_R = -2$, (b) $u_L = 1$, $u_R = 3$ and (c) $u_L = -2$, $u_R = 1$.

<details>
<summary>Answer</summary>

(a) A shock with $s = -0.5$. The face is on its right side, where $u = -2$: flux $2$.

(b) A fan between the speeds $1$ and $3$. It lies entirely to the right of the face, which sees $u_L = 1$: flux $0.5$.

(c) A fan between $-2$ and $1$, which covers the face: $u = 0$ and flux $0$.

</details>

**Exercise 2.** For Sod's problem compute the head and the tail of the fan, the contact and the shock at $t = 0.2$. The diaphragm is at $x = 0.5$. The tail moves at $`u^* - c_{*L}`$ with $`c_{*L} = c_L(p^*/p_L)^{1/7}`$.

<details>
<summary>Answer</summary>

The head moves at $-c_L = -1.1832$ and is at $0.263$. With $`c_{*L} = 1.1832 \times 0.3031^{1/7} = 0.9977`$ the tail moves at $-0.0702$ and is at $0.486$. The contact moves at $0.9275$ and is at $0.685$, the shock at $1.7522$ and is at $0.850$.

</details>

**Exercise 3.** Compute the mass flux of the Rusanov and HLL solvers at Sod's diaphragm, and compare it with the exact $0.395$. What does the excess do to the solution?

<details>
<summary>Answer</summary>

Both gases are at rest, so the physical mass fluxes are zero. Rusanov gives $-\frac12 \times 1.1832 \times (0.125 - 1) = 0.518$. HLL gives $`(-1.1832)(1.1832)(-0.875)/2.3664 = 0.518`$. Both are 31% too high. The excess is diffusion of dense gas into thin gas.

</details>

**Exercise 4.** Compute the Roe averages for Sod's diaphragm. Is an entropy fix needed?

<details>
<summary>Answer</summary>

$H_L = (2.5 + 1)/1 = 3.5$ and $H_R = (0.25 + 0.1)/0.125 = 2.8$. With $\sqrt{\rho_R} = 0.3536$, $\tilde H = (3.5 + 0.3536 \times 2.8)/1.3536 = 3.317$. With $\tilde u = 0$, $\tilde c = \sqrt{0.4 \times 3.317} = 1.152$.

The wave speeds are $-1.152$, $0$ and $1.152$. The acoustic ones are far from zero and need no fix. The zero belongs to the contact. A resting contact is a legitimate solution, so nothing is to be repaired.

</details>

**Exercise 5.** Sod's problem runs on 200 cells of a tube of length $1$. The fastest signal is $2.19$. Which time step gives $C = 0.9$, and how many steps lead to $t = 0.2$? What would the Courant number be if the step were computed from the initial state?

<details>
<summary>Answer</summary>

$\Delta t = 0.9 \times 0.005/2.19 = 2.05\times10^{-3}$, and 98 steps. From the initial state, $\Delta t = 0.9 \times 0.005/1.1832 = 3.80\times10^{-3}$, for which the wave behind the shock has $C = 1.67$. The scheme would be unstable.

</details>

## References

- Godunov, S. K. "A difference method for numerical calculation of discontinuous solutions of the equations of hydrodynamics." *Matematicheskii Sbornik*, 47(89), 271–306, 1959.
- Sod, G. A. "A survey of several finite difference methods for systems of nonlinear hyperbolic conservation laws." *Journal of Computational Physics*, 27(1), 1–31, 1978.
- van Leer, B. "Towards the ultimate conservative difference scheme. V. A second-order sequel to Godunov's method." *Journal of Computational Physics*, 32(1), 101–136, 1979.
- Roe, P. L. "Approximate Riemann solvers, parameter vectors, and difference schemes." *Journal of Computational Physics*, 43(2), 357–372, 1981.
- Harten, A. "High resolution schemes for hyperbolic conservation laws." *Journal of Computational Physics*, 49(3), 357–393, 1983.
- Harten, A., Lax, P. D., and van Leer, B. "On upstream differencing and Godunov-type schemes for hyperbolic conservation laws." *SIAM Review*, 25(1), 35–61, 1983.
- Davis, S. F. "Simplified second-order Godunov-type methods." *SIAM Journal on Scientific and Statistical Computing*, 9(3), 445–473, 1988.
- Einfeldt, B., Munz, C. D., Roe, P. L., and Sjögreen, B. "On Godunov-type methods near low densities." *Journal of Computational Physics*, 92(2), 273–295, 1991.
- Toro, E. F., Spruce, M., and Speares, W. "Restoration of the contact surface in the HLL-Riemann solver." *Shock Waves*, 4(1), 25–34, 1994.
- Toro, E. F. *Riemann Solvers and Numerical Methods for Fluid Dynamics: A Practical Introduction*, 3rd ed. Springer, 2009.
- LeVeque, R. J. *Finite Volume Methods for Hyperbolic Problems*. Cambridge University Press, 2002.
