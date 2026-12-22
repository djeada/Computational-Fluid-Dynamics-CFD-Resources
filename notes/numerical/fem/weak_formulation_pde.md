# Weak Formulation of a Reaction–Diffusion Equation

The wall of a house is made of brick on the inside and insulation on the outside. The temperature in it is continuous, but at the joint its slope changes abruptly, because the heat passes through the insulation only with a much steeper gradient. Textbooks write heat conduction as $\nabla\cdot(\kappa\nabla u) = 0$. At the joint, $\nabla u$ jumps, and there the derivative in this equation does not exist. Is the temperature of an ordinary wall not a solution of the heat equation?

It is, if the equation is read properly. Physics never demanded a second derivative. It demanded that no heat gets lost. The *weak form* says just that, and it is the starting point of every finite element program.

[Finite Element Method](intro.md) introduced it in one dimension. This note derives it in general, for a quantity that diffuses, reacts and changes in time. It then answers three questions: which functions are allowed, when there is exactly one solution, and what can go wrong when time is discretized too.

## The Problem

Let $u(\mathbf{x}, t)$ be a temperature or a concentration in a region $\Omega$:

```math
\frac{\partial u}{\partial t} = \nabla\cdot(D\nabla u) - s\, u + f
```

$D > 0$ is the diffusivity, $s \ge 0$ a rate of decay and $f$ a source. On one part of the boundary, $\Gamma_D$, the value is given, $u = g$. On the rest, $\Gamma_N$, the inflow is given, $`D\,\partial u/\partial n = q`$, where $\mathbf{n}$ points outward. At $t = 0$ the field is $u_0$.

## The Derivation

Multiply by a test function $v(\mathbf{x})$ and integrate over $\Omega$. The diffusion term contains the unwanted second derivative. The product rule

```math
\nabla\cdot(vD\nabla u) = v\,\nabla\cdot(D\nabla u) + D\nabla u\cdot\nabla v
```

and the divergence theorem give

```math
\int_\Omega v\,\nabla\cdot(D\nabla u)\, dV = \int_\Gamma v\, D
\frac{\partial u}{\partial n}\, dA - \int_\Omega D\nabla u\cdot\nabla v\, dV
```

The boundary integral has two parts. On $\Gamma_D$ we know $u$ and need no equation, so we use only test functions with $v = 0$ there. On $\Gamma_N$ the flux is known to be $q$. What remains is the weak form: find $u$ with $u = g$ on $\Gamma_D$ such that, for all $v$ with $v = 0$ on $\Gamma_D$,

```math
\int_\Omega \frac{\partial u}{\partial t}\, v\, dV + a(u, v) = \ell(v)
```

```math
a(u, v) = \int_\Omega\left(D\nabla u\cdot\nabla v + s\, uv\right)dV,
\qquad \ell(v) = \int_\Omega fv\, dV + \int_{\Gamma_N}qv\, dA
```

What has been gained? In $a(u, v)$, only first derivatives appear, and equally many for $u$ and $v$. $D$ may jump. The given flux has found its place in $\ell$. An insulated wall, $q = 0$, needs no treatment whatsoever. Doing nothing means insulating.

If $u$ happens to be smooth, one can integrate by parts backwards and recovers the original equation. The weak form loses nothing. It only admits more.

### The Wall by Hand

Let the wall reach from $0$ to $1$ with the conductivity $\kappa = 1$ in the left half and $\kappa = 5$ in the right, $u(0) = 1$ and $u(1) = 0$. Take two linear elements that meet at the joint. An element of length $\frac12$ has the stiffness $\kappa/h = 2\kappa$, here $2$ and $10$. The equation of the middle node, with its hat function as $v$, is

```math
-2 \times 1 + (2 + 10)\, U_1 - 10 \times 0 = 0
\qquad\Longrightarrow
\qquad U_1 = \tfrac16
```

The flux is $1 \times (1 - \frac16)/\frac12 = \frac53$ on the left and $5 \times \frac16/\frac12 = \frac53$ on the right. They agree, as they must. Nobody told the method that there is a joint. The condition of equal flux came out of the weak form by itself.

![The temperature in a wall of two materials, and the error if the joint lies inside an element](../../../scripts/algorithms/fem_1d_poisson/fem_composite_wall.png)

The four-element solution (orange) also has a node at the joint and is exact. The red one has five elements, so the joint lies in the middle of one. A straight line cannot have a kink inside, and the error is $0.065$. It spreads to all nodes, and it falls only with first order, as the right panel shows. The practical rule: put mesh lines along material boundaries.

## Which Functions Are Allowed?

The integrals must be finite, so $u$ and its first derivatives must be square integrable:

$$
\int_\Omega\left(u^2 + |\nabla u|^2\right)dV < \infty
$$

The functions with this property form the *Sobolev space* $H^1(\Omega)$. The integral is the square of its norm $`\|u\|_{H^1}`$. We write $`\|u\|`$, without an index, for the root of $`\int u^2\,dV`$ alone.

Kinks are allowed. Are jumps? Replace a jump of height $1$ by a steep ramp of width $\varepsilon$. Its slope is $1/\varepsilon$, and

```math
\int u'^2\, dx = \frac{1}{\varepsilon^2} \times \varepsilon = \frac1\varepsilon
```

This grows without bound as the ramp gets steeper. A jump costs infinite energy and is excluded. This is why standard finite elements are continuous. The [discontinuous Galerkin method](../high_order/intro.md) breaks the rule and has to pay with extra terms at the faces.

Since a function in $H^1$ cannot jump at the boundary, it has definite values there, and conditions such as $u = g$ make sense.

## Is There Exactly One Solution?

Consider the steady problem with $g = 0$: find $u$ with $a(u, v) = \ell(v)$ for all $v$. The **Lax–Milgram lemma** guarantees one and only one solution if two conditions hold (and $\ell$ is bounded):

```math
|a(u, v)| \le M\,\| u\|_{H^1}\| v\|_{H^1}, \qquad a(v, v) \ge \alpha\,\| v\|_{H^1}^2 \quad \text{with } \alpha > 0
```

The first says that $a$ does not blow up. The second, *coercivity*, is the important one. It says that no function except zero is free of charge. If there were two solutions, their difference $w$ would satisfy $a(w, w) = 0$, hence $w = 0$.

For our equation, $`a(v, v) = \int(D|\nabla v|^2 + sv^2)\,dV`$, and there are three cases.

**With decay**, $s > 0$: $\alpha = \min(D, s)$. Every function pays through $sv^2$.

**Without decay, but with a given value somewhere.** A function that is zero on $\Gamma_D$ can only become large by having a gradient. The *Poincaré inequality* says so: $`\|v\| \le C_P\|\nabla v\|`$. On an interval of length $L$ with $v = 0$ at one end, $C_P = 2L/\pi$. This gives $\alpha = D/(1 + C_P^2)$.

**Without decay, with fluxes only.** The constant $v = 1$ costs nothing, $a(1, 1) = 0$, and coercivity fails. This is the box with insulated walls. Its temperature is determined only up to a constant. Moreover, with $v = 1$ the equation reads $0 = \ell(1)$: the sources and the boundary fluxes must add up to zero, or there is no steady state at all. A solver reports a singular matrix here. It is not a programming error but physics.

The same lemma holds for the finite element functions, which are a subset. With both constants one obtains *Céa's lemma*:

```math
\| u - u_h\|_{H^1} \le \frac M\alpha\,\min_{v_h}\| u - v_h\|_{H^1}
```

The computed solution is at most $M/\alpha$ times worse than the best one the mesh allows. For $D = 1$ and no decay this factor is harmless. For $D = 10^{-4}$ and $s = 1$ it is $10^4$, and the guarantee is worth little. Thin layers of width $\sqrt{D/s} = 0.01$ form at the walls, and unless the mesh resolves them the solution can oscillate.

## Space, Then Time

Insert $u_h = \sum_jU_j(t)\phi_j$ and take $v = \phi_i$. The result is a system of ordinary differential equations,

```math
M \frac{dU}{dt} + AU = F,
\qquad M_{ij} = \int\phi_i\phi_j\, dV,
\qquad A_{ij} = a(\phi_j, \phi_i)
```

New is the **mass matrix** $M$. For a linear element of length $h$,

```math
M^e = \frac h6\begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}
```

It is not diagonal: a change at one node is felt at its neighbours at once. This has no counterpart in finite differences, and it will cause a surprise.

For the time step, weight the old and the new level with $\theta$:

```math
(M + \theta\,\Delta t\, A)\, U^{n+1} = \left(M - (1 - \theta)\,\Delta t\, A\right)U^n +
\Delta t\, F
```

$\theta = 0$ is forward Euler, $\theta = 1$ backward Euler, $\theta = \frac12$ Crank–Nicolson, the only one of second order. Look at a single spatial pattern that decays with the rate $\lambda$. Each step multiplies it by

$$
G = \frac{1 - (1 - \theta)\lambda\Delta t}{1 + \theta\lambda\Delta t}
$$

For $\theta \ge \frac12$, $|G| \le 1$ for every step size. For forward Euler, $\Delta t \le 2/\lambda_{\max}$. The fastest pattern is the sawtooth $+1, -1, +1, \dots$. The stiffness rows $\frac Dh(-1, 2, -1)$ multiply it by $4D/h$ and the mass rows $\frac h6(1, 4, 1)$ by $h/3$, so $\lambda_{\max} = 12D/h^2$ and

$$
\Delta t \le \frac{h^2}{6D}
$$

This is three times smaller than the finite difference limit $h^2/(2D)$.

### Two Ways to Get It Wrong

![Ringing with a large time step, and an undershoot with a tiny one](../../../scripts/algorithms/fem_1d_poisson/fem_heat_steps.png)

**Steps too large.** On the left, a rod that was hot in one half and cold in the other is computed with $\Delta t = 10h^2/D$, sixty times the explicit limit. Both schemes are stable, but Crank–Nicolson leaves a zigzag in the middle. For the sawtooth, $\lambda\Delta t = 120$ and $G = (1 - 60)/(1 + 60) = -0.97$. It hardly decays and changes its sign at every step. Backward Euler has $G = 1/121$ and wipes it out. A common remedy is to begin with a few backward Euler steps and then switch.

**Steps too small.** On the right, a cold wall is heated on its left face to $u = 1$. After a single, very short step of $\Delta t = 0.01h^2/D$ one expects nothing to have happened at the next node. Instead the temperature there is $-0.24$, colder than anything in the problem. The mass matrix is to blame. If the first node jumps to $1$, the rows $(1, 4, 1)$ demand that the neighbours compensate. The matrix $M + \Delta t A$ has off-diagonal entries $h/6 - \Delta tD/h$, and only when these are not positive is an undershoot impossible for backward Euler:

$$
\Delta t \ge \frac{h^2}{6D}
$$

So a finer time step makes things worse. The cure is a finer mesh, or **mass lumping**: replace $M$ by a diagonal matrix with the row sums $h$. The orange curve shows the result. For linear elements the order of accuracy is unchanged, and explicit steps no longer require the solution of a system. On linear elements in one dimension one is then back at the finite difference scheme.

### Energy

One property carries over from the exact equation. Without sources and with $u = 0$ or no flux on the boundary, set $v = u$ in the weak form:

```math
\frac12 \frac{d}{dt}\| u\|^2 = -a(u, u) \le 0
```

The norm can only decrease. Backward Euler inherits this for every step size, by the same choice of test function (Exercise 4). Proofs of this kind, choosing $v$ cleverly instead of analyzing waves, are the great advantage of the weak form. They need no regular mesh and no constant coefficients.

## Related Scripts

- [1D Poisson Equation With Finite Elements](../../../scripts/algorithms/fem_1d_poisson/): solves the 1D Poisson equation $-u'' = f$ on $(0, 1)$ with homogeneous Dirichlet conditions by the Galerkin finite element method with linear (P1) and quadratic (P2) Lagrange elements, and confirms the a priori error estimates: the $L^2$ error falls as $h^{p+1}$ and the $H^1$ error as $h^p$.
- [1D Heat and Wave Equation Simulations](../../../scripts/simulations/1d_heat_and_wave_equations/): solves the 1D heat equation with the implicit Crank–Nicolson scheme and the 1D wave equation with the explicit leapfrog scheme, animating both from the same initial Gaussian pulse.
- [Gray-Scott Reaction-Diffusion Simulation](../../../scripts/simulations/gray_scott_reaction_diffusion/): simulates the Gray-Scott reaction-diffusion system, in which two chemicals that react and diffuse on a periodic square turn a small seeded square into self-replicating spots or branching coral, and animates the concentration of one of them with Matplotlib.

## Exercises

**Exercise 1.** At a wall that loses heat to the air, $`D\,\partial u/\partial n = \beta(u_\infty - u)`$. Where do the two terms go in the weak form? What does the condition do to coercivity?

<details>
<summary>Answer</summary>

The boundary integral becomes $`\int_{\Gamma_N}\beta(u_\infty - u)v\,dA`$. The part with $u_\infty$ is known and goes to $\ell(v)$. The part with $u$ goes to the left, $`a(u, v)`$ gains $`\int_{\Gamma_N}\beta uv\,dA`$. Now the constant costs something, $a(1, 1) = \beta \times \text{area} > 0$, and the steady problem has exactly one solution, even without decay and without a given value.

</details>

**Exercise 2.** A wall consists of $20\ \text{cm}$ of brick ($\kappa = 0.8\ \text{W/(m K)}$) and $10\ \text{cm}$ of insulation ($0.04$). It is $20$ °C inside and $-10$ °C outside. Find the temperature at the joint with two linear elements, and the heat flux.

<details>
<summary>Answer</summary>

The stiffnesses are $0.8/0.2 = 4$ and $`0.04/0.1 = 0.4\ \text{W/(m}^2\text{K)}`$. The equation of the middle node is $`4.4\,U_1 = 4 \times 20 + 0.4 \times (-10) = 76`$, so $U_1 = 17.3$ °C. The flux is $`4 \times (20 - 17.27) = 10.9\ \text{W/m}^2`$. Nearly the whole temperature drop occurs in the insulation.

</details>

**Exercise 3.** Take a single linear element on $[0, 1]$ with $D = 1$, $s = 0$, insulated ends and $U^0 = (1, 0)$. Do one backward Euler step with $\Delta t = 0.1$ and check that $`\int u\,dx`$ is conserved.

<details>
<summary>Answer</summary>

$(M + 0.1K)U^1 = MU^0$ reads

```math
\tfrac{13}{30}U_1 + \tfrac{1}{15}U_2 = \tfrac13,
\qquad
\tfrac{1}{15}U_1 + \tfrac{13}{30}U_2 = \tfrac16
```

The sum of the equations gives $U_1 + U_2 = 1$ and the difference $U_1 - U_2 = \frac{5}{11}$, so $U^1 = (0.727, 0.273)$. The integral $\frac12(U_1 + U_2)$ remains $0.5$. In general it is conserved because the columns of $K$ add up to zero, which reflects $a(u, 1) = 0$.

</details>

**Exercise 4.** Show that backward Euler never increases $`\|u\|`$ if $f = 0$ and $q = 0$.

<details>
<summary>Answer</summary>

Take $v = u^{n+1}$ in $`\int(u^{n+1} - u^n)v\,dV + \Delta t\,a(u^{n+1}, v) = 0`$. Since $a \ge 0$,

```math
\|u^{n+1}\|^2 \le \int u^nu^{n+1}\,dV \le \|u^n\|\,\|u^{n+1}\|
```

by the Cauchy–Schwarz inequality. Divide by $`\|u^{n+1}\|`$.

</details>

**Exercise 5.** A steel plate ($D = 1.2\times10^{-5}\ \text{m}^2/\text{s}$) is computed with elements of $5\ \text{mm}$. Between which time steps does forward Euler with a consistent mass matrix work, and from which step on is backward Euler free of undershoots? What does lumping change?

<details>
<summary>Answer</summary>

$`h^2/(6D) = 25\times10^{-6}/(7.2\times10^{-5}) = 0.35\ \text{s}`$. Forward Euler needs $\Delta t \le 0.35\ \text{s}$, and backward Euler is free of undershoots for $\Delta t \ge 0.35\ \text{s}$. With lumping, forward Euler is stable up to $`h^2/(2D) = 1.04\ \text{s}`$, and backward Euler has no undershoot at any step.

</details>

## References

- S. C. Brenner and L. R. Scott, *The Mathematical Theory of Finite Element Methods*, 3rd ed., Springer, 2008.
- L. C. Evans, *Partial Differential Equations*, 2nd ed., American Mathematical Society, 2010.
- M. G. Larson and F. Bengzon, *The Finite Element Method: Theory, Implementation, and Applications*, Springer, 2013.
- V. Thomée, *Galerkin Finite Element Methods for Parabolic Problems*, 2nd ed., Springer, 2006.
- A. Quarteroni and A. Valli, *Numerical Approximation of Partial Differential Equations*, Springer, 1994.
- T. J. R. Hughes, *The Finite Element Method: Linear Static and Dynamic Finite Element Analysis*, Dover, 2000.
