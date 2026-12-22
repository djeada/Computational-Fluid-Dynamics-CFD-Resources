# Parametrized Variational Problems

How does the temperature of a wall change when one layer of insulation is replaced by a better one? How does it change for *every* insulation material between glass wool and brick? The second question asks for a whole family of solutions, one for each value of a parameter. A [reduced-order model](rom.md) is a cheap way to evaluate such a family.

Before building one we need to know that the family is well behaved: that each member exists, that none of them is unreasonably sensitive to the data, and that the parameter enters in a way that can be separated from the mesh. All three can be read off from the weak form of the equation. This note shows how, first for a wall with two unknowns, then for the two problems that the reduced basis notes use throughout.

## A Wall with Two Layers

Heat enters the left side of a wall of thickness 1 and conductivity $k(x)$ at a unit rate. The right side is held at $u = 0$. The left half has the conductivity 1 and the right half the conductivity $\mu$, which we want to vary:

```math
-(k u')' = 0, \qquad -k u'(0) = 1, \qquad u(1) = 0, \qquad k = \begin{cases} 1 & x < 1/2 \\ \mu & x > 1/2 \end{cases}
```

To get the weak form, multiply by a test function $v$ with $v(1) = 0$ and integrate by parts. The derivative is shared between $u$ and $v$, and the heat flux at the left side appears by itself:

```math
\underbrace{\int_0^{1/2} u'v'\,dx + \mu\int_{1/2}^{1} u'v'\,dx}_{a(u, v; \mu)} = \underbrace{v(0)}_{f(v)}
```

The solution is linear in each layer, so it is fixed by two numbers, $u_0$ at the heated side and $u_1$ at the interface. Each layer contributes (difference of $u$) times (difference of $v$) divided by its thickness $1/2$:

```math
\left[\begin{pmatrix} 2 & -2 \\ -2 & 2 \end{pmatrix} + \mu\begin{pmatrix} 0 & 0 \\ 0 & 2 \end{pmatrix}\right]\begin{pmatrix} u_0 \\ u_1 \end{pmatrix} = \begin{pmatrix} 1 \\ 0 \end{pmatrix} \quad \Longrightarrow \quad u_1 = \frac{1}{2\mu}, \qquad u_0 = \frac{1}{2} + \frac{1}{2\mu}
```

This agrees with adding thermal resistances, $\frac{1/2}{1} + \frac{1/2}{\mu}$. For $\mu = 1$ the heated side is at 1. With a layer that conducts ten times worse, $\mu = 0.1$, it is at 5.5.

Two features of this little problem carry over to large ones. The matrix is a sum of fixed matrices with the parameter as a factor. And the solution grows without bound as $\mu \to 0$, so any general statement must say how the answer depends on the worst-conducting part.

## The General Form

A parametrized variational problem reads: for given $\mu$ in a parameter set $\mathcal{P}$, find $u(\mu) \in V$ with

```math
a(u(\mu), v; \mu) = f(v; \mu) \quad \text{for all } v \in V, \qquad \text{and evaluate an output } s(\mu) = \ell(u(\mu); \mu)
```

Here $V$ is the space of admissible functions, $a$ is linear in both $u$ and $v$, and $f$ and $\ell$ are linear. The output is what the engineer wants, such as a mean temperature or a force. If $a$ is symmetric and $\ell = f$, the output is called compliant, and its error is much smaller than that of the solution ([Reduced Basis Approximation](reduced_basis_approximation.md#an-output-is-more-accurate-than-its-field)). In the wall, $f(v) = v(0)$, so the temperature of the heated side is a compliant output.

For heat conduction $V$ holds the functions that vanish where the temperature is prescribed and whose slope is square-integrable. The natural size of such a function is the size of its slope:

```math
\lVert v \rVert_V^2 = \int_\Omega \lvert \nabla v \rvert^2\,d\mathbf{x}
```

This is a proper norm because a function that is zero on part of the boundary cannot be large without having a slope, which is the content of the Poincaré inequality $`\lVert v \rVert_{L^2} \le C_P\lVert \nabla v \rVert_{L^2}`$. On the unit interval with $v = 0$ at both ends, $C_P = 1/\pi$. If the prescribed temperature is some $g$ instead of zero, pick any function $R_g$ that equals $g$ there and solve for $u - R_g$. The background is in [Weak Formulation of PDEs](../fem/weak_formulation_pde.md).

## Two Constants That Decide Everything

Is there always a solution, and how large can it be? Two numbers answer this. The coercivity constant $\alpha$ is the least energy a function of unit size can have, and the continuity constant $\gamma$ is the largest value the form can take:

```math
\alpha(\mu) = \inf_{v \ne 0}\frac{a(v, v; \mu)}{\lVert v \rVert_V^2}, \qquad \gamma(\mu) = \sup_{u, v \ne 0}\frac{a(u, v; \mu)}{\lVert u \rVert_V\lVert v \rVert_V}
```

If $\alpha > 0$ and $\gamma < \infty$, the Lax–Milgram lemma guarantees exactly one solution. The bound on its size takes one line. Test the equation with $v = u$:

```math
\alpha\lVert u \rVert_V^2 \le a(u, u; \mu) = f(u; \mu) \le \lVert f \rVert_{V'}\lVert u \rVert_V \quad \Longrightarrow \quad \lVert u(\mu) \rVert_V \le \frac{\lVert f \rVert_{V'}}{\alpha(\mu)}
```

where $`\lVert f \rVert_{V'} = \sup_v f(v)/\lVert v \rVert_V`$ measures the load. In words: a problem with little resistance against some pattern responds strongly to a load of that shape.

Try it on the wall. There $a(v, v; \mu)$ is $\int v'^2$ with the weight 1 on the left and $\mu$ on the right, so it lies between $\min(1, \mu)$ and $\max(1, \mu)$ times $\lVert v \rVert_V^2$. The load has the norm 1. The size of the solution follows from its slopes, 1 on the left and $1/\mu$ on the right: $`\lVert u \rVert_V^2 = \frac{1}{2}(1 + 1/\mu^2)`$.

| $\mu$ | $\alpha$ | $\gamma$ | Bound $1/\alpha$ | True $\lVert u \rVert_V$ |
| --- | --- | --- | --- | --- |
| 0.1 | 0.1 | 1 | 10 | 7.11 |
| 1 | 1 | 1 | 1 | 1 |
| 10 | 1 | 10 | 1 | 0.711 |

The bound is never violated and never far off. The ratio $\gamma/\alpha$ is 10 in the first and last rows. It acts as the condition number of the problem and reappears twice: it limits how far a finite element or reduced solution can be from the best one ([Truth Discretization](discretization_techniques.md#how-far-from-the-best)), and how pessimistic an error bound can be.

Not every flow problem is coercive. Stokes flow couples velocity and pressure, and no energy controls the pressure. The Helmholtz equation has a form that changes sign. For these, $\alpha$ is replaced by the inf-sup constant (Babuška 1971)

```math
\beta(\mu) = \inf_{u \ne 0}\ \sup_{v \ne 0}\frac{a(u, v; \mu)}{\lVert u \rVert_V\lVert v \rVert_V} > 0
```

It asks that every $u$ be noticed by at least one $v$, not necessarily by itself. The size bound holds with $\beta$ in place of $\alpha$. There is one important difference. If the whole space has $\alpha > 0$, every smaller space inherits it, since an infimum over fewer functions can only be larger. For $\beta$ this fails, because the $v$ that noticed a given $u$ may be missing from the smaller space. This is why reduced models of the Navier–Stokes equations need special care with the pressure ([POD-Galerkin Projection](pod_galerkin_projection.md#the-pressure)).

## Separating the Parameter from the Mesh

In the wall the matrix was $A(\mu) = A_1 + \mu A_2$. In general the dependence is called affine if

```math
a(u, v; \mu) = \sum_{q=1}^{Q_a}\theta_q(\mu)\,a_q(u, v), \qquad f(v; \mu) = \sum_{q=1}^{Q_f}\theta_q^f(\mu)\,f_q(v)
```

with ordinary functions $\theta_q$ of the parameter and forms $a_q$, $f_q$ that do not contain it. This is what makes a reduced model fast. The $a_q$ can be evaluated on the mesh once and projected to small matrices. A new $\mu$ then costs $Q_aN^2$ operations for the assembly, with no mesh in sight. Without the separation every query starts with a loop over all cells.

Piecewise constant materials are affine, with one term per region. So are simple changes of geometry after mapping to a fixed domain: stretching an interval turns the length into two factors, $1/\mu$ and $\mu$ (Exercise 3). A conductivity such as $e^{-\mu\lvert \mathbf{x} \rvert^2}$ is not affine. It can be replaced by a sum $\sum_q\theta_q(\mu)k_q(\mathbf{x})$ with a controlled error using empirical interpolation; the [DEIM example](rom.md#nonlinear-terms) needs 4 terms for 2% and 8 for about $10^{-5}$.

## The Thermal Block

The two-dimensional version of the wall is the standard test problem of the reduced basis literature. A unit square is divided into $2 \times 2$ blocks. The first has the conductivity 1 and the other three the conductivities $\mu_1, \mu_2, \mu_3$, each between 0.1 and 10. Heat enters through the bottom, the top is at zero, the sides are insulated:

```math
a(u, v; \mu) = \int_{\Omega_0}\nabla u \cdot \nabla v\,d\mathbf{x} + \sum_{q=1}^{3}\mu_q\int_{\Omega_q}\nabla u \cdot \nabla v\,d\mathbf{x}, \qquad f(v) = \int_{\text{bottom}} v\,ds
```

![Temperature in a thermal block, and the error of reduced models of growing size](../../../scripts/algorithms/reduced_basis_thermal_block/reduced_basis_thermal_block.png)

The left panel shows one member of the family, with a badly conducting block ($k = 0.2$) at the top left. The isotherms crowd together inside it, and most of the heat takes the way around through the right column. The mean temperature of the heated edge is 1.08 here. With all conductivities equal to 1 it is 1, as for a uniform wall. With the three variable blocks at 0.1 it is 7.07, and with all three at 10 it is 0.24. (The right panel belongs to [Reduced Basis Approximation](reduced_basis_approximation.md).)

As in the wall, the constants are free: $\alpha(\mu) \ge \min(1, \mu_1, \mu_2, \mu_3)$ and $\gamma(\mu) \le \max(1, \mu_1, \mu_2, \mu_3)$. Over the whole parameter range the ratio is at most 100. The problem is never badly behaved, and since conduction smooths everything, the solutions change gently with the parameters.

## When the Parameter Ruins the Problem

The second standard problem has a parameter that makes it difficult. A substance is carried by a unit velocity and spreads with a diffusivity $\mu$:

```math
-\mu u'' + u' = 1 \ \text{ on } (0, 1), \qquad u(0) = u(1) = 0, \qquad a(u, v; \mu) = \mu\int_0^1 u'v'\,dx + \int_0^1 u'v\,dx
```

The form is affine with two terms. It is not symmetric, because the flow has a direction. The Péclet number is $1/\mu$. The [Parametrized Advection–Diffusion](../../../scripts/algorithms/parametrized_advection_diffusion/) script solves it for $\mu$ from 1 to 0.01.

![Solutions for three diffusivities, and the ratio of the constants against the diffusivity](../../../scripts/algorithms/parametrized_advection_diffusion/advection_diffusion_family.png)

On the left, the solution for $\mu = 1$ is a gentle arch. As $\mu$ falls it turns into a straight ramp that drops to zero in a layer of thickness $\mu$ at the outlet.

The constants follow the trend. The advective term contributes nothing to $a(v, v)$, since $`\int v'v\,dx = \frac{1}{2}[v^2]_0^1 = 0`$. So $\alpha = \mu$: advection does not help against any load. It does add to $\gamma$. With the Poincaré inequality $\gamma \le \mu + 1/\pi$, and a sharper calculation (Exercise 4) gives the exact value,

```math
\gamma(\mu) = \sqrt{\mu^2 + \frac{1}{4\pi^2}}, \qquad \frac{\gamma}{\alpha} = \sqrt{1 + \frac{1}{(2\pi\mu)^2}}
```

| $\mu$ | $\gamma/\alpha$, exact | Simple bound $1 + 1/(\pi\mu)$ | $\lVert u' \rVert$ | Lax–Milgram bound |
| --- | --- | --- | --- | --- |
| 1 | 1.01 | 1.32 | 0.286 | 0.289 |
| 0.1 | 1.88 | 4.18 | 2.00 | 2.89 |
| 0.01 | 15.9 | 32.8 | 7.00 | 28.9 |

At $\mu = 1$ theory and solution agree closely. At $\mu = 0.01$ the solution exists and is perfectly tame, but every general guarantee is weaker by more than a factor of ten. This is not only a weakness of the proof. A coarse mesh really fails here, as [Truth Discretization](discretization_techniques.md) shows, and a problem at the Péclet numbers of ordinary air flow, $10^5$ and more, needs methods that are stabilized for it. If the layer also moved with the parameter, the solutions would be hard to compress as well ([n-width](rom.md#how-small-can-the-basis-be)).

## Other Problems in the Same Frame

| Problem | What replaces $a$ | Behavior | Typical parameters |
| --- | --- | --- | --- |
| Linear elasticity | strain energy | coercive (Korn's inequality), symmetric | stiffness of each part, thickness |
| Stokes flow | viscous term plus pressure coupling | inf-sup | viscosity, inflow, shape |
| Unsteady conduction | $(\partial_t u, v) + a(u, v; \mu)$ | coercive at each time | conductivity, heat transfer coefficient |
| Helmholtz equation | $\int \nabla u \cdot \nabla v - \kappa^2 uv$ | inf-sup, lost at resonances | wavenumber $\kappa$ |

## Related Scripts

- [Parametrized Advection–Diffusion](../../../scripts/algorithms/parametrized_advection_diffusion/): solves a 1D advection–diffusion problem for a range of diffusivities with linear finite elements and shows how the stability constants, the oscillations of a coarse mesh and the mesh error limit a reduced basis model.
- [Certified Reduced Basis Method for a Thermal Block](../../../scripts/algorithms/reduced_basis_thermal_block/): builds a certified reduced basis model of steady heat conduction in a 2D thermal block with three parametrized conductivities, using a weak greedy algorithm driven by the residual-based error bound $`\lVert r(\mu) \rVert_{X'}/\alpha_{\mathrm{LB}}(\mu)`$.

## Exercises

**Exercise 1.** On $\Omega = (0, 1)$ take $`f(v) = \int_0^1 v \, dx`$. Use the Poincaré inequality $`\lVert v \rVert_{L^2} \le \lVert v' \rVert_{L^2}/\pi`$ on $H^1_0(0, 1)$ to show that $`\lVert f \rVert_{V'} \le 1/\pi`$. Evaluate the Lax–Milgram stability bound for $`a(u, v; \mu) = \mu\int_0^1 u'v' \, dx`$ at $\mu = 0.1$, and compare it with the exact solution of $-\mu u'' = 1$, $u = x(1-x)/(2\mu)$.

<details>
<summary>Answer</summary>

$`\lvert f(v) \rvert \le \lVert 1 \rVert_{L^2}\lVert v \rVert_{L^2} \le \lVert v' \rVert_{L^2}/\pi`$, so $`\lVert f \rVert_{V'} \le 1/\pi \approx 0.318`$.

The bound is $`\lVert u \rVert_V \le (1/\pi)/0.1 = 3.18`$. Exactly, $u' = (1 - 2x)/(2\mu)$ and $\int_0^1 (1 - 2x)^2 dx = 1/3$, so $`\lVert u' \rVert_{L^2} = 1/(2\sqrt{3}\,\mu) \approx 2.89`$, below the bound and fairly close to it.

</details>

**Exercise 2.** For the symmetric reaction–diffusion form $`a(u, v) = \int_0^1 u'v' \, dx + \sigma\int_0^1 uv \, dx`$ with $\sigma = 10$ on $H_0^1(0, 1)$, show that $`\lVert v \rVert_V \le \lVert v \rVert_a \le \sqrt{1 + \sigma/\pi^2}\,\lVert v \rVert_V`$ and evaluate the constant. Show that $v = \sin(\pi x)$ attains the upper bound.

<details>
<summary>Answer</summary>

$`\lVert v \rVert_a^2 = \lVert v' \rVert^2 + \sigma\lVert v \rVert^2 \ge \lVert v' \rVert^2 = \lVert v \rVert_V^2`$. By Poincaré, $`\sigma\lVert v \rVert^2 \le (\sigma/\pi^2)\lVert v' \rVert^2`$, so $`\lVert v \rVert_a^2 \le (1 + \sigma/\pi^2)\lVert v \rVert_V^2`$. The constant is $\sqrt{1 + 10/\pi^2} = \sqrt{2.0132} \approx 1.419$.

For $v = \sin(\pi x)$: $`\lVert v' \rVert^2 = \pi^2/2`$ and $`\lVert v \rVert^2 = 1/2`$, so $`\lVert v \rVert_a^2/\lVert v \rVert_V^2 = (\pi^2/2 + 5)/(\pi^2/2) = 1 + 10/\pi^2`$. The bound is attained because $\sin(\pi x)$ is the extremal function of the Poincaré inequality.

</details>

**Exercise 3.** The problem $-u'' = 1$ on $(0, \mu)$, $u(0) = u(\mu) = 0$, has a parameter-dependent domain. Map it to the reference interval $(0, 1)$ with $x = \mu\hat{x}$, write the weak form for $\hat{u}(\hat{x}) = u(\mu\hat{x})$, and identify its affine decomposition. Check the result against the exact solution.

<details>
<summary>Answer</summary>

With $`dx = \mu\,d\hat{x}`$ and $d/dx = \mu^{-1}d/d\hat{x}$,

```math
\int_0^\mu u'v' \, dx = \frac{1}{\mu}\int_0^1 \hat{u}'\hat{v}' \, d\hat{x},
\qquad
\int_0^\mu v \, dx = \mu\int_0^1 \hat{v} \, d\hat{x}
```

so $`a(\hat{u}, \hat{v}; \mu) = \theta^a(\mu)\,a_1(\hat{u}, \hat{v})`$ with $\theta^a = 1/\mu$, and $`f(\hat{v}; \mu) = \theta^f(\mu)\,f_1(\hat{v})`$ with $\theta^f = \mu$, on the fixed space $H^1_0(0, 1)$. The reference problem $-\hat{u}''/\mu = \mu$ gives $\hat{u} = \mu^2\hat{x}(1 - \hat{x})/2$, and the exact solution $u = x(\mu - x)/2$ at $x = \mu\hat{x}$ is the same function. All solutions are multiples of one function, so a reduced basis with one vector is exact for every $\mu$.

</details>

**Exercise 4.** Derive the exact continuity constant of the advection–diffusion form. Hint: for fixed $u$, integrate the advective term by parts, and find the $v$ that maximizes $a(u, v)/\lVert v' \rVert$.

<details>
<summary>Answer</summary>

Since $v$ vanishes at both ends, $`\int u'v\,dx = -\int uv'\,dx`$, and a constant can be added to $u$ because $`\int v'\,dx = 0`$:

```math
a(u, v) = \int_0^1 (\mu u' - (u - \bar{u}))\,v'\,dx, \qquad \bar{u} = \int_0^1 u\,dx
```

The function in brackets has mean zero, so it is itself the derivative of an admissible $v$. By Cauchy–Schwarz that $v$ is the best one, and the maximum is $\lVert \mu u' - (u - \bar{u}) \rVert$. The mixed term $`\int u'(u - \bar{u})\,dx`$ vanishes, so

```math
\gamma^2 = \mu^2 + \sup_u\frac{\lVert u - \bar{u} \rVert^2}{\lVert u' \rVert^2} = \mu^2 + \frac{1}{4\pi^2}
```

The last supremum is attained by $u = \sin 2\pi x$, the smoothest function that is zero at both ends and has zero mean.

</details>

**Exercise 5.** In the two-layer wall, let the parameter be the position $d$ of the interface instead of the conductivity (conductivities 1 on the left and $k$ on the right). Is $a$ affine in $d$ as written? How can it be made so?

<details>
<summary>Answer</summary>

As written, $`\int_0^d u'v'\,dx + k\int_d^1 u'v'\,dx`$ is not affine: $d$ sits in the limits of the integrals. Map each layer to a fixed one, $x = 2d\hat{x}$ for $\hat{x} < 1/2$ and $x = 1 - 2(1 - d)(1 - \hat{x})$ for $\hat{x} > 1/2$. Each derivative brings a factor $1/(2d)$ or $1/(2(1-d))$ and the length element the inverse, so

```math
a = \frac{1}{2d}\int_0^{1/2}\hat{u}'\hat{v}'\,d\hat{x} + \frac{k}{2(1 - d)}\int_{1/2}^{1}\hat{u}'\hat{v}'\,d\hat{x}
```

This has two terms with $\theta_1 = 1/(2d)$ and $\theta_2 = k/(2(1-d))$. The heated side is at $u_0 = d + (1 - d)/k$, the sum of the resistances.

</details>

## References

- L. C. Evans, *Partial Differential Equations*, 2nd ed., American Mathematical Society, 2010.
- S. C. Brenner and L. R. Scott, *The Mathematical Theory of Finite Element Methods*, 3rd ed., Springer, 2008.
- A. Ern and J.-L. Guermond, *Theory and Practice of Finite Elements*, Applied Mathematical Sciences 159, Springer, 2004.
- I. Babuška, "Error-bounds for finite element method", *Numerische Mathematik* 16, 322–333, 1971.
- A. Quarteroni, A. Manzoni and F. Negri, *Reduced Basis Methods for Partial Differential Equations: An Introduction*, Springer, 2016.
- J. S. Hesthaven, G. Rozza and B. Stamm, *Certified Reduced Basis Methods for Parametrized Partial Differential Equations*, SpringerBriefs in Mathematics, Springer, 2016.
- G. Rozza, D. B. P. Huynh and A. T. Patera, "Reduced basis approximation and a posteriori error estimation for affinely parametrized elliptic coercive partial differential equations", *Archives of Computational Methods in Engineering* 15(3), 229–275, 2008.
