# POD-Galerkin Projection

[POD](../pod/pod_intro.md) shows that the periodic wake of a cylinder is described by a handful of modes. That is a statement about data already recorded. It does not say what the flow will do next. To predict, we need equations of motion for the amplitudes, and we already own the right ones: the Navier–Stokes equations. Inserting the modes into them turns a partial differential equation with thousands or millions of unknowns into a few ordinary differential equations.

The step looks mechanical, and the algebra is. The difficulties come afterwards. The modes we left out did something in the real flow, mainly draining energy, and nobody does it in the model. And the modes we kept know only the motions they have seen. This note derives the equations on an example of two modes, follows both difficulties with numbers, and ends with a model of three modes that captures how vortex shedding begins.

## Two Sine Waves

The Burgers equation $u_t + uu_x = \nu u_{xx}$ has the two ingredients that matter, a quadratic convective term and viscosity. Take $0 < x < \pi$ with $u = 0$ at both ends, and allow only two shapes:

```math
u(x, t) = a_1(t)\sin x + a_2(t)\sin 2x
```

The viscous term is easy, since $(\sin kx)_{xx} = -k^2\sin kx$. For the convective term multiply out and use product formulas. For example, $a_1\sin x \cdot a_1\cos x = \frac{1}{2}a_1^2\sin 2x$. In total,

```math
uu_x = -\tfrac{1}{2}a_1a_2\sin x + \tfrac{1}{2}a_1^2\sin 2x + \tfrac{3}{2}a_1a_2\sin 3x + a_2^2\sin 4x
```

Two waves have produced four. Galerkin projection takes the inner product of the equation with each of our two shapes. The parts along $\sin 3x$ and $\sin 4x$ are perpendicular to both and vanish from the model:

```math
\dot{a}_1 = -\nu a_1 + \tfrac{1}{2}a_1a_2, \qquad \dot{a}_2 = -4\nu a_2 - \tfrac{1}{2}a_1^2
```

Start from $a_1 = 1$, $a_2 = 0$. At once $\dot{a}_2 = -\frac{1}{2}$, so a negative $\sin 2x$ appears. Added to $\sin x$ it moves the crest to the right and steepens the front, as convection should.

What does convection do to the energy $E = \frac{1}{2}(a_1^2 + a_2^2)$? Multiply the equations by $a_1$ and $a_2$ and add:

```math
\dot{E} = \tfrac{1}{2}a_1^2a_2 - \tfrac{1}{2}a_1^2a_2 - \nu a_1^2 - 4\nu a_2^2 = -\nu(a_1^2 + 4a_2^2)
```

The convective terms cancel. They move energy between the waves and neither create nor destroy it, just as in the full equation. Only viscosity removes it, and it removes it faster from shorter waves.

## Energy with Nowhere to Go

This is where the missing waves matter. In the full equation energy passes from wave to wave until it reaches lengths short enough for viscosity. In the model the chain ends at the second wave. For $\nu = 0.02$, started from the same $\sin x$, the energy develops like this (computed with 100, 2, 4 and 8 sine waves):

| Time | Full solution | 2 modes | 4 modes | 8 modes |
| --- | --- | --- | --- | --- |
| 0 | 0.500 | 0.500 | 0.500 | 0.500 |
| 1 | 0.472 | 0.476 | 0.474 | 0.472 |
| 2 | 0.313 | 0.438 | 0.399 | 0.348 |
| 4 | 0.121 | 0.339 | 0.232 | 0.141 |

Until the front forms, at about $t = 1$, two modes are enough. After that the front dissipates energy in the full solution, and the small model cannot follow. At $t = 4$ it holds 2.8 times too much energy.

This is the main weakness of truncated flow models, and it gets worse with the Reynolds number, since more of the dissipation then happens in scales the model does not have. The simplest repair replaces the missing drain by extra viscosity on the last mode. Adding $\nu_T = 0.1$ to the viscosity of the second wave alone brings the energy at $t = 4$ from 0.339 down to 0.162. This is a closure model, the same idea as an eddy viscosity in turbulence modeling. The value 0.1 had to be tuned on the known solution, which is typical.

Better closures let the extra viscosity depend on the mode number (Wang et al. 2012) or on the energy itself, which turns out to be necessary at high Reynolds numbers (Östh et al. 2014). Other remedies fit the model coefficients to the snapshots, add modes that resolve the dissipation (Bergmann, Bruneau and Iollo 2009), or replace Galerkin projection by [residual minimization](rom.md#which-equations-for-the-coefficients).

## The Navier–Stokes Equations

Now the general case, for incompressible flow with velocity $\mathbf{u}$, kinematic pressure $p$ and viscosity $\nu$. Write

```math
\mathbf{u}(\mathbf{x}, t) \approx \mathbf{U}(\mathbf{x}) + \sum_{i=1}^{r}a_i(t)\,\boldsymbol{\phi}_i(\mathbf{x})
```

with the modes orthonormal in $`(\mathbf{f}, \mathbf{g}) = \int_\Omega \mathbf{f} \cdot \mathbf{g}\,d\mathbf{x}`$. The base field $\mathbf{U}$, usually the time average, has a job: it carries the boundary values. Every snapshot has the same inflow, so the fluctuations about $\mathbf{U}$ are zero there and on the walls, and so are the modes. The boundary conditions then hold for any amplitudes. If the inflow varies as $c(t)\mathbf{g}(\mathbf{x})$, use $\mathbf{U} = c(t)\boldsymbol{\chi}(\mathbf{x})$ with one divergence-free field $\boldsymbol{\chi}$ that takes the values $\mathbf{g}$, called a lifting function. The modes are also divergence-free, being combinations of snapshots, so continuity is satisfied automatically.

Insert the expansion into the momentum equation and take the inner product with $\boldsymbol{\phi}_i$. Convection, being a product of two sums, gives a constant, a linear and a quadratic part:

```math
\dot{a}_i = b_i + \sum_{j=1}^{r}L_{ij}a_j + \sum_{j,k=1}^{r}Q_{ijk}a_ja_k
```

```math
b_i = \left(\boldsymbol{\phi}_i,\ \nu\nabla^2\mathbf{U} - (\mathbf{U} \cdot \nabla)\mathbf{U}\right), \qquad Q_{ijk} = -\left(\boldsymbol{\phi}_i,\ (\boldsymbol{\phi}_j \cdot \nabla)\boldsymbol{\phi}_k\right)
```

```math
L_{ij} = \left(\boldsymbol{\phi}_i,\ \nu\nabla^2\boldsymbol{\phi}_j - (\mathbf{U} \cdot \nabla)\boldsymbol{\phi}_j - (\boldsymbol{\phi}_j \cdot \nabla)\mathbf{U}\right)
```

All coefficients are integrals over known fields and are computed once. After that the model runs without the mesh, at a cost of $r^3$ operations per time step. This cube is the practical limit: at $r = 100$ the table $Q$ has a million entries (Exercise 1).

In the two-wave example $b = 0$, $L = \mathrm{diag}(-\nu, -4\nu)$ and the quadratic terms were $\pm\frac{1}{2}$. The energy argument also carries over. Integration by parts with divergence-free modes that vanish on the boundary gives $Q_{ijk} = -Q_{kji}$, and therefore

```math
\sum_{i,j,k}a_iQ_{ijk}a_ja_k = 0
```

The energy of the fluctuation changes only through $\mathbf{b}$ and $L$, that is, through production by the base flow and viscous losses. Outflow boundaries and discretization errors spoil the cancellation a little. Checking it is a good test of a new implementation.

## The Pressure

The pressure has not appeared yet. Its projection can be rewritten with the divergence theorem:

```math
(\boldsymbol{\phi}_i, \nabla p) = \oint_{\partial\Omega}p\,\boldsymbol{\phi}_i \cdot \mathbf{n}\,dS - \int_\Omega p\,\nabla \cdot \boldsymbol{\phi}_i\,d\mathbf{x}
```

The second integral is zero for divergence-free modes. The first is zero on walls and at a fixed inflow, where the modes vanish. In a closed cavity the pressure drops out of the model completely. In an open flow the outlet contributes, and the term can matter: Noack, Papas and Monkewitz (2005) show this for shear layers and model it from pressure snapshots.

If the modes are only approximately divergence-free, as in many codes, or if the pressure itself is wanted, it gets its own modes and equation. Then the inf-sup condition returns ([Parametrized Variational Problems](parameterized_variational_problems.md#two-constants-that-decide-everything)): some pressure modes may be invisible to all velocity modes, and their amplitudes are undetermined. One cure adds to the velocity basis, for each pressure mode, the velocity field that feels it most, the supremizer (Ballarin et al. 2015). Another replaces continuity by a Poisson equation for the pressure (Stabile and Rozza 2018).

## In a Finite Volume Code

The integrals above can be evaluated from the continuous formulas with some quadrature, or with the discrete operators of the solver that produced the snapshots. The second way is better. Write the solver as $d\mathbf{u}_h/dt = \mathbf{F}_h(\mathbf{u}_h)$ and collect the cell volumes in the diagonal matrix $M_V$. Then

```math
\dot{a}_i = \boldsymbol{\phi}_i^TM_V\,\mathbf{F}_h(\mathbf{U} + \Phi\mathbf{a})
```

With all modes this reproduces the solver exactly, so any disagreement must come from truncation. It also provides a test: a model with all modes that does not reproduce the solver has a bug. With separately discretized integrals no such test exists.

The volumes must be used in the POD as well, or small cells near walls dominate the modes ([Cells of Different Size](../pod/derivation_in_n_dim.md#cells-of-different-size)). Central differences keep $\mathbf{F}_h$ quadratic. Upwind schemes switch with the flow direction, and limiters and turbulence models are not polynomial, so they need interpolated coefficients or [DEIM](rom.md#nonlinear-terms). Lorenzi et al. (2016) and Stabile and Rozza (2018) describe complete implementations for OpenFOAM.

## A Front in the Burgers Equation

The [POD-Galerkin Burgers script](../../../scripts/algorithms/pod_galerkin_burgers/) follows this second way. The solver uses 2000 points on $0 < x < 1$ m with $\nu = 0.005$ m²/s. A pulse steepens into a front and moves right. The snapshots cover the first half second.

![Space-time field of the Burgers pulse, and profiles of reduced models with 2, 5 and 10 modes](../../../scripts/algorithms/pod_galerkin_burgers/pod_galerkin_burgers.png)

At $t = 0.5$ s two modes produce a wavy imitation of the front, five are close, and ten cannot be told apart from the solver. Over the whole training window the errors are 16%, 3.8% and 0.34%. In each case the best possible approximation with the same modes is hardly better, so the reduced dynamics add little error of their own. At a new viscosity of 0.004 the error levels off at 1.1%; the best fit in the same basis would reach 0.7%.

Now let the models run on to $t = 1$ s.

![Profile at one second and error against time inside and after the training window](../../../scripts/algorithms/pod_galerkin_burgers/burgers_rom_outside_training.png)

The right panel shows the error rising by orders of magnitude as soon as the training data end. With 20 modes it goes from below 0.01% to over 60%. The left panel shows why. The true front has moved to $x = 0.65$. In the snapshots it never got past about 0.55, so every mode is flat beyond that point, and no choice of amplitudes can put a front there. The dashed line is the best fit the basis allows, and the model is nearly as good: 35% against 34% averaged over the later window.

It would be wrong to blame this failure on missing dissipation and add a closure. The equations are fine and the basis is not. The two failures look similar on an error plot, and they are told apart by one test: project the full solution onto the modes. If the projection is good and the model is bad, repair the dynamics. If the projection is bad, only new snapshots help.

## The Cylinder Wake

The wake at $Re = 100$ shows a third failure and its elegant repair. The flow has a steady symmetric solution that is unstable. A tiny disturbance grows, vortices appear, and after a while the shedding settles at a fixed amplitude. The two leading POD modes of the settled flow hold 95.5% of its fluctuation energy. Do they describe how it got there?

They cannot. A model with two oscillating modes can grow or decay, but nothing tells it to stop. In the real flow growth stops because the vortices change the mean flow: they mix momentum into the wake and shorten the recirculation region, and the new mean flow no longer feeds them. That change is a pattern of its own, the difference between the mean of the shedding flow and the steady solution. No snapshot of the settled flow contains it, because POD subtracts the mean. For the [computed wake](../../../scripts/algorithms/cylinder_wake_modes/), two modes miss 99% of the distance to the settled mean at $t = 60$, when shedding is about to become visible, and eight modes do no better.

Noack et al. (2003) added that difference as a third mode, the shift mode, with amplitude $a_\Delta$. With $A^2 = a_1^2 + a_2^2$ the model is

```math
\begin{aligned}
\dot{a}_1 &= (\sigma - \beta a_\Delta)\,a_1 - (\omega + \gamma a_\Delta)\,a_2 \\
\dot{a}_2 &= (\sigma - \beta a_\Delta)\,a_2 + (\omega + \gamma a_\Delta)\,a_1 \\
\dot{a}_\Delta &= -\sigma_\Delta a_\Delta + \kappa A^2
\end{aligned}
```

Read it from the bottom. The oscillation $A^2$ pushes the mean flow away from the steady solution, and that shift reduces the growth rate from $\sigma$ to $\sigma - \beta a_\Delta$. Growth stops when $a_\Delta = \sigma/\beta$. If the mean follows quickly, $a_\Delta = (\kappa/\sigma_\Delta)A^2$, and the amplitude obeys the Landau equation

```math
\dot{A} = \sigma A - \frac{\beta\kappa}{\sigma_\Delta}A^3, \qquad A^* = \sqrt{\frac{\sigma\sigma_\Delta}{\beta\kappa}}
```

The script takes the coefficients from the simulation, in units of the diameter $D$ and speed $U$: $\sigma = 0.121$ and $\omega = 0.721$ from the early growth, $\beta = 0.0562$ and $\gamma = 0.142$ from the settled state, $\kappa = 0.133$ and $\sigma_\Delta = 0.212$ from how the mean follows. This gives $`A^* = \sqrt{0.121 \times 0.212/(0.0562 \times 0.133)} = 1.85`$.

![Amplitude of the shedding with and without the shift mode, and the shift amplitude against the shedding amplitude](../../../scripts/algorithms/cylinder_wake_modes/wake_mean_field.png)

On the left, the dotted curve without the shift mode grows forever. With it the model follows the simulation through the growth and settles at the right amplitude. It overshoots on the way, to 2.08 instead of 1.85. The right panel shows one reason. The simulation (blue) lies below the parabola: the mean flow lags behind the amplitude by more than the model allows, and the modes of the settled flow are not quite the shapes that grow first. The model also explains why the frequency changes. The first oscillations have the Strouhal number $\omega/2\pi = 0.115$, the settled ones $(\omega + \gamma a_\Delta)/2\pi = 0.163$ with $a_\Delta = 2.16$.

One mode, chosen by thinking about the physics, did what many more energetic modes could not. The same three equations have since been recovered from data alone ([Modeling Flow Dynamics](../../machine_learning/flow/flow_dynamics.md)).

## Before Trusting a Model

A sensible order of tests follows from the failures above. First run the model with all modes and compare it with the solver; this finds coding errors. Then check that convection conserves energy. Project held-out solutions, at later times and other parameters, onto the modes; this tests the basis. Only then compare the predictions of the truncated model with the same held-out solutions, and add a closure if the energy drifts while the projection is good.

## Related Scripts

- [POD-Galerkin Reduced-Order Model of the Burgers Equation](../../../scripts/algorithms/pod_galerkin_burgers/): builds a POD-Galerkin reduced-order model (ROM) of the 1D viscous Burgers equation from snapshots of a 2000-point finite-difference solution, precomputes the reduced constant, linear and quadratic operators offline, and compares ROMs of 1 to 30 modes with the full-order model (FOM) inside the training window, in a later time window and at a new viscosity.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model.
- [Lorenz Attractor Simulation](../../../scripts/simulations/lorenz_attractor/): integrates the Lorenz equations, a three-mode model of convection in a fluid layer heated from below, for 60 trajectories that start within $10^{-5}$ of one another and animates how they fan out over the butterfly-shaped attractor.

## Exercises

**Exercise 1.** The quadratic term of the ROM uses the tensor $Q_{ijk}$. How many entries does it have for $r = 10$, $50$ and $200$ modes? Compare the online cost of one reduced right-hand-side evaluation, $O(r^3)$, with one finite volume residual evaluation on $n = 10^6$ cells, $O(n)$.

<details>
<summary>Answer</summary>

The tensor has $r^3$ entries: $10^3 = 1000$, $50^3 = 1.25 \times 10^5$ and $200^3 = 8 \times 10^6$. For $r = 10$ or $50$ the reduced evaluation is much cheaper than an $O(10^6)$ residual. At $r = 200$ it costs as much as several full residuals. Quadratic POD-Galerkin models therefore pay off only for small $r$, which motivates hyper-reduction for larger bases or stronger nonlinearities.

</details>

**Exercise 2.** Apply Galerkin projection to the linear system $d\mathbf{u}/dt = A\mathbf{u}$ with

```math
A = \begin{pmatrix} -2 & 1 & 0 \\ 1 & -2 & 1 \\ 0 & 1 & -2 \end{pmatrix}, \qquad \mathbf{u}(0) = (1, 2, 1)^T
```

using the orthonormal basis $\boldsymbol{\phi}_1 = (1, 1, 1)/\sqrt{3}$ and $\boldsymbol{\phi}_2 = (1, 0, -1)/\sqrt{2}$. Compute $A_r = \Phi^TA\Phi$ and $\mathbf{a}(0) = \Phi^T\mathbf{u}(0)$, solve the reduced system, and compare $\Phi\mathbf{a}(1)$ with the exact solution $e^{A}\mathbf{u}(0)$.

<details>
<summary>Answer</summary>

$A\boldsymbol{\phi}_1 = (-1, 0, -1)/\sqrt{3}$ and $A\boldsymbol{\phi}_2 = (-2, 0, 2)/\sqrt{2}$, so $A_r = \mathrm{diag}(-2/3, -2)$. The initial coefficients are $\mathbf{a}(0) = (4/\sqrt{3}, 0)$. The reduced solution is $a_1(t) = (4/\sqrt{3})e^{-2t/3}$ with $a_2(t) = 0$, giving $\Phi\mathbf{a}(t) = \tfrac{4}{3}e^{-2t/3}(1, 1, 1)$. At $t = 1$ this is $(0.6846, 0.6846, 0.6846)$.

The exact solution is $e^{A}\mathbf{u}(0) = (0.6651, 0.9599, 0.6651)$. The error norm is $0.277$, a relative error of about 21%. The basis is poorly chosen: the slowest eigenvector of $A$ is $(1, \sqrt{2}, 1)/2$ (eigenvalue $-2 + \sqrt{2} \approx -0.586$), and it does not lie in the span of $\Phi$. A POD basis built from snapshots of the trajectory would contain that direction and reduce the error sharply.

</details>

**Exercise 3.** In the mean-field model of the cylinder wake, assume the shift mode is slaved, $a_\Delta = (\kappa/\sigma_\Delta)(a_1^2 + a_2^2)$. Show that the amplitude $A = \sqrt{a_1^2 + a_2^2}$ obeys $dA/dt = \sigma A - lA^3$ with $l = \beta\kappa/\sigma_\Delta$. For $\sigma = 0.05$ and $l = 0.02$ (in units of the shedding time scale), find the limit-cycle amplitude and the rate at which perturbations of the amplitude decay. What would a model without the shift mode predict?

<details>
<summary>Answer</summary>

$`A\,dA/dt = a_1\dot{a}_1 + a_2\dot{a}_2 = \sigma A^2 - \beta a_\Delta A^2`$, because the $\omega$ terms cancel. Dividing by $A$ and inserting $a_\Delta$ gives $dA/dt = \sigma A - (\beta\kappa/\sigma_\Delta)A^3$.

The fixed point is $`A^* = \sqrt{\sigma/l} = \sqrt{2.5} \approx 1.58`$. Linearizing, $`d(\sigma A - lA^3)/dA = \sigma - 3lA^{*2} = -2\sigma = -0.1`$, so perturbations of the amplitude decay at rate 0.1, twice the linear growth rate. Without the shift mode ($\beta = 0$) the model is $dA/dt = \sigma A$: exponential growth with no saturation, or, if $\sigma$ is set to zero to match the limit cycle, a neutral oscillation of whatever amplitude the initial condition has.

</details>

**Exercise 4.** Extend the two-wave model to three waves by adding $a_3\sin 3x$. The full convective term contributes $-\frac{3}{2}a_1a_2$ to $\dot{a}_3$. Use conservation of energy to find the sum of the new terms in $\dot{a}_1$ and $\dot{a}_2$, given that they have the forms $c_1a_2a_3$ and $c_2a_1a_3$, and determine both by projecting $u u_x$.

<details>
<summary>Answer</summary>

The new contributions to $\dot{E}$ are $`(c_1 + c_2 - \frac{3}{2})\,a_1a_2a_3`$, so $c_1 + c_2 = \frac{3}{2}$.

Write $uu_x = \frac{1}{2}(u^2)_x$. The cross term $a_2a_3$ in $\frac{1}{2}u^2$ is $a_2a_3\sin 2x\sin 3x = \frac{1}{2}a_2a_3(\cos x - \cos 5x)$, with the derivative $-\frac{1}{2}a_2a_3\sin x + \dots$, so $c_1 = \frac{1}{2}$. The cross term $a_1a_3\sin x\sin 3x = \frac{1}{2}a_1a_3(\cos 2x - \cos 4x)$ has the derivative $-a_1a_3\sin 2x + \dots$, so $c_2 = 1$. The sum is $\frac{3}{2}$. With $a_1 > 0$ and $a_2 < 0$, $\dot{a}_3 = -\frac{3}{2}a_1a_2 > 0$: energy leaves the second wave for the third, the path that the two-wave model lacks.

</details>

## References

- B. R. Noack, K. Afanasiev, M. Morzyński, G. Tadmor and F. Thiele, "A hierarchy of low-dimensional models for the transient and post-transient cylinder wake", *Journal of Fluid Mechanics* 497, 335–363, 2003.
- B. R. Noack, P. Papas and P. A. Monkewitz, "The need for a pressure-term representation in empirical Galerkin models of incompressible shear flows", *Journal of Fluid Mechanics* 523, 339–365, 2005.
- G. Stabile and G. Rozza, "Finite volume POD-Galerkin stabilised reduced order methods for the parametrised incompressible Navier–Stokes equations", *Computers & Fluids* 173, 273–284, 2018.
- S. Lorenzi, A. Cammi, L. Luzzi and G. Rozza, "POD-Galerkin method for finite volume approximation of Navier–Stokes and RANS equations", *Computer Methods in Applied Mechanics and Engineering* 311, 151–179, 2016.
- F. Ballarin, A. Manzoni, A. Quarteroni and G. Rozza, "Supremizer stabilization of POD–Galerkin approximation of parametrized steady incompressible Navier–Stokes equations", *International Journal for Numerical Methods in Engineering* 102(5), 1136–1161, 2015.
- Z. Wang, I. Akhtar, J. Borggaard and T. Iliescu, "Proper orthogonal decomposition closure models for turbulent flows: a numerical comparison", *Computer Methods in Applied Mechanics and Engineering* 237–240, 10–26, 2012.
- J. Östh, B. R. Noack, S. Krajnović, D. Barros and J. Borée, "On the need for a nonlinear subscale turbulence term in POD models as exemplified for a high-Reynolds-number flow over an Ahmed body", *Journal of Fluid Mechanics* 747, 518–544, 2014.
- M. Bergmann, C.-H. Bruneau and A. Iollo, "Enablers for robust POD models", *Journal of Computational Physics* 228(2), 516–538, 2009.
- C. W. Rowley, T. Colonius and R. M. Murray, "Model reduction for compressible flows using POD and Galerkin projection", *Physica D* 189(1–2), 115–129, 2004.
- P. Holmes, J. L. Lumley, G. Berkooz and C. W. Rowley, *Turbulence, Coherent Structures, Dynamical Systems and Symmetry*, 2nd ed., Cambridge University Press, 2012.
