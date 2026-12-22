# RANS Equations

Almost every industrial simulation of turbulent flow solves for the mean velocity only. The equations it uses, the Reynolds-averaged Navier–Stokes (RANS) equations, look like the original ones with a single extra term. That term contains everything the eddies do to the mean flow, and the equations do not say what it is.

This note derives the equations and shows why they cannot be closed by more mathematics. It then follows the energy from the mean flow into the turbulence, and applies the result to the one case every CFD user meets: the mean flow near a wall.

## Averaging the Momentum Equation

Take a fluid of constant density $\rho$ and viscosity $\nu$. With $u_i = U_i + u_i'$ and $p = P + p'$ as in [Reynolds Decomposition](./reynolds_decomposition.md), start from the [continuity](../governing_equations/continuity.md) and [Navier–Stokes](../governing_equations/navier_stokes.md) equations, summed over repeated indices:

$$
\frac{\partial u_i}{\partial x_i} = 0,
\qquad \frac{\partial u_i}{\partial t} +
\frac{\partial (u_i u_j)}{\partial x_j} = -\frac{1}{\rho}
\frac{\partial p}{\partial x_i} + \nu \frac{\partial^2 u_i}{\partial x_j \partial x_j}
$$

Continuity was used to pull $u_j$ inside the derivative, so that the only nonlinear term is a product. Now average. Linear terms keep their form, with means in place of instantaneous values. The product gives $\overline{u_iu_j} = U_iU_j + \overline{u_i'u_j'}$. Moving the second part to the right-hand side yields

```math
\frac{\partial U_i}{\partial x_i} = 0,
\qquad
\frac{\partial U_i}{\partial t} + U_j
\frac{\partial U_i}{\partial x_j} = -\frac{1}{\rho} \frac{\partial P}{\partial x_i} +
\frac{\partial}{\partial x_j}\left[2\nu\,\overline{S}_{ij} - \overline{u_i'u_j'}\right],
\qquad
\overline{S}_{ij} = \frac{1}{2}\left(\frac{\partial U_i}{\partial x_j} +
\frac{\partial U_j}{\partial x_i}\right)
```

These are the **RANS equations**. The mean momentum changes because of the mean pressure, the viscous stress $`2\mu\,\overline{S}_{ij}`$ and the Reynolds stress $`-\rho\,\overline{u_i'u_j'}`$. In compressible flow the same steps are done with density-weighted averages.

## Why They Do Not Close

There are four equations, three for momentum and one for continuity. There are ten unknowns: three velocities, the pressure and six independent stresses.

Could one derive equations for the stresses? One can. Subtract the RANS equation from the Navier–Stokes equation to get an equation for $u_i'$, multiply by $u_j'$, add the same with $i$ and $j$ exchanged, and average:

```math
\frac{\partial \overline{u_i'u_j'}}{\partial t} + U_k
\frac{\partial \overline{u_i'u_j'}}{\partial x_k} = P_{ij} + R_{ij} - \varepsilon_{ij} -
\frac{\partial T_{kij}}{\partial x_k}
```

| Term | Expression | Role | Known? |
| --- | --- | --- | --- |
| Production | $`P_{ij} = -\overline{u_i'u_k'}\,\partial U_j/\partial x_k - \overline{u_j'u_k'}\,\partial U_i/\partial x_k`$ | mean gradients feed the fluctuations | yes, given the stresses |
| Pressure–strain | $`R_{ij} = \overline{(p'/\rho)(\partial u_i'/\partial x_j + \partial u_j'/\partial x_i)}`$ | shares energy among the components | no |
| Dissipation | $`\varepsilon_{ij} = 2\nu\,\overline{(\partial u_i'/\partial x_k)(\partial u_j'/\partial x_k)}`$ | viscous destruction | no |
| Transport | $`T_{kij} = \overline{u_i'u_j'u_k'} + (\overline{p'u_i'}\delta_{jk} + \overline{p'u_j'}\delta_{ik})/\rho - \nu\,\partial\overline{u_i'u_j'}/\partial x_k`$ | moves stress from place to place | only the viscous part |

The averaged product of two fluctuations now depends on averaged products of three. An equation for those contains products of four, and so on for ever. This is the **closure problem**. It is a consequence of the quadratic term in the momentum equation, and no amount of algebra removes it. Somewhere the chain must be cut with an assumption, and that assumption is a turbulence model.

The equation is still worth reading. In a simple shear flow $U(y)$ the only normal stress with a production term is $\overline{u'^2}$, with $`P_{11} = -2\,\overline{u'v'}\,dU/dy`$. The other two components receive nothing from the mean flow. They get their energy from $\overline{u'^2}$ through the pressure–strain term, whose trace is zero by continuity: it takes from one component exactly what it gives to the others. This is why the streamwise fluctuation is the strongest near a wall.

## The Energy Budget

Half the trace of the stress equation is an equation for the turbulent kinetic energy $k$:

```math
\frac{\partial k}{\partial t} + U_j \frac{\partial k}{\partial x_j} = \mathcal{P} -
\varepsilon -
\frac{\partial}{\partial x_j}\left(\frac{1}{2}\overline{u_i'u_i'u_j'} +
\frac{1}{\rho}\overline{p'u_j'} - \nu \frac{\partial k}{\partial x_j}\right),
\qquad
\mathcal{P} = -\overline{u_i'u_j'} \frac{\partial U_i}{\partial x_j}
```

The **production** $\mathcal{P}$ appears with the opposite sign in the equation for the energy of the mean flow, $\frac12U_iU_i$. It creates nothing; it transfers. The **dissipation** $`\varepsilon = \nu\,\overline{(\partial u_i'/\partial x_j)(\partial u_i'/\partial x_j)}`$ is the outflow at the bottom of the [cascade](./energy_cascade.md). (Strictly this is the pseudo-dissipation. It differs from the true rate by a term that is usually small.) The last bracket only moves energy around.

Two special cases recur in model calibration. Without mean gradients, $dk/dt = -\varepsilon$: the turbulence decays. And in part of a wall layer transport is small, so $\mathcal{P} \approx \varepsilon$: the turbulence is in **local equilibrium**.

## The Eddy-Viscosity Hypothesis

In 1877 Boussinesq suggested that eddies carry momentum the way molecules do, only much better. For a shear flow this means $`-\overline{u'v'} = \nu_t\,dU/dy`$ with an **eddy viscosity** $\nu_t$. The general form is

```math
-\overline{u_i'u_j'} = 2\nu_t\,\overline{S}_{ij} - \frac{2}{3}k\,\delta_{ij}
```

The last term is needed because the trace of the left side is $-2k$, while the trace of $\overline{S}_{ij}$ is zero by continuity. It acts like a pressure. The rest turns the RANS equations into the Navier–Stokes equations with viscosity $\nu + \nu_t$, which is why the idea is so convenient: an existing solver needs only a new viscosity. The production becomes $`\mathcal{P} = \nu_t S^2`$ with $`S^2 = 2\,\overline{S}_{ij}\overline{S}_{ij}`$.

Six unknowns have been reduced to one, $\nu_t$. But $\nu_t$ is a property of the flow, not of the fluid, and the analogy with molecules is weak. Molecules move a tiny distance between collisions; eddies are as large as the layer they mix. The consequences are well known:

- In a shear flow the hypothesis makes all three normal stresses equal to $\frac23k$. The channel data quoted in [Reynolds Decomposition](./reynolds_decomposition.md) have 81% of the energy in one of them. The weak secondary flow in the corners of a square duct is driven by such differences, so linear models miss it entirely.
- The stress follows the local strain at once. Real eddies need a time of order $k/\varepsilon$ to adapt.
- Streamline curvature, swirl and rotation do not enter, although they change the turbulence strongly.
- $\mathcal{P} = \nu_tS^2$ is never negative and far too large where the flow is squeezed rather than sheared, as at a stagnation point.

## Flow Along a Wall

### Who Carries the Stress?

Between two parallel plates a distance $2\delta$ apart, the fully developed mean flow $U(y)$ depends only on the height. The left side of the RANS equation is zero, and the $x$-component says that the pressure gradient is balanced by the change of the total shear stress $\tau$ with height. Since the pressure gradient is the same at every height, $\tau$ is a straight line. It vanishes at the centre by symmetry, so

```math
\tau = \rho\nu\frac{dU}{dy} - \rho\,\overline{u'v'} = \tau_w\left(1 - \frac{y}{\delta}\right)
```

where $\tau_w$ is the stress at the wall. No model has been used. At the wall itself both velocities vanish, so all the stress is viscous.

![Viscous and turbulent shares of the shear stress in a channel, and the energy each takes from the mean flow](../../../scripts/algorithms/turbulent_channel_closures/channel_stress_split.png)

The curves were computed with van Driest's mixing length, a simple model described in [Turbulence Modeling](./modeling.md). The circles are from the direct simulation of Moser, Kim and Mansour (1999), in which nothing is modeled. (Their two stresses add up to the straight line within 1.4% of $\tau_w$; the rest is the error of a finite [averaging time](./statistics.md).) On the left, the viscous stress is confined to a thin layer at the wall. A tenth of the way to the centre the eddies already carry nearly everything.

### Wall Units

In that thin layer the only quantities that matter are $\tau_w$, $\rho$ and $\nu$. They define a velocity and a length:

```math
u_\tau = \sqrt{\frac{\tau_w}{\rho}},
\qquad \delta_\nu = \frac{\nu}{u_\tau},
\qquad u^+ = \frac{U}{u_\tau},
\qquad y^+ = \frac{y}{\delta_\nu} = \frac{y\,u_\tau}{\nu}
```

The **friction velocity** $u_\tau$ is not a speed found anywhere in the flow. It is the wall stress written as a velocity, and it is also the typical size of the fluctuations. The **friction Reynolds number** $Re_\tau = u_\tau\delta/\nu$ is the thickness of the whole layer in viscous lengths. The data in the figure have $Re_\tau = 587$.

If only wall quantities matter, then $u^+$ can depend on $y^+$ alone. This is Prandtl's **law of the wall**, and two pieces of it follow at once.

**Very close to the wall** the stress is viscous and practically equal to $\tau_w$, so $`\mu\,dU/dy = \tau_w`$, and integration gives $u^+ = y^+$. This is the *viscous sublayer*, up to about $y^+ = 5$. Turbulence is weak there for a good reason: with $u' \propto y$ from no-slip and $v' \propto y^2$ from continuity, $\overline{u'v'}$ starts out like $y^3$.

**Farther out**, where $y^+ \gg 1$ but still $y \ll \delta$, viscosity no longer matters and the centre is too far away to matter. The only length left is $y$ itself. The velocity gradient can then only be a velocity over a length:

$$
\frac{dU}{dy} = \frac{u_\tau}{\kappa y}
\qquad \Longrightarrow \qquad u^+ = \frac{1}{\kappa}\ln y^+ + B
$$

This is the **log law**. Its constants come from experiment. Most models are built on $\kappa \approx 0.41$, the **von Kármán constant**, and $B \approx 5.0$ to $5.2$ for smooth walls. The debate is not closed: the simulation of Lee and Moser (2015) at $Re_\tau = 5186$ gives $\kappa = 0.384$ and $B = 4.27$. At $y^+ = 1000$ the two sets differ by 1%, at $y^+ = 10^5$ by 3%.

![Mean velocity in wall units at three Reynolds numbers with the linear law, the log law and simulation data](../../../scripts/algorithms/turbulent_channel_closures/channel_law_of_the_wall.png)

Three channels whose Reynolds numbers differ by a factor of almost thirty share one curve near the wall. The profile leaves the line $u^+ = y^+$ at about 5 and joins the log law at about 30; between them lies the *buffer layer*. The two laws would meet at $y^+ = 11.1$, but the real profile rounds the corner well below. The log layer ends at roughly $y = 0.2\delta$ to $0.3\delta$, where each channel turns up toward its own centreline value. At $Re_\tau = 180$ there is hardly a log layer at all.

Spalding (1961) joined the pieces in a single formula, handy for wall functions:

$$
y^+ = u^+ + e^{-\kappa B}\left[e^{\kappa u^+} - 1 - \kappa u^+ - \frac{(\kappa u^+)^2}{2} - \frac{(\kappa u^+)^3}{6}\right]
$$

| $y^+$ | 1 | 5 | 10 | 30 | 100 |
| --- | --: | --: | --: | --: | --: |
| $u^+ = y^+$ | 1.00 | 5.00 | 10.0 |  |  |
| Spalding | 1.00 | 4.88 | 8.36 | 12.79 | 16.26 |
| Log law |  |  |  | 13.50 | 16.43 |

### Where Turbulence Is Made

Now return to the right panel of the stress figure. The mean flow loses energy in two ways, directly to heat at the rate $\nu(dU/dy)^2$ and to the turbulence at the rate $`-\overline{u'v'}\,dU/dy`$. Write the turbulent stress as a fraction $\phi$ of the wall stress. Near the wall the total is constant, so the viscous share is $1 - \phi$, which in wall units is also the velocity gradient. The production in units of $u_\tau^4/\nu$ is therefore

$$
\mathcal{P}^+ = \phi(1 - \phi) \le \frac14
$$

It peaks where the two stresses are equal, whatever the Reynolds number. The figure shows the peak in the middle of the buffer layer, at $y^+$ between 10 and 12, and its height is $0.24$, just below the limit because the total stress has already dropped a little. The densest source of turbulence in a channel is a layer about ten viscous lengths from the wall, often a fraction of a millimetre. This is why near-wall resolution matters so much.

The area under the orange curve is about 9 in wall units and hardly grows with Reynolds number, while the total area, which equals the bulk velocity $U_b^+$, does. In the channel of the figure the direct loss is 48% of the total. For the water main in [Energy Cascade](./energy_cascade.md), with $U_b^+ = 22.6$, it is 40%.

In the log layer, production balances dissipation, which gives a useful estimate of the local rate:

```math
\varepsilon \approx \mathcal{P} \approx u_\tau^2\,
\frac{u_\tau}{\kappa y} = \frac{u_\tau^3}{\kappa y}
```

## Worked Example: The First Cell on a Plate

Air ($\rho = 1.2\ \text{kg/m}^3$, $\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$) flows at $20\ \text{m/s}$ along a plate. How should the mesh look one metre from the leading edge, if the layer is turbulent from the start?

The Reynolds number is $Re_x = 1.33\times10^6$. The [flat-plate formulas](../viscous_flow/boundary_layers.md) give

```math
C_f = \frac{0.0592}{Re_x^{1/5}} = 3.53\times10^{-3},
\qquad \tau_w = \tfrac12\rho U_\infty^2C_f = 0.846\ \text{Pa},
\qquad \delta = \frac{0.37\,x}{Re_x^{1/5}} = 22\ \text{mm}
```

and hence $u_\tau = \sqrt{0.846/1.2} = 0.840\ \text{m/s}$ and $\delta_\nu = \nu/u_\tau = 17.9\ \mu\text{m}$.

| Target $y^+$ | Wall distance | Height of the first cell, if values are stored at its centre |
| --: | --: | --: |
| 1 | 0.018 mm | 0.036 mm |
| 30 | 0.54 mm | 1.07 mm |
| 100 | 1.79 mm | 3.57 mm |

The layer is $\delta/\delta_\nu = 1230$ viscous lengths thick, so the log layer ends near $0.3 \times 1230 = 370$. That fixes the options:

- To resolve the layer down to the wall, put the first cell centre near $y^+ = 1$ and several more inside the buffer layer. Models such as Spalart–Allmaras and SST expect this.
- To use *wall functions*, which replace the inner layer by the log law, put it between 30 and about 300, and well below the end of the log layer. Here $y^+ = 300$ would already be marginal, at $y/\delta = 0.24$.
- Avoid 5 to 30 with standard wall functions, because neither law holds there.

As a check on the energy, the log-layer estimate at $y^+ = 100$ gives $\varepsilon \approx 0.840^3/(0.41 \times 1.79\times10^{-3}) = 810\ \text{W/kg}$, and a Kolmogorov length of $45\ \mu\text{m}$. A direct simulation of this plate would need cells of that size throughout the layer. The formula for $C_f$ is only a starting point; after the first run, look at the actual $y^+$.

## Limits

The RANS equations are exact, but the relations of the last section are not general. The law of the wall assumes a smooth wall, a nearly constant stress and a layer in equilibrium. Roughness taller than about five viscous lengths lowers $B$. In a strong adverse pressure gradient the log region shrinks, and at a separation point $u_\tau = 0$, so wall units lose their meaning altogether. Wall functions are least trustworthy exactly where separation is the question.

## Related Scripts

- [Turbulent Channel Closures](../../../scripts/algorithms/turbulent_channel_closures/): computes the channel profiles and stresses of this note with four closures and compares them with direct simulations.
- [boundary_layer_velocity_profile](../../../scripts/plots/boundary_layer_velocity_profile/): the one-seventh power-law profile of a turbulent boundary layer, an empirical alternative to the log law for the mean profile.
- [laminar_vs_turbulent_boundary_layer](../../../scripts/plots/laminar_vs_turbulent_boundary_layer/): laminar and turbulent profiles on the same axes. The fuller turbulent profile is the visible effect of the Reynolds stress.
- [laminar_vs_turbulent_pipe](../../../scripts/plots/laminar_vs_turbulent_pipe/): the same comparison for pipe flow.
- [Turbulent Flow: Reynolds Decomposition](../../../scripts/plots/turbulent_flow/): splits a synthetic velocity signal into its time mean and fluctuation.
- [Learned Mixing-Length Closure](../../../scripts/algorithms/learned_mixing_length_closure/): learns a near-wall correction to Prandtl's mixing length from reference velocity data, then tests it in a 1D RANS solver.

## Exercises

**Exercise 1.** For the simple shear flow $U = U(y)$, evaluate the production tensor $P_{ij}$ and confirm that half its trace is $\mathcal{P}$.

<details>
<summary>Answer</summary>

Only $\partial U_1/\partial x_2 = dU/dy$ is nonzero. Then $`P_{11} = -2\,\overline{u'v'}\,dU/dy`$, $`P_{12} = -\overline{v'^2}\,dU/dy`$, and all others vanish. Half the trace is $`-\overline{u'v'}\,dU/dy = \mathcal{P}`$, positive because $\overline{u'v'} < 0$ when $dU/dy > 0$. Note that $\overline{v'^2}$ controls the production of the shear stress: without wall-normal motion the stress dies out.

</details>

**Exercise 2.** A probe measures $U = 15\ \text{m/s}$ at $5\ \text{mm}$ above a smooth wall in air ($\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$, $\rho = 1.2\ \text{kg/m}^3$). Assume that the point lies in the log layer, with $\kappa = 0.41$ and $B = 5.2$. Find $u_\tau$, $y^+$ and $\tau_w$.

<details>
<summary>Answer</summary>

Solve $`15/u_\tau = \ln(0.005\,u_\tau/\nu)/0.41 + 5.2`$ by iteration. Starting from $u_\tau = 1$ gives $0.77$, then $0.80$, and it settles at $0.797$ m/s. Then $y^+ = 266$ and $\tau_w = \rho u_\tau^2 = 0.76$ Pa. The assumption is consistent as long as $\delta$ exceeds about $20$ mm. Fitting a whole profile in this way is the *Clauser method* of measuring wall friction.

</details>

**Exercise 3.** The total stress in a channel falls linearly, and in the log layer $dU/dy = u_\tau/(\kappa y)$. Find the height at which the turbulent shear stress is largest and its value for $Re_\tau = 5186$ and $\kappa = 0.384$.

<details>
<summary>Answer</summary>

In wall units the turbulent stress is $1 - y^+/Re_\tau - 1/(\kappa y^+)$. Its derivative vanishes at $y^+ = \sqrt{Re_\tau/\kappa} = 116$, where the stress is $1 - 2/\sqrt{\kappa Re_\tau} = 0.955$. The peak moves outward in wall units like $\sqrt{Re_\tau}$ and toward the wall in units of $\delta$.

</details>

**Exercise 4.** Use the log law and a constant stress to show that $\nu_t = \kappa u_\tau y$ in the log layer. Evaluate $\nu_t/\nu$ at $y^+ = 100$ and compare it with the DNS value: at $y^+ = 95$, $`-\overline{u'v'} = 0.804\,u_\tau^2`$ and $du^+/dy^+ = 0.02555$.

<details>
<summary>Answer</summary>

From $`u_\tau^2 = \nu_t\,dU/dy = \nu_tu_\tau/(\kappa y)`$ follows $\nu_t = \kappa u_\tau y$ and $\nu_t/\nu = \kappa y^+ = 41$. The data give $0.804/0.02555 = 31.5$, while $\kappa y^+$ at 95 is $39$. The velocity gradient agrees with the log law, $1/(\kappa y^+) = 0.0257$. The difference comes from the stress, which at $Re_\tau = 587$ is no longer constant: the total has already fallen to 84% of its wall value there.

</details>

## References

- S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000. Chapters 4, 5 and 7.
- D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.
- H. Tennekes, J. L. Lumley, *A First Course in Turbulence*, MIT Press, 1972.
- H. Schlichting, K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017.
- D. B. Spalding, "A single formula for the law of the wall", *Journal of Applied Mechanics* 28, 455–458, 1961.
- R. D. Moser, J. Kim, N. N. Mansour, "Direct numerical simulation of turbulent channel flow up to $Re_\tau = 590$", *Physics of Fluids* 11, 943–945, 1999.
- M. Lee, R. D. Moser, "Direct numerical simulation of turbulent channel flow up to $Re_\tau \approx 5200$", *Journal of Fluid Mechanics* 774, 395–415, 2015.
