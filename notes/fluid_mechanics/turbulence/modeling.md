# Turbulence Modeling

The [RANS equations](./rans_equations.md) contain stresses that no further algebra can supply. The [energy cascade](./energy_cascade.md) shows that computing every eddy costs about $Re^3$. Turbulence modeling lives between these two facts. It decides which eddies to compute and replaces the others by an approximation.

The most common approximation is an eddy viscosity $\nu_t$, a velocity times a length that stands for the mixing done by the eddies. This note builds up from a one-line formula for $\nu_t$ to the two-equation models used in industry, tests several of them on the same channel flow, and then turns to large-eddy simulation, where only the small eddies are modeled. How to set these models up in a solver is described in [Turbulence Modeling in CFD](../../numerical/cfd/turbulence_modeling.md).

## Mixing Length: One Formula for the Eddies

Prandtl (1925) imagined lumps of fluid that travel a distance $\ell_m$ across the flow before they mix. A lump arriving from a distance $\ell_m$ differs from its surroundings by about $`\ell_m\,dU/dy`$, so this is the size of the velocity fluctuation. Velocity times length gives

```math
\nu_t = \ell_m^2\left\lvert \frac{dU}{dy}\right\rvert
```

Near a wall the eddies cannot be larger than their distance from it, so take $\ell_m = \kappa y$. With a constant stress $`u_\tau^2 = \nu_t\,dU/dy = (\kappa y\,dU/dy)^2`$ this gives $dU/dy = u_\tau/(\kappa y)$, the log law, at once.

Closer to the wall the formula fails, because viscosity damps the eddies there. Van Driest (1956) multiplied the length by a factor that vanishes at the wall. In the outer part of the layer the size of the eddies is set by the layer thickness $\delta$ instead, and the length is capped:

```math
\ell_m = \min\left(\kappa y\left[1 - e^{-y^+/A^+}\right],\ 0.09\,\delta\right),
\qquad A^+ = 26
```

This closure needs no extra equation. In a channel the momentum equation integrates to a quadratic for the velocity gradient, and a single quadrature gives the profile. In wall units, with $g = du^+/dy^+$,

```math
(\ell_m^+)^2 g^2 + g = 1 - \frac{y}{\delta}
\qquad\Longrightarrow\qquad
g = \frac{2(1 - y/\delta)}{1 + \sqrt{1 + 4(\ell_m^+)^2(1 - y/\delta)}}
```

Take $y^+ = 30$ in a channel with $Re_\tau = 587$. Undamped, $\ell_m^+ = 0.41 \times 30 = 12.3$. The damping factor is $1 - e^{-30/26} = 0.685$, so $\ell_m^+ = 8.42$. With $1 - y/\delta = 0.949$ the quadratic gives $g = 0.109$ and $\nu_t^+ = 8.42^2 \times 0.109 = 7.7$. The direct simulation has $0.849/0.0949 = 8.9$ at $y^+ = 32$, where the formula gives $8.5$.

The weakness is $\ell_m$ itself. It must be prescribed, and nobody knows it in the wake of a mirror or behind a step. The eddies also have no history: where $dU/dy = 0$, the model switches the turbulence off.

## Models That Carry Their Own Scales

The remedy is to let the flow compute the scales of its eddies. Each additional quantity gets a transport equation of the same form: the quantity is carried by the mean flow, spread by diffusion, produced and destroyed.

### One Equation: Spalart–Allmaras

Spalart and Allmaras (1992) wrote a single equation for a variable $\tilde\nu$ that equals $\nu_t$ away from walls:

```math
\frac{D\tilde{\nu}}{Dt} = \underbrace{c_{b1}\tilde{S}\tilde{\nu}}_{\text{production}} -
\underbrace{c_{w1}f_w\left(\frac{\tilde{\nu}}{d}\right)^2}_{\text{destruction}} +
\frac{1}{\sigma}\left[\frac{\partial}{\partial x_j}\left((\nu + \tilde{\nu})
\frac{\partial \tilde{\nu}}{\partial x_j}\right) + c_{b2}
\frac{\partial \tilde{\nu}}{\partial x_i}
\frac{\partial \tilde{\nu}}{\partial x_i}\right]
```

Here $`D/Dt = \partial/\partial t + U_j\,\partial/\partial x_j`$, and $d$ is the distance to the nearest wall. The walls enter through $d$: they destroy eddy viscosity in proportion to $(\tilde\nu/d)^2$. The auxiliary functions, with the vorticity magnitude $\Omega$ and $\chi = \tilde\nu/\nu$, are

```math
\nu_t = \tilde{\nu}f_{v1},
\quad f_{v1} = \frac{\chi^3}{\chi^3 + c_{v1}^3},
\quad \tilde{S} = \Omega + \frac{\tilde{\nu}}{\kappa^2 d^2}f_{v2},
\quad f_{v2} = 1 - \frac{\chi}{1 + \chi f_{v1}}
```

```math
f_w = g\left(\frac{1 + c_{w3}^6}{g^6 + c_{w3}^6}\right)^{1/6},
\quad g = r + c_{w2}(r^6 - r),
\quad r = \min\left(\frac{\tilde{\nu}}{\tilde{S}\kappa^2 d^2},\ 10\right)
```

| $c_{b1}$ | $c_{b2}$ | $\sigma$ | $\kappa$ | $c_{w1}$ | $c_{w2}$ | $c_{w3}$ | $c_{v1}$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.1355 | 0.622 | 2/3 | 0.41 | $c_{b1}/\kappa^2 + (1 + c_{b2})/\sigma = 3.239$ | 0.3 | 2 | 7.1 |

The functions look arbitrary but serve a design. They are arranged so that $\tilde\nu = \kappa u_\tau y$ solves the equation all the way down to the wall, through the buffer layer and the sublayer. The variable is a straight line there, and a coarse mesh can represent it. (The published model has a further term $`f_{t2} = 1.2\,e^{-0.5\chi^2}`$ that keeps a laminar layer laminar. It multiplies production by $1 - f_{t2}$ and reduces the destruction coefficient by $c_{b1}f_{t2}/\kappa^2$; many codes drop it.) At walls $\tilde\nu = 0$; in the free stream $\tilde\nu/\nu$ of 3 to 5 is recommended for fully turbulent flow.

The model was calibrated on aerodynamic flows, and wings are where it does best. It is less reliable in jets and in massive separation.

### Two Equations: $k$–$`\varepsilon`$

With the turbulent energy $k$ and its dissipation rate $\varepsilon$, a velocity $\sqrt{k}$ and a length $k^{3/2}/\varepsilon$ are available, and $\nu_t$ needs no wall distance. The standard model of Launder and Spalding (1974) is

```math
\nu_t = C_\mu\frac{k^2}{\varepsilon},
\qquad
\frac{Dk}{Dt} = \frac{\partial}{\partial x_j}\left[\left(\nu +
\frac{\nu_t}{\sigma_k}\right) \frac{\partial k}{\partial x_j}\right] + \mathcal{P} -
\varepsilon
```

```math
\frac{D\varepsilon}{Dt} = \frac{\partial}{\partial x_j}\left[\left(\nu + \frac{\nu_t}{\sigma_\varepsilon}\right) \frac{\partial \varepsilon}{\partial x_j}\right] + \frac{\varepsilon}{k}\left(C_{\varepsilon 1}\mathcal{P} - C_{\varepsilon 2}\,\varepsilon\right)
```

| $C_\mu$ | $C_{\varepsilon 1}$ | $C_{\varepsilon 2}$ | $\sigma_k$ | $\sigma_\varepsilon$ |
| --- | --- | --- | --- | --- |
| 0.09 | 1.44 | 1.92 | 1.0 | 1.3 |

with production $\mathcal{P} = \nu_tS^2$. The first equation is the exact energy budget with a modeled diffusion. The second is mostly guesswork with the right dimensions. Its constants are fixed by simple flows, and it is instructive to see how.

*Sheared layers in equilibrium fix $`C_\mu`$.* If $\mathcal{P} = \varepsilon$, then $`(\overline{u'v'})^2 = \nu_t\cdot\nu_t(dU/dy)^2 = \nu_t\,\varepsilon = C_\mu k^2`$, so $`-\overline{u'v'}/k = \sqrt{C_\mu}`$. Measurements give about $0.3$, hence $C_\mu = 0.09$. In the channel simulation the ratio is $0.804/2.946 = 0.27$ at $y^+ = 95$. At $y^+ = 16$ it is only $0.14$, which is why the model overpredicts $\nu_t$ near the wall and needs wall functions or damping there.

*Decaying turbulence fixes $`C_{\varepsilon 2}`$.* Without mean gradients, $dk/dt = -\varepsilon$ and $`d\varepsilon/dt = -C_{\varepsilon 2}\,\varepsilon^2/k`$. A power law $k \propto t^{-n}$ solves both if $n = 1/(C_{\varepsilon 2} - 1) = 1.09$. Behind grids, exponents of about $1.15$ to $1.45$ are measured.

*The log law fixes $`\sigma_\varepsilon`$.* Inserting $k = u_\tau^2/\sqrt{C_\mu}$ and $\varepsilon = u_\tau^3/(\kappa y)$ leaves the condition $`\kappa^2 = \sigma_\varepsilon\sqrt{C_\mu}\,(C_{\varepsilon 2} - C_{\varepsilon 1})`$, which with the standard constants gives $\kappa = 0.43$. That is close to the measured value, not equal to it.

The model does well in free shear flows and in ducts without strong pressure gradients. It reacts too weakly to a rising pressure, so it predicts separation too late or not at all. It also produces far too much $k$ at stagnation points. There the flow is squeezed at a rate $a$, with $\partial U/\partial x = -a$ and $\partial V/\partial y = a$. The exact production is $`a(\overline{u'^2} - \overline{v'^2})`$, zero for isotropic turbulence, while the model gives $4\nu_ta^2$ regardless. The RNG and realizable variants reduce some of these errors.

### Two Equations: $k$–$`\omega`$

Wilcox replaced $\varepsilon$ by a frequency $\omega \sim \varepsilon/k$. In the 1988 version, $\nu_t = k/\omega$ and

```math
\frac{Dk}{Dt} = \mathcal{P} - \beta^\ast k\omega +
\frac{\partial}{\partial x_j}\left[(\nu + \sigma^\ast\nu_t)
\frac{\partial k}{\partial x_j}\right],
\qquad
\frac{D\omega}{Dt} = \alpha
\frac{\omega}{k}\mathcal{P} - \beta\omega^2 +
\frac{\partial}{\partial x_j}\left[(\nu + \sigma\nu_t)
\frac{\partial \omega}{\partial x_j}\right]
```

with $\alpha = 5/9$, $\beta = 3/40$, $\beta^\ast = 9/100$ and $\sigma = \sigma^\ast = 1/2$. Decay now follows $k \propto t^{-\beta^\ast/\beta} = t^{-1.2}$, inside the measured range.

The gain is at the wall. As $y \to 0$ the solution behaves like $\omega = 6\nu/(\beta y^2)$, which can be imposed directly, and the equations need no damping functions. The model also handles rising pressure much better than $k$–$`\varepsilon`$. Its weakness is that results depend on the value of $\omega$ chosen in the free stream, where nobody knows it. The 2006 version of the model reduces this with a cross-diffusion term and a limiter on $\nu_t$.

### The Blend: Menter's SST

Menter (1994) used $k$–$`\omega`$ near the wall and $k$–$`\varepsilon`$, rewritten in terms of $\omega$, away from it. Rewriting produces one extra term, and a function $F_1$ that goes from 1 at the wall to 0 outside turns it on:

```math
\frac{D\omega}{Dt} = \frac{\gamma}{\nu_t}\mathcal{P} -
\beta\omega^2 +
\frac{\partial}{\partial x_j}\left[(\nu + \sigma_\omega\nu_t)
\frac{\partial \omega}{\partial x_j}\right] + 2(1 - F_1)
\frac{\sigma_{\omega 2}}{\omega} \frac{\partial k}{\partial x_j}
\frac{\partial \omega}{\partial x_j}
```

The equation for $k$ is the one above with its own $\sigma_k$. The second ingredient gave the model its name, *shear-stress transport*. In a boundary layer the shear stress stays close to $a_1k$ with $a_1 = 0.31$, even when production exceeds dissipation. The plain formula $k/\omega$ exceeds that under rising pressure, so SST limits it:

```math
\nu_t = \frac{a_1 k}{\max(a_1\omega,\ \Omega F_2)}
```

The blending functions, with $y$ the wall distance, are $`F_1 = \tanh(\mathrm{arg}_1^4)`$ and $`F_2 = \tanh(\mathrm{arg}_2^2)`$, where

```math
\mathrm{arg}_1 = \min\left[\max\left(\frac{\sqrt{k}}{\beta^\ast\omega y},\ \frac{500\nu}{y^2\omega}\right),\ \frac{4\sigma_{\omega 2}k}{CD_{k\omega}\,y^2}\right],
\qquad
\mathrm{arg}_2 = \max\left(\frac{2\sqrt{k}}{\beta^\ast\omega y},\ \frac{500\nu}{y^2\omega}\right)
```

```math
CD_{k\omega} = \max\left(\frac{2\sigma_{\omega 2}}{\omega}
\frac{\partial k}{\partial x_j} \frac{\partial \omega}{\partial x_j},\ 10^{-20}\right)
```

Every constant is blended as $\phi = F_1\phi_1 + (1 - F_1)\phi_2$, with $\beta^\ast = 0.09$, $\kappa = 0.41$ and $`\gamma_i = \beta_i/\beta^\ast - \sigma_{\omega i}\kappa^2/\sqrt{\beta^\ast}`$:

| Set | $\sigma_k$ | $\sigma_\omega$ | $\beta$ | $\gamma$ |
| --- | --: | --: | --: | --: |
| 1, near the wall | 0.85 | 0.5 | 0.075 | 0.553 |
| 2, outside | 1.0 | 0.856 | 0.0828 | 0.440 |

A widely used revision of 2003 puts the strain rate $S$ in place of $\Omega$ in the limiter, caps the production at $10\beta^\ast k\omega$, and raises the lower bound in $CD_{k\omega}$ to $10^{-10}$. The cap largely removes the stagnation-point problem. SST is among the most widely used general-purpose RANS models.

### Beyond an Eddy Viscosity

**Reynolds stress models** give up the eddy viscosity and solve transport equations for all six stresses plus $\varepsilon$ or $\omega$. Production is then exact, so curvature, swirl and corner flows are captured in principle. The modeling moves to the pressure–strain term, for example $`-2C_1\varepsilon\,b_{ij} - C_2(P_{ij} - \frac23\mathcal{P}\delta_{ij})`$ with $C_1 = 1.8$ and $C_2 = 0.6$. The first part pushes the stresses toward isotropy, the second undoes part of the production. The price is seven stiff equations that converge less readily.

## Four Closures in One Channel

Do these models agree with each other and with reality? In a channel the question can be answered in a second of computing.

![Mean velocity and eddy viscosity in a channel from four closures, compared with the log law and a direct simulation](../../../scripts/algorithms/turbulent_channel_closures/channel_closure_comparison.png)

On the left, the undamped mixing length falls away from the others below $y^+ = 10$ and never recovers. Its eddy viscosity is too large in the buffer layer, the velocity rises too slowly there, and the deficit, between 6 and 7 friction velocities, is carried through the whole channel. The three models with proper wall behaviour follow the data to within $0.8$ friction velocities.

The right panel is a warning. In the core the eddy viscosities differ from each other and from the simulation by up to half, and the mixing length even returns to zero at the centre. (The undamped curve lies under the damped one there.) The velocity hardly notices, because the gradient in the core is small. A good velocity profile does not prove a good model. A pollutant or a heat flux that crosses the core would notice.

The bulk velocity $U_b/u_\tau$ sums up the comparison, because it fixes the friction factor $C_f = 2(u_\tau/U_b)^2$. The reference values are from Table 1 of Lee and Moser (2015).

| $Re_\tau$ | 182 | 544 | 1000 | 5186 |
| --- | --: | --: | --: | --: |
| Direct simulation | 15.70 | 18.38 | 20.00 | 24.10 |
| Mixing length, undamped | 9.42 | 12.06 | 13.54 | 17.55 |
| Mixing length, van Driest | 15.10 | 18.32 | 19.92 | 24.03 |
| Spalart–Allmaras | 15.90 | 18.40 | 19.85 | 23.85 |
| $k$–$`\omega`$ (1988) | 15.04 | 18.12 | 19.73 | 23.91 |

From $Re_\tau = 544$ up, the three sound models are within 1.5% of the simulation in velocity and 3% in friction. Without damping the friction at the highest Reynolds number is 89% too high. This success should not be overrated. All three contain the log law by construction, and the channel is the flow they were tuned for. The spread in a flow with separation is far larger.

## Large-Eddy Simulation

RANS models all eddies, including the largest, which differ from flow to flow and are the hardest to model. Large-eddy simulation (LES) computes those and models only the small ones, which are more nearly universal.

Formally the velocity is smoothed with a filter of width $\Delta$, often given by the grid. The overbar now means a filtered velocity, not a mean. Filtering the momentum equation leaves a **subgrid stress**

```math
\tau_{ij}^r = \overline{u_iu_j} - \overline{u}_i\overline{u}_j
```

which looks like a Reynolds stress and has the job of draining energy from the resolved eddies at the rate $\varepsilon$. Filtering twice is not the same as filtering once, so the averaging rules of RANS do not apply.

### How Fine Must the Filter Be?

![Share of energy and dissipation resolved by an LES against filter width, and growth of the grid with Reynolds number](../../../scripts/plots/turbulence_model_spectrum/les_cutoff.png)

The left panel uses the model spectrum at $R_\lambda = 1000$ and a filter that cuts sharply at the wavenumber $\pi/\Delta$. Pope suggests that an LES should resolve at least 80% of the turbulent energy. That takes $`\Delta \approx 0.2\,L_{11}`$, about five cells per integral scale. At that width only 0.2% of the dissipation is resolved: practically the whole energy drain is left to the model. Here $\Delta$ is nearly 700 Kolmogorov lengths, so each direction needs hundreds of times fewer points than a DNS. The requirement does not depend on the Reynolds number, once it is high.

Near a wall that argument fails. The energetic eddies there are streaks spaced about 100 viscous lengths apart, and they shrink as the Reynolds number grows. Choi and Moin (2012) estimate the number of grid points for a boundary layer on a plate of length $L_x$ (right panel):

| Method | Grid points grow like | Factor for ten times the $Re_{L_x}$ |
| --- | --- | --: |
| DNS | $Re_{L_x}^{37/14}$ | 440 |
| LES resolved to the wall | $Re_{L_x}^{13/7}$ | 72 |
| LES with a wall model | $Re_{L_x}$ | 10 |

### The Smagorinsky Model

Smagorinsky (1963) used a mixing length once more, now proportional to the filter width:

```math
\tau_{ij}^r - \frac{1}{3}\tau_{kk}^r\,\delta_{ij} = -2\nu_r\overline{S}_{ij},
\qquad \nu_r = (C_s\Delta)^2\,\lvert \overline{S} \rvert,
\qquad \lvert \overline{S} \rvert = \sqrt{2\,\overline{S}_{ij}\overline{S}_{ij}}
```

Lilly found $C_s$ from the five-thirds law. The model drains energy at the rate $\nu_r\lvert\overline{S}\rvert^2 = (C_s\Delta)^2\lvert\overline{S}\rvert^3$, which must equal $\varepsilon$. The resolved strain follows from the spectrum below the cutoff $\kappa_c = \pi/\Delta$ (a wavenumber here, not the von Kármán constant):

```math
\lvert\overline{S}\rvert^2 \approx 2\int_0^{\kappa_c}\kappa^2\,C\varepsilon^{2/3}\kappa^{-5/3}\,d\kappa = \frac32C\varepsilon^{2/3}\left(\frac{\pi}{\Delta}\right)^{4/3}
\quad\Longrightarrow\quad
C_s = \frac{1}{\pi}\left(\frac{2}{3C}\right)^{3/4} = 0.17
```

for $C = 1.5$. In channels and other shear flows a smaller value near $0.1$ works better. The model always drains energy and never returns any, although locally real eddies do. It does not vanish at a wall by itself, so it is damped there, or $C_s$ is computed from the resolved flow (the dynamic procedure of Germano and co-workers, 1991), or a model such as WALE is used, whose viscosity goes to zero at walls.

Eliminating the strain gives a handy estimate, $\nu_r = (C_s\Delta)^{4/3}\varepsilon^{1/3}$. For the water main in [Energy Cascade](./energy_cascade.md), with $\varepsilon = 0.63\ \text{W/kg}$, $C_s = 0.17$ and $\Delta = 2\ \text{mm}$, it gives $2.0\times10^{-5}\ \text{m}^2/\text{s}$, twenty times the viscosity of water. Halving $\Delta$ leaves a factor of 8. In the core of the flow the resolved eddies feel the model, not the fluid.

### Hybrids

A wing at flight Reynolds number has a thin attached boundary layer, too expensive for LES, and perhaps a large separated region, too difficult for RANS. **Detached-eddy simulation** (DES, 1997) does each where it fits. In the Spalart–Allmaras model the wall distance $d$ is replaced by

$$
\tilde{d} = \min(d,\ C_{DES}\Delta),
\qquad \Delta = \max(\Delta x, \Delta y, \Delta z),
\qquad C_{DES} = 0.65
$$

Near a wall $d$ is smaller and the model is unchanged. Far away the length is the cell size, destruction increases, $\nu_t$ falls, and the model acts like a subgrid model. The danger is that the switch depends on the grid. If the cells along the wall are finer than the boundary layer is thick, the outer layer goes into LES mode without having any resolved eddies. Stress is then missing, and the flow may separate for purely numerical reasons. Delayed DES (2006) shields attached layers from this.

## Worked Example: Inlet Values for a Duct

Air ($\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$) enters a duct of hydraulic diameter $D_h = 0.2\ \text{m}$ at $10\ \text{m/s}$ with an intensity of 5%. A common estimate of the eddy size in a duct is $\ell = 0.07D_h = 14\ \text{mm}$. Then

```math
k = \frac{3}{2}(0.05 \times 10)^2 = 0.375\ \text{m}^2/\text{s}^2,
\qquad
\varepsilon = C_\mu^{3/4}\,\frac{k^{3/2}}{\ell} = \frac{0.164 \times 0.230}{0.014} = 2.70\ \text{W/kg}
```

```math
\omega = \frac{\varepsilon}{\beta^\ast k} = 79.9\ \text{s}^{-1},
\qquad
\nu_t = \frac{k}{\omega} = 4.7\times10^{-3}\ \text{m}^2/\text{s},
\qquad
\frac{\nu_t}{\nu} = 313
```

The factor $C_\mu^{3/4}$ makes $\ell$ a mixing length: in the log layer it returns $\ell = \kappa y$. Some codes leave it out or define $\ell$ differently, so check the manual.

Is a ratio of 313 sensible? The friction velocity in such a duct is roughly 5% of the bulk velocity, $0.5\ \text{m/s}$, so $`\nu_t \approx 0.09\,\delta\,u_\tau = 0.09 \times 0.1 \times 0.5 = 4.5\times10^{-3}\ \text{m}^2/\text{s}`$ in the core. It agrees. In external aerodynamics the free stream is much calmer, and ratios of order 1 to 10 are usual. Using 313 there would drown the boundary layer in artificial turbulence. A quick test is to change the inlet values by a factor of two and see whether the answer cares.

## Choosing a Model

| Flow | Reasonable starting point | Watch out for |
| --- | --- | --- |
| Attached external aerodynamics | Spalart–Allmaras or SST | Location of transition, if the flow is not fully turbulent |
| Rising pressure, separation from a smooth surface | SST | All RANS models are uncertain for separation and reattachment |
| Ducts and equipment without strong swirl | Realizable $k$–$`\varepsilon`$ or SST | $y^+$ must suit the wall treatment |
| Strong swirl, curvature, corner flows | Reynolds stress model, or SST with curvature correction | Linear eddy-viscosity models miss these effects |
| Impinging jets, stagnation-point heating | SST or Reynolds stress model | Standard $k$–$`\varepsilon`$ overpredicts turbulence there |
| Jets, wakes, mixing layers | $k$–$`\varepsilon`$ family | Round and plane jets need different constants |
| Bluff bodies, unsteady loads, noise | Delayed DES or LES | Grid, time step, and averaging time |
| Partly laminar flow (small wings, turbines) | RANS with a transition model, or LES | Fully turbulent models ignore the laminar part |
| Physics of turbulence | DNS | Cost grows like $Re^3$ |

Start from the quantity you need. A mean pressure drop, a peak heat flux and a separation point put very different demands on a model. Estimate the scales next: $Re$, $\eta$, the layer thickness and the first-cell height, as in the examples of these notes. Make the mesh fit the wall treatment, and establish grid independence before comparing models, or the comparison is meaningless. Then run a second model. The spread between two reasonable models is a crude but honest measure of the uncertainty. Finally, compare with an experiment on a similar flow. No steady RANS model should be expected to predict something it was never calibrated for, such as transition or massive separation.

## Related Scripts

- [Turbulent Channel Closures](../../../scripts/algorithms/turbulent_channel_closures/): the solver behind the comparison of the four closures.
- [Model Spectrum of Turbulence](../../../scripts/plots/turbulence_model_spectrum/): the resolved energy of an LES and the cost of DNS.
- [Learned Mixing-Length Closure](../../../scripts/algorithms/learned_mixing_length_closure/): learns the near-wall damping of the mixing length from reference data, then tests the learned closure in a 1D RANS solver.
- [turbulent_flow](../../../scripts/plots/turbulent_flow/): the split of a signal into mean and fluctuation. RANS computes only the mean line; LES and DNS compute the fluctuations as well.
- [kelvin_helmholtz_instability](../../../scripts/simulations/kelvin_helmholtz_instability/): an unsteady shear-layer roll-up of the kind that LES and DES resolve and steady RANS averages away.
- [boundary_layer_velocity_profile](../../../scripts/plots/boundary_layer_velocity_profile/): a turbulent mean velocity profile, the kind of target a RANS model must reproduce.
- [Mean Pressure Coefficient Along Vehicle Centreline](../../../scripts/plots/mean_pressure_coefficient/): a mock validation figure of pressure along a vehicle, comparing "experimental" data with a "CFD SRS" (scale-resolving simulation) curve that under-predicts a separation plateau.
- [Reynolds Stress Conditioning](../../../scripts/algorithms/reynolds_stress_conditioning/): shows how a 1% error in a turbulence closure reaches the mean velocity of a channel flow, once when the Reynolds stress is inserted as a fixed source and once when the eddy viscosity carries the error.

## Exercises

**Exercise 1.** What value of $\sigma_\varepsilon$ would make the standard $k$–$`\varepsilon`$ model return $\kappa = 0.41$? What would you risk by changing it?

<details>
<summary>Answer</summary>

From $`\kappa^2 = \sigma_\varepsilon\sqrt{C_\mu}\,(C_{\varepsilon 2} - C_{\varepsilon 1})`$, $\sigma_\varepsilon = 0.41^2/(0.3 \times 0.48) = 1.17$. The constant also controls the diffusion of $\varepsilon$ in jets and wakes, so a better log law may be paid for with worse free shear flows. The constants are a compromise and should not be tuned one at a time.

</details>

**Exercise 2.** Derive the decay law of the 1988 $k$–$`\omega`$ model. If grid turbulence has $k = 0.5\ \text{m}^2/\text{s}^2$ and $\omega = 100\ \text{s}^{-1}$ at the inlet of a test section, how much is left after $0.5\ \text{s}$?

<details>
<summary>Answer</summary>

$d\omega/dt = -\beta\omega^2$ gives $\omega = \omega_0/(1 + \beta\omega_0t)$. Then $dk/dt = -\beta^\ast k\omega$ gives $`k = k_0(1 + \beta\omega_0t)^{-\beta^\ast/\beta}`$. With $\beta\omega_0t = 0.075 \times 100 \times 0.5 = 3.75$, $k = 0.5 \times 4.75^{-1.2} = 0.077\ \text{m}^2/\text{s}^2$, about 15%. Turbulence prescribed at an inlet far upstream decays before it reaches the body, a common cause of surprise in external aerodynamics.

</details>

**Exercise 3.** A wind tunnel has $U = 50\ \text{m/s}$, an intensity of 2% and $\ell = 10\ \text{mm}$. Compute $k$, $\varepsilon$, $\omega$ and $\nu_t/\nu$ for air. Would you use these values for a wing in free flight?

<details>
<summary>Answer</summary>

$k = 1.5 \times 1^2 = 1.5\ \text{m}^2/\text{s}^2$, $\varepsilon = 0.164 \times 1.837/0.01 = 30.2$ W/kg, $\omega = 30.2/(0.09 \times 1.5) = 224\ \text{s}^{-1}$ and $\nu_t = 6.7\times10^{-3}\ \text{m}^2/\text{s}$, so $\nu_t/\nu = 447$. No. The air at altitude is far calmer, and ratios of a few are appropriate.

</details>

**Exercise 4.** An LES of the atmospheric boundary layer uses $\Delta = 1\ \text{m}$ where $\varepsilon = 10^{-2}\ \text{W/kg}$. Estimate $\nu_r$ with $C_s = 0.173$ and compare it with the viscosity of air, $1.5\times10^{-5}\ \text{m}^2/\text{s}$.

<details>
<summary>Answer</summary>

$\nu_r = 0.173^{4/3} \times 0.01^{1/3} = 0.021\ \text{m}^2/\text{s}$, about 1400 times the molecular value. Atmospheric LES codes often leave the molecular viscosity out.

</details>

**Exercise 5.** A DES grid near a wing has cells of $50\ \text{mm}$ along the wall and a boundary layer $100\ \text{mm}$ thick. Where does the model switch to LES mode, and why is that bad?

<details>
<summary>Answer</summary>

LES mode begins at $d = 0.65 \times 50 = 32.5$ mm, so the outer two thirds of the attached layer are affected. Eddies there are at most about $100$ mm in size, and cells of $50$ mm cannot resolve them. The modeled stress drops without any resolved stress to replace it, friction falls, and the layer may separate too early. Delayed DES keeps the whole attached layer in RANS mode.

</details>

## References

- S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000. Chapters 10 to 13.
- D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.
- E. R. van Driest, "On turbulent flow near a wall", *Journal of the Aeronautical Sciences* 23, 1007–1011, 1956.
- B. E. Launder, D. B. Spalding, "The numerical computation of turbulent flows", *Computer Methods in Applied Mechanics and Engineering* 3, 269–289, 1974.
- P. R. Spalart, S. R. Allmaras, "A one-equation turbulence model for aerodynamic flows", AIAA Paper 92-0439, 1992.
- F. R. Menter, "Two-equation eddy-viscosity turbulence models for engineering applications", *AIAA Journal* 32, 1598–1605, 1994.
- H. Choi, P. Moin, "Grid-point requirements for large eddy simulation: Chapman's estimates revisited", *Physics of Fluids* 24, 011702, 2012.
- M. Lee, R. D. Moser, "Direct numerical simulation of turbulent channel flow up to $Re_\tau \approx 5200$", *Journal of Fluid Mechanics* 774, 395–415, 2015.
