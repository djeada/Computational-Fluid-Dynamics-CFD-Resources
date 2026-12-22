# Turbulence Modeling in CFD

You want to know the friction on the flat floor of a delivery van, 4 m long, at 30 m/s. The geometry could not be simpler. You choose a turbulence model from a menu, make a mesh, press the button and get a number. It may be right, or it may be too small by a factor of two, and nothing on the screen gives the slightest hint which one it is.

What decides is mostly not the model. It is the height of the first cell at the wall, whether that height suits the wall treatment, and two numbers typed into a form for the inlet. This note is about these decisions. Where the models come from, their equations and constants, is told in [Turbulence Modeling](../../fluid_mechanics/turbulence/modeling.md). Why averaging leads to unknown stresses is in [RANS Equations](../../fluid_mechanics/turbulence/rans_equations.md).

## What the Solver Sees

Most models are built on one idea: turbulent eddies mix momentum like molecules do, only much more strongly. The unknown stresses are expressed through an **eddy viscosity** $\nu_t$. To the solver this is good news. The momentum equation looks as it does for laminar flow, with $\nu$ replaced by $\nu + \nu_t$, and the discretization and the coupling to the pressure stay as they are.

The eddy viscosity has to come from somewhere, and that is where the models differ. Spalart–Allmaras (SA) solves one additional transport equation. The $k$–$`\varepsilon`$ and $k$–$`\omega`$ families, including SST, solve two: one for the turbulent kinetic energy $k$, one for a quantity that fixes the size or the lifetime of the eddies. Then, for example, $\nu_t = k/\omega$. In compressible flow the averages are weighted with density (Favre averages), which keeps the equations in the same form.

## How Much Turbulence to Compute

Before choosing a model, choose how much of the turbulence is left to it.

| Approach | Computed | Modeled | Typical use |
| --- | --- | --- | --- |
| RANS | The mean flow | All eddies | Mean forces, pressure drop, heat transfer, many design variants |
| Unsteady RANS | The mean flow and slow, regular motions | All turbulent eddies | Vortex shedding with a clear period |
| Detached-eddy simulation (DES) | Large eddies in the wake | Eddies in attached boundary layers | Bluff bodies, landing gear, fluctuating loads |
| Wall-modeled LES | Large eddies outside the wall layer | Small eddies and the wall layer | High Reynolds number where RANS fails |
| Wall-resolved LES | Large eddies everywhere | Small eddies | Transition, noise, moderate Reynolds number |
| DNS | Everything | Nothing | Research |

Begin with the question that has to be answered. If it contains the word "mean", start with RANS. If it is about noise, vibration or gusts, no RANS model can answer it, since it removes exactly what is asked for. What a change of row costs is estimated below.

Within RANS, SA and SST are good starting points for flow around bodies, and realizable $k$–$`\varepsilon`$ or SST for flow through ducts and equipment. A [table by type of flow](../../fluid_mechanics/turbulence/modeling.md#choosing-a-model) is in the sibling note. The choice of model deserves a second thought when the flow separates from a smooth surface, swirls strongly, or is partly laminar. For the van floor any of them will do. For the van's wake none will do very well.

## The First Cell

At the wall the velocity goes to zero, and it does so within a remarkably thin layer. Distance and velocity there are measured with the **friction velocity** $u_\tau = \sqrt{\tau_w/\rho}$, formed from the wall stress $\tau_w$:

$$
y^+ = \frac{yu_\tau}{\nu},
\qquad u^+ = \frac{U}{u_\tau}
$$

Up to about $y^+ = 5$ viscosity rules and $u^+ = y^+$. Beyond $y^+ \approx 30$ the profile is logarithmic,

$$
u^+ = \frac1\kappa\ln y^+ + B,
\qquad \kappa = 0.41,
\qquad B \approx 5
$$

The range in between is the **buffer layer**, where neither formula holds.

A solver knows the velocity $U_P$ in the centre of the first cell, at a distance $y_P$. It needs the wall stress. There are two ways to get it.

**Resolve the wall.** Assume a straight line between the wall and the cell centre, $\tau_w = \mu U_P/y_P$. This is right if the cell centre lies in the viscous layer.

**Bridge it.** Assume that the cell centre lies in the logarithmic range and solve the logarithmic law for $u_\tau$. This is a **wall function**.

What if the assumption is wrong?

![Wall stress reported by the two wall treatments, relative to the true value, against y+ of the first cell centre](../../../scripts/algorithms/turbulence_model_setup/wall_stress_against_y_plus.png)

The figure takes a complete velocity profile that covers all three ranges (Spalding's formula) and applies both treatments at various distances. The straight line is excellent up to $y^+ = 3$, loses 3% at 5, 17% at 10 and 58% at 30. The wall function is good above 30 and fails below. In the middle of the buffer layer even the better of the two is off by a quarter. This is the hidden factor of two from the introduction, and it is a matter of geometry, not of the model.

Many codes now offer automatic treatments, which blend the two. They soften the failure in the buffer layer but do not remove it.

### The Van Floor by Hand

The height of the first cell has to be chosen before the run, but $u_\tau$ comes out of the run. So estimate it from the friction on a flat plate.

- Reynolds number: $Re_x = 30\times4/(1.5\times10^{-5}) = 8\times10^6$.
- Friction coefficient: $`C_f = 0.0576\,Re_x^{-1/5} = 0.0576/24.0 = 0.0024`$.
- Friction velocity: $u_\tau = U\sqrt{C_f/2} = 30\times0.0346 = 1.04$ m/s.
- Viscous length: $\nu/u_\tau = 0.0144$ mm. This is $y^+ = 1$.
- Boundary layer thickness: $`\delta = 0.37x\,Re_x^{-1/5} = 62`$ mm.

To place the cell centre at $y^+ = 1$ the first cell must be $h_1 = 0.029$ mm high, less than half the thickness of a hair. For a wall function with the centre at $y^+ = 50$ it is $1.44$ mm.

From there the cells may grow, each by a factor $G$. The total height of $n$ layers is $h_1(G^n - 1)/(G - 1)$. Setting this equal to $\delta$ and solving for $n$ with $G = 1.2$:

```math
n = \frac{\ln\left(1 + 0.2\,\delta/h_1\right)}{\ln1.2} = \frac{\ln427}{\ln1.2} = 33.2
```

so 34 layers, against 13 for the wall function.

![Height of the stack of cells against the number of layers for the two wall treatments](../../../scripts/algorithms/turbulence_model_setup/layer_stack.png)

The two lines are parallel, 21 layers apart. This is the entire additional cost of resolving the wall, and it grows only with the logarithm of the Reynolds number. If the budget allows, resolve. Wall functions assume a boundary layer in equilibrium, with a logarithmic range. Near separation and reattachment, in strong pressure gradients and for heat transfer the assumption is poor.

After the run plot $y^+$ on all walls. The estimate was for a flat plate, and at corners and stagnation points the friction is very different. A wall function has a further trap. Refining the mesh in a grid study moves the first cell from the logarithmic range into the buffer layer, and the result becomes worse. Keep the first cell and refine the rest, or resolve the wall.

One detail concerns separation, where $\tau_w$ and with it $u_\tau$ go to zero and the formulas divide by zero. Codes therefore form the velocity scale from the kinetic energy in the first cell, $u^\ast = C_\mu^{1/4}k_P^{1/2}$ with $C_\mu = 0.09$ (Launder and Spalding, 1974). In equilibrium this equals $u_\tau$, and at separation it stays finite. The practical side of building the layers is in [Boundary-Layer Meshing](../../../practice/mesh_generation/boundary_layers.md).

## What Comes In

A two-equation model wants two numbers at the inlet. The first is easy. The **turbulence intensity** $I$ is the ratio of the fluctuating velocity to the mean velocity, about 5% in a duct and below 1% in a calm air stream, and

$$
k = \tfrac32(IU)^2
$$

The second is a length or, equivalently, a ratio $\nu_t/\nu$. For a duct, a length of 7% of its diameter works well, with a ratio of several hundred ([worked example](../../fluid_mechanics/turbulence/modeling.md#worked-example-inlet-values-for-a-duct)). For a free stream, textbooks recommend a ratio between 1 and 10. For SA the usual choice is $\tilde\nu/\nu$ between 3 and 5, which means "fully turbulent".

Then something happens that surprises many users. In a uniform stream nothing produces turbulence, so it dies on its way to the body. In the $k$–$`\omega`$ model without shear

$$
U \frac{d\omega}{dx} = -\beta\omega^2,
\qquad U \frac{dk}{dx} = -\beta^\ast k\omega
$$

with $\beta = 0.0828$ and $\beta^\ast = 0.09$ (the outer constants of SST). The first equation is solved by $\omega = \omega_0/g$ with $g = 1 + \beta\omega_0x/U$, and the second then gives

```math
k = k_0\, g^{-\beta^\ast/\beta} = k_0\, g^{-1.09}
```

Suppose the inlet lies 10 m in front of the van, with $`I = 1\%`$ and $\nu_t/\nu = 10$. Then $k_0 = 1.5\times0.3^2 = 0.135\ \text{m}^2/\text{s}^2$ and $\omega_0 = k_0/\nu_t = 0.135/(1.5\times10^{-4}) = 900\ \text{s}^{-1}$. At the van $g = 1 + 0.0828\times900\times10/30 = 25.8$ and $k = 0.135/34.3 = 0.0039$. The intensity there is $`\sqrt{2k/3}/U = 0.17\%`$ and not 1%.

![Decay of the turbulence intensity between the inlet and the body for three eddy viscosity ratios](../../../scripts/algorithms/turbulence_model_setup/inlet_turbulence_decay.png)

The three curves start with the same intensity. A small ratio $\nu_t/\nu$ means small eddies, and small eddies die quickly. For the flow around the van this may not matter much. For heat transfer at a stagnation point or for a transition model, which reacts to exactly this intensity, it decides the result.

So specify the intensity at the *body* and compute back to the inlet, or bring the inlet closer, or use a code option that keeps the free-stream values constant. In any case repeat one run with doubled inlet values and see whether the answer moves.

## Keeping the Equations Alive

The model equations are transport equations with large sources, and their unknowns must stay positive. A negative $k$ has no square root and a negative $\nu_t$ makes the flow equation run backward in time. Discretization errors can easily cause both.

Consider the decay term, $dk/dt = -\beta^\ast\omega k$, with a time step of $\Delta t = 0.031$ s and $\omega = 900\ \text{s}^{-1}$, so $\beta^\ast\omega\Delta t = 2.5$. If the term is evaluated with the old value, $k^{new} = k(1 - 2.5) = -1.5k$. If it is evaluated with the new one, $k^{new} = k/(1 + 2.5) = 0.29k$. The second can never become negative. That is the rule for all destruction terms: write them as $`-(\dots)\,k^{new}`$ and put them on the diagonal of the matrix, where they also help the linear solver. Production terms are positive and stay on the right-hand side.

Two more habits follow from the same concern. The convection of the turbulence variables is discretized with a scheme that creates no new minima, upwind or a limited one ([Convection Schemes](../fvm/convection_schemes.md)). And the changes are under-relaxed, with factors of 0.5 to 0.8 in steady runs. Near stagnation points most codes also limit the production of $k$, to ten times its dissipation in the case of SST, because eddy-viscosity models exaggerate it there.

When a run with a turbulence model diverges, look for the largest $\nu_t/\nu$ in the field. Values of $10^5$ in a corner of the domain usually point to a poor cell, a boundary through which fluid flows back in, or an absurd inlet value.

## When the Eddies Are to Be Computed

Changing from RANS to LES is not a change of a menu entry. Take the van floor again, 4 m long and say 1.8 m wide.

**Mesh.** Near the wall the energetic eddies are streaks, whose size is fixed in viscous lengths. To resolve them one needs roughly $\Delta x^+ = 60$ in the flow direction and $\Delta z^+ = 20$ across, with $y^+ = 1$ at the wall. With $\nu/u_\tau = 0.0144$ mm these are cells of $0.87\times0.29$ mm. One layer of them on the floor contains $4600\times6200 = 29$ million cells. A RANS mesh gets by with cells of $20\times20$ mm, or 18,000 per layer.

**Time step.** Fluid should not cross more than about one cell per step, so $\Delta t = 0.87\ \text{mm}/30\ \text{m/s} = 29\ \mu\text{s}$.

**Duration.** The mean has to be computed from the fluctuating solution. The van passes its own length in $0.13$ s. Ten such times, a modest sample, take $1.3$ s or 46,000 steps.

This is why the boundary layer is so often left to a model. With a wall model the cells scale with the thickness $\delta$ instead of $\nu/u_\tau$. With DES the attached layer is left to RANS entirely, and eddies are computed only in the wake. The trap of DES is a mesh that is too fine along the wall, which switches the model to LES inside the boundary layer without there being any eddies. The delayed version (DDES, Spalart et al., 2006) avoids it in most cases.

LES also changes what is a good numerical scheme. The upwind scheme that keeps RANS stable drains more energy from the eddies than the subgrid model does. Central schemes or schemes with very little dissipation are the rule. And the inflow needs eddies, not just a value of $k$: they have to be synthesized or taken from a separate calculation.

## Before You Believe the Result

1. Is $y^+$ on all walls in the range that the wall treatment expects?
2. Does the boundary layer contain at least ten to fifteen cells, and more if the wall is resolved?
3. Is $\nu_t/\nu$ plausible everywhere: hundreds to thousands in ducts and wakes, small in the free stream?
4. Is the result independent of the mesh? Comparing models on a mesh that is too coarse compares errors ([Verification and Validation](./verification_and_validation.md)).
5. Does the answer survive doubled inlet values and a second model? The spread between two reasonable models is a crude estimate of what the modeling costs in accuracy.

## Related Scripts

- [Turbulent Flow: Reynolds Decomposition](../../../scripts/plots/turbulent_flow/): splits a synthetic velocity signal into its time mean and fluctuation, following the Reynolds decomposition used in turbulence modelling.
- [Learned Mixing-Length Closure](../../../scripts/algorithms/learned_mixing_length_closure/): learns a near-wall correction to Prandtl's mixing length from reference velocity data, then inserts the learned closure into a 1D RANS solver to check whether a good fit to the closure data also gives a good velocity profile.
- [Laminar vs Turbulent Pipe Flow](../../../scripts/plots/laminar_vs_turbulent_pipe/): plots laminar and turbulent velocity profiles of pipe flow at the same flow rate to show how much flatter the turbulent profile is, and the share of the flow that each carries inside a given radius.
- [Laminar vs. Turbulent Boundary Layer Profiles](../../../scripts/plots/laminar_vs_turbulent_boundary_layer/): plots normalised laminar and turbulent boundary-layer velocity profiles on the same axes to show how much fuller the turbulent profile is.
- [Time-Averaged Velocity Field](../../../scripts/plots/time_averaged_velocity_field/): generates a synthetic noisy longitudinal velocity field on a $200 \times 60$ grid and compares it with its mean field, the first step of a Reynolds decomposition.
- [Mean Pressure Coefficient Along Vehicle Centreline](../../../scripts/plots/mean_pressure_coefficient/): plots a mock validation figure of mean pressure coefficient $C_P$ against streamwise position, comparing "experimental" data with a "CFD SRS" (scale-resolving simulation) curve that under-predicts a separation plateau.
- [Mean Velocity Magnitude: Experiment vs CFD Comparison](../../../scripts/plots/mean_velocity_magnitude/): plots a mock experimental profile and a mock CFD scale-resolving simulation (SRS) profile of the normalised mean velocity magnitude $|U|/U_0$ along an under-body centreline.
- [Turbulence Model Setup](../../../scripts/algorithms/turbulence_model_setup/): computes the numbers needed before a turbulence model is switched on: first-cell height, number of prism layers, inlet values and their decay.

## Exercises

**Exercise 1.** Water ($\nu = 10^{-6}\ \text{m}^2/\text{s}$) flows at 5 m/s along a hull 10 m long. Estimate $C_f$, $u_\tau$ and the first-cell height for $y^+ = 1$ at the cell centre at the stern. The formula for $C_f$ is meant for $Re < 10^7$; comment.

<details>
<summary>Answer</summary>

$Re = 5\times10^7$, $C_f = 0.0576/34.7 = 0.00166$, $u_\tau = 5\sqrt{0.00083} = 0.144$ m/s, $\nu/u_\tau = 0.0069$ mm, and so $h_1 = 0.014$ mm.

The simple formula gives values that are too low at this Reynolds number, by 10% to 20%. For choosing a mesh this is no concern, since $u_\tau$ is affected by half of that. Check $y^+$ after the run.

</details>

**Exercise 2.** The inlet is 10 m upstream of the van and $U = 30$ m/s. At the van you want an intensity of 0.5% with $\nu_t/\nu = 10$. Is this possible?

<details>
<summary>Answer</summary>

At the van $k = 1.5\times0.15^2 = 0.03375\ \text{m}^2/\text{s}^2$ and $\omega = k/(1.5\times10^{-4}) = 225\ \text{s}^{-1}$.

Going back, $\omega_0 = \omega/(1 - \beta\omega x/U)$. But $\beta\omega x/U = 0.0828\times225/3 = 6.2 > 1$, so there is no solution. Even infinitely strong turbulence of this kind would have decayed further by then.

The largest possible $\omega$ at the van is $U/(\beta x) = 36\ \text{s}^{-1}$, so $\nu_t/\nu$ must be above 62. Otherwise bring the inlet to less than 1.6 m, or keep the free-stream values constant artificially.

</details>

**Exercise 3.** A colleague refines a wall-function mesh by a factor of 2 in all directions, three times. The first cell centre starts at $y^+ = 60$. What will the grid study show?

<details>
<summary>Answer</summary>

The cell centre goes to 30, 15 and 7.5. The first refinement is still acceptable. Then the wall function is used in the buffer layer, where it reports a wall stress that is too low by roughly a fifth and then by almost half.

The friction will seem to converge at first and then drift away. The grid is not the cause. The model is being changed under way.

</details>

**Exercise 4.** Repeat the estimate of 34 layers with a growth factor of 1.1 and of 1.4. What speaks against 1.4?

<details>
<summary>Answer</summary>

$\delta/h_1 = 61.6/0.0289 = 2130$. For $G = 1.1$: $\ln(1 + 213)/\ln1.1 = 56.3$, so 57 layers. For $G = 1.4$: $\ln(1 + 853)/\ln1.4 = 20.1$, so 21 layers.

With 1.4 the outermost cell is 24 mm high, 40% of the boundary layer. The outer part of the profile would be described by two or three cells, and the truncation error grows with the jump in cell size.

</details>

**Exercise 5.** In a $k$–$`\omega`$ run a cell has $k = 0.2$, $\omega = 50\ \text{s}^{-1}$ and production $P = 3\ \text{m}^2/\text{s}^3$. Advance $dk/dt = P - \beta^\ast\omega k$ by $\Delta t = 0.5$ s with explicit and with implicit destruction. What is the steady value?

<details>
<summary>Answer</summary>

$\beta^\ast\omega = 4.5\ \text{s}^{-1}$. Explicit: $`0.2 + 0.5\,(3 - 0.9) = 1.25`$. Implicit: $(0.2 + 1.5)/(1 + 2.25) = 0.523$.

The steady value is $3/4.5 = 0.667$. The explicit step overshoots it by almost a factor of two, and the next one gives $`1.25 + 0.5\,(3 - 5.625) = -0.06`$, a negative energy. The implicit value approaches the steady one from below and stays positive.

</details>

## References

- Pope, S. B. *Turbulent Flows*. Cambridge University Press, 2000.
- Wilcox, D. C. *Turbulence Modeling for CFD*, 3rd ed. DCW Industries, 2006.
- Launder, B. E., and Spalding, D. B. "The numerical computation of turbulent flows." *Computer Methods in Applied Mechanics and Engineering*, 3(2), 269–289, 1974.
- Spalart, P. R., and Allmaras, S. R. "A one-equation turbulence model for aerodynamic flows." AIAA Paper 92-0439, 1992.
- Menter, F. R. "Two-equation eddy-viscosity turbulence models for engineering applications." *AIAA Journal*, 32(8), 1598–1605, 1994.
- Smagorinsky, J. "General circulation experiments with the primitive equations. I. The basic experiment." *Monthly Weather Review*, 91(3), 99–164, 1963.
- Germano, M., Piomelli, U., Moin, P., and Cabot, W. H. "A dynamic subgrid-scale eddy viscosity model." *Physics of Fluids A*, 3(7), 1760–1765, 1991.
- Spalart, P. R., Deck, S., Shur, M. L., Squires, K. D., Strelets, M. Kh., and Travin, A. "A new version of detached-eddy simulation, resistant to ambiguous grid densities." *Theoretical and Computational Fluid Dynamics*, 20(3), 181–195, 2006.
- Moser, R. D., Kim, J., and Mansour, N. N. "Direct numerical simulation of turbulent channel flow up to $Re_\tau = 590$." *Physics of Fluids*, 11(4), 943–945, 1999.
- Choi, H., and Moin, P. "Grid-point requirements for large eddy simulation: Chapman's estimates revisited." *Physics of Fluids*, 24(1), 011702, 2012.
