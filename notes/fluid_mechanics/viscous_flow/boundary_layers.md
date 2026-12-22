# Boundary Layers

Air has so little viscosity that it is tempting to leave viscosity out altogether. Do that, and the theory predicts that a body moving steadily through air feels no drag at all. The mistake is not the size of the viscous forces in most of the flow, where they really are negligible. It is what happens at the surface: air touching a wall does not slide along it, it sticks. However thin the fluid, its speed has to climb from zero at the wall to the full stream speed, and it does so in a narrow strip called the **boundary layer**.

Ludwig Prandtl explained this in 1904. His idea was to split the flow in two. Outside the strip the fluid behaves as if it had no viscosity. Inside it, viscosity matters as much as inertia, but the strip is so thin that the equations become much simpler. This note derives how thin it is, solves the equations for a flat plate, and shows why a boundary layer sometimes lets go of the wall.

Throughout, $x$ runs along the wall from the leading edge, $y$ points away from it, and $u$ and $v$ are the velocities in those directions.

![Velocity in the laminar boundary layer over a flat plate, with its thickness growing like the square root of the distance](../../../scripts/algorithms/blasius_falkner_skan/boundary_layer_growth.png)

The picture is a computed solution, not a sketch. Note the axes: the plate is half a metre long, and the layer at its end is only about four millimetres thick.

## How Thick Is It?

Follow a parcel of fluid along the plate. At a distance $x$ from the leading edge it has been near the wall for a time of about $t = x/U_\infty$. During that time the retarding effect of the wall has been spreading outward by viscous diffusion, and diffusion with coefficient $\nu$ covers a distance of about $\sqrt{\nu t}$ in time $t$. So

$$
\delta \sim \sqrt{\nu t} = \sqrt{\frac{\nu x}{U_\infty}}
\qquad \text{or}
\qquad \frac{\delta}{x} \sim \frac{1}{\sqrt{Re_x}},
\qquad Re_x = \frac{U_\infty x}{\nu}
$$

The layer grows like the square root of the distance, and the larger the Reynolds number $Re_x$, the thinner it is in proportion to the plate. The exact solution below supplies the missing constant: the velocity reaches 99% of $U_\infty$ at

```math
\delta_{99} = 4.91\, \frac{x}{\sqrt{Re_x}}
```

**Example.** Air with $\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$ flows at $10\ \text{m/s}$ along a plate. At $x = 0.5\ \text{m}$,

$$
Re_x = \frac{10 \times 0.5}{1.5\times10^{-5}} = 3.33\times10^5,
\qquad \sqrt{Re_x} = 577,
\qquad \delta_{99} = \frac{4.91 \times 0.5}{577} = 4.3\ \text{mm}
$$

The slope of the velocity at the wall is therefore of order $10\ \text{m/s}$ per few millimetres, thousands per second. This is how a tiny viscosity produces a friction force that matters.

## Prandtl's Equations

Start from the steady, incompressible, two-dimensional [Navier–Stokes equations](../governing_equations/navier_stokes.md) and estimate the size of each term. Along the wall, things change over a length $L$; across the layer, over $\delta \ll L$.

**Continuity**, $\partial u/\partial x + \partial v/\partial y = 0$, requires $U_\infty/L \sim v/\delta$, so $`v \sim U_\infty\,\delta/L`$. The flow is almost parallel to the wall.

**Momentum along the wall** contains two viscous terms:

$$
\nu \frac{\partial^2 u}{\partial x^2} \sim \frac{\nu U_\infty}{L^2},
\qquad \nu \frac{\partial^2 u}{\partial y^2} \sim \frac{\nu U_\infty}{\delta^2}
$$

The first is smaller by the factor $(\delta/L)^2$, which is below $10^{-4}$ in the example. Drop it.

**Momentum across the wall** has only small terms in it, since $v$ is small. What remains is $\partial p/\partial y \approx 0$: the pressure does not change across the layer. It is imposed from outside, where [Bernoulli's equation](../inviscid_flow/bernoulli.md) for the outer speed $U_e(x)$ gives $`-\frac{1}{\rho}\frac{dp}{dx} = U_e\frac{dU_e}{dx}`$.

The result is the **boundary-layer equations**:

$$
\frac{\partial u}{\partial x} + \frac{\partial v}{\partial y} = 0,
\qquad u \frac{\partial u}{\partial x} + v \frac{\partial u}{\partial y} = U_e
\frac{dU_e}{dx} + \nu \frac{\partial^2 u}{\partial y^2}
$$

with $u = v = 0$ at the wall and $u \to U_e$ far from it. Two things have been gained. The pressure is no longer an unknown. And because the second derivative in $x$ has gone, the equations can be solved by marching downstream from the leading edge; nothing downstream is felt upstream.

## The Flat Plate: Blasius's Solution

For a flat plate the outer speed is constant, so the pressure term vanishes. The plate has no natural length to compare $x$ with, which suggests that the profiles at different $x$ are stretched copies of a single curve. If so, $u/U_\infty$ depends only on the height measured in units of the local thickness:

$$
\frac{u}{U_\infty} = f'(\eta),
\qquad \eta = y \sqrt{\frac{U_\infty}{\nu x}}
$$

Writing the unknown as a derivative $f'$ pays off at once, because integrating continuity then gives the other component:

```math
v = \frac12 \sqrt{\frac{\nu U_\infty}{x}}\,\left(\eta f' - f\right)
```

Insert both in the momentum equation. The pieces are

```math
\frac{\partial u}{\partial x} = -\frac{U_\infty \eta}{2x} f'',
\qquad \frac{\partial u}{\partial y} = U_\infty \sqrt{\frac{U_\infty}{\nu x}}\, f'',
\qquad \nu \frac{\partial^2 u}{\partial y^2} = \frac{U_\infty^2}{x} f'''
```

and the left-hand side becomes

$$
u \frac{\partial u}{\partial x} + v
\frac{\partial u}{\partial y} = \frac{U_\infty^2}{2x}\left[-\eta f' f'' + (\eta f' - f)
f''\right] = -\frac{U_\infty^2}{2x} f f''
$$

Every $x$ cancels, which confirms the guess, and one ordinary differential equation is left:

$$
f''' + \frac12 f f'' = 0,
\qquad f(0) = f'(0) = 0,
\qquad f'(\infty) = 1
$$

There is no formula for its solution, but computing it is easy. Two conditions are given at the wall and one far away. Guess the missing starting value $f''(0)$, integrate outward, look at where $f'$ ends up, and correct the guess. This *shooting method* finds $f''(0) = 0.3321$.

| $\eta$ | $0$ | $1$ | $2$ | $3$ | $4$ | $5$ |
| --- | --: | --: | --: | --: | --: | --: |
| $u/U_\infty$ | $0$ | $0.330$ | $0.630$ | $0.846$ | $0.956$ | $0.992$ |

![Three velocity profiles at different distances, and the same profiles collapsed onto one curve](../../../scripts/algorithms/blasius_falkner_skan/boundary_layer_similarity.png)

On the left, the profiles at three stations differ. On the right, the same data are plotted against $\eta$, and the points fall on a single curve. This is what *self-similar* means.

### Wall Friction

The shear stress at the wall follows from the slope there:

```math
\tau_w = \mu \left. \frac{\partial u}{\partial y}\right|_{y=0} = 0.332\,\rho U_\infty^2
\frac{1}{\sqrt{Re_x}},
\qquad C_f = \frac{\tau_w}{\frac12\rho U_\infty^2} = \frac{0.664}{\sqrt{Re_x}}
```

Friction is strongest at the leading edge, where the layer is thinnest. Averaging over a plate of length $L$ doubles the value at its end: $C_D = 1.328/\sqrt{Re_L}$.

In the example, with $\rho = 1.2\ \text{kg/m}^3$, $C_f = 0.664/577 = 1.15\times10^{-3}$ at $x = 0.5\ \text{m}$. The dynamic pressure is $\frac12(1.2)(10^2) = 60\ \text{Pa}$, so $\tau_w = 0.069\ \text{Pa}$. The drag on one side of a plate one metre wide is $60 \times 0.5 \times 2.30\times10^{-3} = 0.069\ \text{N}$, about the weight of a seven-gram letter.

## Three Kinds of Thickness

The 99% mark is easy to picture but arbitrary, and hard to measure because the profile approaches $U_\infty$ so gently. Two other thicknesses have a physical meaning.

The slowed fluid carries less volume than it would without the wall. The **displacement thickness** is the distance by which the wall would have to be moved outward, in a flow without viscosity, to lose the same amount:

```math
\delta^* = \int_0^\infty \left(1 - \frac{u}{U_e}\right) dy
```

It is the thickness the outer flow notices. The **momentum thickness** measures the lost momentum in the same way:

$$
\theta = \int_0^\infty \frac{u}{U_e}\left(1 - \frac{u}{U_e}\right) dy
$$

It is directly related to drag. For a flat plate, all the momentum missing at $x$ was removed by friction upstream, so the drag up to $x$ is $`\rho U_\infty^2\,\theta(x)`$ per unit width. For the Blasius layer,

|  | formula | at $x = 0.5\ \text{m}$ |
| --- | --- | --: |
| $\delta_{99}$ | $`4.91\,x/\sqrt{Re_x}`$ | $4.25\ \text{mm}$ |
| $`\delta^*`$ | $`1.721\,x/\sqrt{Re_x}`$ | $1.49\ \text{mm}$ |
| $\theta$ | $`0.664\,x/\sqrt{Re_x}`$ | $0.575\ \text{mm}$ |

As a check, $\rho U_\infty^2\theta = 120 \times 0.575\times10^{-3} = 0.069\ \text{N/m}$, the drag found above.

The ratio $`H = \delta^*/\theta`$ is the **shape factor**. It is $2.59$ here, about $1.3$ to $1.4$ for a turbulent layer, and it rises as a layer approaches separation, which makes it a useful warning sign.

### A Good Answer from a Rough Guess

Momentum balance gives a shortcut that avoids the differential equation. On a flat plate, friction is the only thing that changes the lost momentum, so

$$
\frac{d\theta}{dx} = \frac{C_f}{2}
$$

This holds for any profile, laminar or turbulent. Guess a plausible one, the parabola $u/U_\infty = 2s - s^2$ with $s = y/\delta$. Integration gives $\theta = \frac{2}{15}\delta$, and the slope at the wall gives $C_f = 4\nu/(U_\infty\delta)$. Then

```math
\frac{2}{15} \frac{d\delta}{dx} = \frac{2\nu}{U_\infty\delta} \quad\Longrightarrow\quad
\delta^2 = \frac{30\,\nu x}{U_\infty} \quad\Longrightarrow\quad
C_f = \frac{0.730}{\sqrt{Re_x}}
```

The exact constant is $0.664$. A one-line guess for the profile gets the friction within 10%. This *momentum-integral* method of von Kármán was the workhorse of boundary-layer design before computers, and fast airfoil codes still use refined versions of it.

## When the Layer Turns Turbulent

A laminar layer does not last. On a smooth plate in a quiet stream, small disturbances begin to grow, and somewhere around $Re_x \approx 5\times10^5$ the layer becomes turbulent. The number is a convention, not a constant of nature: roughness or a noisy stream can trigger transition much earlier, and careful experiments have delayed it beyond $3\times10^6$. At $10\ \text{m/s}$ in air, $5\times10^5$ means three quarters of a metre.

Eddies then carry fast fluid down to the wall and slow fluid away from it, far more effectively than molecular diffusion. The layer becomes thicker, but its profile becomes fuller, with high speed close to the wall and a much steeper slope at it. Two empirical formulas, based on the profile $u/U_\infty = (y/\delta)^{1/7}$, are good enough for estimates up to about $Re_x = 10^7$:

$$
\frac{\delta}{x} \approx \frac{0.37}{Re_x^{1/5}},
\qquad C_f \approx \frac{0.0592}{Re_x^{1/5}}
$$

![Thickness and friction coefficient of laminar and turbulent layers against Reynolds number](../../../scripts/algorithms/blasius_falkner_skan/boundary_layer_laminar_turbulent.png)

The solid parts show where each kind normally occurs. At the dashed line the friction jumps by a factor of about $4.6$.

Suppose the layer in our example were tripped at the leading edge by a strip of sandpaper. At $x = 0.5\ \text{m}$ it would be $14.5\ \text{mm}$ thick instead of $4.3\ \text{mm}$, and the friction coefficient would be $4.7\times10^{-3}$ instead of $1.15\times10^{-3}$: four times the friction. That is why gliders have such smooth wings.

## Separation

So far the pressure was constant. Along a curved body it is not. Over the rear of a wing or a car the outer flow slows down, and by Bernoulli the pressure rises in the direction of flow. This is an **adverse pressure gradient**. Fluid in the outer stream has plenty of momentum to push against it. Fluid next to the wall has almost none, and it feels the same pressure.

What happens at the wall can be read off the momentum equation. At $y = 0$ both velocities vanish, so

$$
\mu \left. \frac{\partial^2 u}{\partial y^2}\right|_{y=0} = \frac{dp}{dx}
$$

When the pressure rises, the profile must curve the other way at the wall. It becomes S-shaped, and the slope at the wall falls. If the gradient is strong enough, the slope reaches zero. That is the point of **separation**: beyond it the fluid near the wall runs backward, and the boundary layer leaves the surface.

The similarity method extends to this case. If the outer speed follows a power law, $U_e \propto x^m$, the same steps lead to the **Falkner–Skan equation**

$$
f''' + \frac{m+1}{2} f f'' + m\left(1 - f'^2\right) = 0
$$

with the pressure falling along the wall for $m > 0$ and rising for $m < 0$.

![Falkner–Skan velocity profiles and their slopes for falling, constant and rising pressure](../../../scripts/algorithms/blasius_falkner_skan/boundary_layer_pressure_gradient.png)

Follow the curves in the right panel down to $\eta = 0$, where they show the wall shear. It is $0.757$ for $m = 1/3$, $0.332$ for the flat plate, $0.183$ for $m = -0.06$, and practically zero at $m = -0.0904$. A laminar layer separates when the outer speed drops merely like $x^{-0.09}$. It has very little resistance to rising pressure.

A turbulent layer lasts much longer, because its eddies keep bringing fresh momentum to the wall. Hence a paradox: although turbulence raises friction, it can lower the total [drag](./drag.md) of a blunt body by keeping the flow attached and the wake narrow. The dimples of a golf ball are there to make the layer turbulent.

The boundary-layer equations themselves break down at separation, because the layer is no longer thin and the outer flow no longer decides the pressure alone. From there on the full Navier–Stokes equations are needed.

## What This Means for a CFD Mesh

The boundary layer sets the finest scale a mesh has to resolve. Near a turbulent wall the relevant length is $\nu/u_\tau$, where $u_\tau = \sqrt{\tau_w/\rho} = U_\infty\sqrt{C_f/2}$ is the friction velocity, and distances are quoted as $`y^+ = y\,u_\tau/\nu`$. A simulation that resolves the layer down to the wall needs its first point near $y^+ = 1$.

Estimate this for a car at $30\ \text{m/s}$, one metre behind the front:

$$
Re_x = \frac{30 \times 1}{1.5\times10^{-5}} = 2\times10^6,
\qquad C_f = \frac{0.0592}{(2\times10^6)^{1/5}} = 3.25\times10^{-3}
$$

$$
u_\tau = 30 \sqrt{\frac{3.25\times10^{-3}}{2}} = 1.21\ \text{m/s},
\qquad y = \frac{\nu}{u_\tau} = \frac{1.5\times10^{-5}}{1.21} = 12\ \mu \text{m}
$$

The first point sits twelve micrometres from the paint, while the layer itself is about $20\ \text{mm}$ thick. Cells near the wall are therefore made very flat and grow by a fixed ratio away from it. With a ratio of $1.2$ and a first layer of $12\ \mu\text{m}$, it takes 32 layers to cover the $20\ \text{mm}$. When that is too expensive, *wall functions* bridge the innermost part with an empirical law, and the first point can be placed at $y^+$ of 30 or more.

## Related Scripts

- [Backward-Facing Step Flow (SIMPLE Algorithm)](../../../scripts/simulations/backward_facing_step_simple/): solves steady 2D laminar incompressible flow over a backward-facing step with the finite volume method and the SIMPLE pressure–velocity coupling algorithm.
- [Flow Separation in a Boundary Layer](../../../scripts/plots/flow_separation_boundary_layer/): draws a schematic of boundary-layer separation: an attached layer that thickens downstream, a separation point, and a recirculation region under the separated shear layer.
- [Generating Synthetic Data for Boundary Layer Simulation](../../../scripts/plots/boundary_layer_problem/): generates noisy synthetic velocity samples across a boundary layer from a simple square-root profile, saves them to a CSV file and plots them against the wall-normal distance.
- [Laminar vs. Turbulent Boundary Layer Profiles](../../../scripts/plots/laminar_vs_turbulent_boundary_layer/): plots normalised laminar and turbulent boundary-layer velocity profiles on the same axes to show how much fuller the turbulent profile is.
- [Mean Pressure Coefficient Along Vehicle Centreline](../../../scripts/plots/mean_pressure_coefficient/): plots a mock validation figure of mean pressure coefficient $C_P$ against streamwise position, comparing "experimental" data with a "CFD SRS" (scale-resolving simulation) curve that under-predicts a separation plateau.
- [Steady and Unsteady Pathlines Around a Cylinder with Vortex Shedding](../../../scripts/simulations/steady_and_unsteady_pathlines_with_vortex_shedding/): compares streamlines and particle pathlines for steady potential flow past a cylinder with circulation and for an unsteady version of the same flow with a kinematic vortex-shedding model.
- [Turbulent Boundary Layer Velocity Profile](../../../scripts/plots/boundary_layer_velocity_profile/): plots the one-seventh power-law velocity profile of a turbulent boundary layer in normalised form, $u/U_\infty$ against $y/\delta$.
- [Velocity Layers and Viscosity](../../../scripts/plots/velocity_layers_viscosity/): illustrates Newton's law of viscosity with sliding layers, the start-up of flow between two plates, the flow curves of non-Newtonian fluids, and the effect of temperature.
- [Reynolds Numbers of Flyers](../../../scripts/plots/airplane_reynolds_number_scale/): computes the chord Reynolds number $Re_c = Vc/\nu$ of fourteen flyers, from a fruit fly to an airliner at cruise, and draws them on one logarithmic axis next to the flat-plate skin-friction laws for laminar, turbulent and transitional boundary layers.
- [Blasius and Falkner–Skan Boundary Layers](../../../scripts/algorithms/blasius_falkner_skan/): Solves the laminar boundary-layer equations by similarity: the flat plate (Blasius) and outer flows with a pressure gradient (Falkner–Skan), up to the point of separation.
- [Exact Solutions of the Navier–Stokes Equations](../../../scripts/algorithms/exact_navier_stokes_solutions/): Evaluates four exact solutions of the incompressible Navier–Stokes equations: Couette and Poiseuille flow between plates, the wall set suddenly in motion, and the start-up of channel flow.
- [PINN for a 1D Boundary Layer](../../../scripts/algorithms/pinn_boundary_layer/): trains a physics-informed neural network (PINN) on the steady advection–diffusion problem $\varepsilon u'' - u' = 0$, $u(0) = 0$, $u(1) = 1$, whose solution has a boundary layer of width about $\varepsilon$ at $x = 1$.

## Exercises

**Exercise 1.** Water ($\nu = 10^{-6}\ \text{m}^2/\text{s}$, $\rho = 1000\ \text{kg/m}^3$) flows at $1\ \text{m/s}$ along a smooth plate. Find the thickness $\delta_{99}$ and the wall shear stress $0.3\ \text{m}$ from the leading edge. Is the layer laminar there?

<details>
<summary>Answer</summary>

$Re_x = 1 \times 0.3/10^{-6} = 3\times10^5$, below $5\times10^5$, so the layer is laminar on a smooth plate. With $\sqrt{Re_x} = 547.7$, $\delta_{99} = 4.91 \times 0.3/547.7 = 2.69$ mm. The friction coefficient is $C_f = 0.664/547.7 = 1.21\times10^{-3}$, and $\tau_w = 500 \times 1.21\times10^{-3} = 0.61$ Pa.

</details>

**Exercise 2.** Repeat the momentum-integral calculation with an even cruder profile, the straight line $u/U_\infty = y/\delta$. How far off is the friction coefficient?

<details>
<summary>Answer</summary>

The line gives $`\theta = \int_0^\delta s(1 - s)\,dy = \delta/6`$ and $C_f = 2\nu/(U_\infty\delta)$. Then

```math
\frac16 \frac{d\delta}{dx} = \frac{\nu}{U_\infty\delta} \quad\Longrightarrow\quad
\delta^2 = \frac{12\,\nu x}{U_\infty} \quad\Longrightarrow\quad
C_f = \frac{0.577}{\sqrt{Re_x}}
```

which is 13% below the exact $0.664$. The method is forgiving because it needs the profile only through an integral and one slope.

</details>

**Exercise 3.** The wind speed over a plate doubles. By what factor does its friction drag grow if the layer is laminar throughout, and if it is turbulent throughout?

<details>
<summary>Answer</summary>

Drag is proportional to $U_\infty^2 C_D$. In the laminar case $C_D \propto U_\infty^{-1/2}$, so the drag grows like $U_\infty^{3/2}$, a factor of $2.83$. In the turbulent case $C_D \propto U_\infty^{-1/5}$, so it grows like $U_\infty^{9/5}$, a factor of $3.48$. Neither gives the factor of four of a constant drag coefficient.

</details>

**Exercise 4.** Estimate the height of $y^+ = 1$ on a wind-turbine blade section at $70\ \text{m/s}$ in air, $0.5\ \text{m}$ behind the leading edge.

<details>
<summary>Answer</summary>

$Re_x = 70 \times 0.5/1.5\times10^{-5} = 2.33\times10^6$ and $C_f = 0.0592/(2.33\times10^6)^{1/5} = 3.15\times10^{-3}$. Hence $`u_\tau = 70\sqrt{3.15\times10^{-3}/2} = 2.78`$ m/s and $`y = \nu/u_\tau = 5.4\times10^{-6}`$ m, about five micrometres.

</details>

## References

- H. Schlichting, K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017.
- F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006.
- H. Blasius, "Grenzschichten in Flüssigkeiten mit kleiner Reibung", *Zeitschrift für Mathematik und Physik* 56, 1–37, 1908.
