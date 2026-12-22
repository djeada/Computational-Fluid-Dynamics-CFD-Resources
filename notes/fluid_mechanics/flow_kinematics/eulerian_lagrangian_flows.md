# Eulerian and Lagrangian Descriptions

There are two ways to measure the temperature of the wind. You can fix a thermometer to a mast and read it as the air goes by. Or you can hang it from a balloon and let it drift. Both instruments work perfectly, and they will disagree: one may show the air cooling while the other shows it warming, at the same place and the same time.

The mast gives the **Eulerian** description, which records what happens at fixed points. The balloon gives the **Lagrangian** description, which follows individual parcels of fluid. The laws of mechanics are about parcels. Measurements and most computer codes are about points. This note shows how to translate from one to the other.

## Two Descriptions of One Flow

In the Eulerian description the velocity is a field, $\vec{v}(\vec{x}, t)$. You name a place and a time, and it tells you how fast the fluid that happens to be there is moving. Pressure, density and temperature are fields as well. The coordinates $\vec x$ are just labels of places, and they do not move.

In the Lagrangian description each parcel gets a name, usually the position $\vec{X}_0$ it had at the start, and its position $\vec{X}(t)$ is the unknown. The two are connected by a simple statement: a parcel moves with the velocity of the field at the place where it is,

$$
\frac{d\vec{X}}{dt} = \vec{v}\left(\vec{X}(t), t\right),
\qquad \vec{X}(0) = \vec{X}_0
$$

If the field is known, solving this ordinary differential equation gives the path of every parcel.

![Double gyre flow: velocity arrows at fixed points on the left, paths of twenty particles on the right](../../../scripts/plots/eulerian_lagrangian_flows/eulerian_lagrangian_flows.png)

Both panels show the same flow, two vortices side by side in a box, whose dividing line swings back and forth. The left panel is Eulerian: an orderly pattern of arrows, given by a short formula. The right panel is Lagrangian: the paths of twenty parcels over five periods, blue for those that began in the left half and orange for the right. The paths are tangled, and some cross from one side to the other. A simple velocity field can produce very complicated motion. The [simulation of the same flow](../../../scripts/simulations/double_gyre_chaotic_mixing/) shows how it stirs a dye.

## The Rate of Change Seen by a Parcel

Let $T(\vec x, t)$ be the temperature field. A parcel at $\vec{X}(t)$ reads $T(\vec{X}(t), t)$, and this changes for two reasons: the field changes with time, and the parcel moves to another place. The chain rule adds both:

$$
\frac{d}{dt}T(\vec{X}(t), t) = \frac{\partial T}{\partial t} + \frac{dX}{dt}
\frac{\partial T}{\partial x} + \frac{dY}{dt} \frac{\partial T}{\partial y} +
\frac{dZ}{dt} \frac{\partial T}{\partial z}
$$

The derivatives of the position are the components of the velocity. The result is called the **material derivative** and has its own symbol:

$$
\frac{DT}{Dt} = \frac{\partial T}{\partial t} + \vec{v}\cdot\nabla T
$$

The first term, the *local* change, is what the mast records. The second, the *convective* change, is the speed times the slope of the field along the direction of motion. It is there even when the field is steady.

**Example.** Air drifts at $2\ \text{m/s}$ from a cold sea over warm land. In the 60 metres around the shore its temperature rises by $0.2\ \text{K/m}$ at the steepest point. Evening is coming, and everywhere the air cools by $0.02\ \text{K/s}$. A mast stands at the steepest point, and the balloon passes it. There

$$
\frac{\partial T}{\partial t} = -0.02\ \text{K/s},
\qquad \frac{DT}{Dt} = -0.02 + 2 \times 0.2 = +0.38\ \text{K/s}
$$

![A temperature field over position and time crossed by a fixed mast and a drifting balloon, and the two readings](../../../scripts/plots/eulerian_lagrangian_flows/moving_probe.png)

The left panel shows the whole field at once, with time along the horizontal axis. The mast is a horizontal line in it, and the balloon a slanted one. The right panel is what each of them reads along its line. At $t = 30\ \text{s}$ the balloon passes the mast, and for that instant both show $17.4$ °C. Even then one curve falls while the other climbs steeply. Neither is wrong. They answer different questions.

## Acceleration in a Steady Flow

Apply the material derivative to the velocity itself, and it gives the acceleration of a parcel, the quantity in Newton's law:

$$
\vec{a} = \frac{D\vec{v}}{Dt} = \frac{\partial\vec{v}}{\partial t} +
(\vec{v}\cdot\nabla)\vec{v}
$$

The second term has a consequence that surprises most people at first. In a steady flow, where no instrument at a fixed point ever sees a change, the parcels can still accelerate violently.

**Example.** Air enters a nozzle $0.2\ \text{m}$ long at $10\ \text{m/s}$ and leaves it at $30\ \text{m/s}$, and the speed rises evenly along the way. The gradient is $du/dx = 20/0.2 = 100\ \text{s}^{-1}$. Halfway through, where $u = 20\ \text{m/s}$, a parcel accelerates at

$$
a = u \frac{du}{dx} = 20 \times 100 = 2000\ \text{m/s}^2
$$

more than two hundred times the acceleration of gravity. Following the parcel confirms the result. From $dX/dt = 10 + 100X$ it follows that the speed grows as $10e^{100t}$. The parcel reaches $30\ \text{m/s}$ after $\ln 3/100 = 0.011\ \text{s}$. Its average acceleration is $20/0.011 = 1820\ \text{m/s}^2$, consistent with the value halfway.

The force behind it is the drop in pressure along the nozzle: $\rho a = 1.2 \times 2000 = 2400\ \text{Pa/m}$. That is only a few hundred pascals over the whole length, because air is so light.

The convective term multiplies the velocity by its own gradient. This makes the equations of motion nonlinear, and nearly every difficulty of fluid mechanics, turbulence included, can be traced to it.

## Which One to Use

Most fluid mechanics is written in the Eulerian form, for a practical reason. A parcel is soon stretched into a long, thin, folded ribbon, as the right panel of the first figure suggests, and keeping track of it becomes hopeless. A field on a fixed mesh stays manageable. The usual finite-volume codes work this way. The price is the convective term, which is hard to represent on a mesh without either smearing the solution or making it oscillate.

The Lagrangian form is better when the question is about the parcels themselves. Where does the smoke from this chimney go? How long does a spray droplet stay in the engine? Where will the oil slick be on Friday? One computes the flow on a mesh and then moves a large number of particles through it with the equation $d\vec X/dt = \vec v$. A real droplet or a grain of sand is heavier than the fluid and does not follow it exactly, so such particles need an equation of motion of their own, with drag and weight.

Some methods are Lagrangian throughout. In smoothed particle hydrodynamics the fluid *is* a set of moving particles, there is no convective term, and a splashing surface needs no special treatment. The [dam-break simulation](../../../scripts/simulations/sph_dam_break/) is an example.

|  | Eulerian | Lagrangian |
| --- | --- | --- |
| you watch | a fixed point | a moving parcel |
| unknown | field $\vec{v}(\vec{x}, t)$ | path $\vec{X}(t; \vec{X}_0)$ |
| rate of change | $\partial/\partial t$ | $D/Dt = \partial/\partial t + \vec{v}\cdot\nabla$ |
| instrument | anemometer on a mast, pressure tap | balloon, drifting buoy, dye |
| numerical method | finite volumes on a fixed mesh | particle tracking, smoothed particles |

Whichever is used, small errors in the velocity matter much more for paths than for fields. In the double gyre, two parcels that start close together may end in different halves of the box. Long-range forecasts of individual paths are therefore unreliable, even where the forecast of the velocity field is good. It is safer to compute many paths and speak of probabilities.

## Related Scripts

- [Eulerian and Lagrangian Flow Descriptions](../../../scripts/plots/eulerian_lagrangian_flows/): contrasts the Eulerian and Lagrangian descriptions of fluid motion using the time-dependent Double Gyre flow.
- [Eulerian Cylinder Flow](../../../scripts/simulations/eulerian_cylinder_flow/): simulates 2D incompressible, inviscid flow past a circular cylinder on a fixed Eulerian grid and animates a dye tracer with Matplotlib.
- [Kelvin-Helmholtz Instability Simulation](../../../scripts/simulations/kelvin_helmholtz_instability/): simulates the Kelvin-Helmholtz instability, the rolling-up of a shear layer between fluid streams moving in opposite directions, in a periodic 2D incompressible flow animated with Matplotlib.
- [Simplified Real-Time Fluid Dynamics Simulator](../../../scripts/simulations/simplified_real_time_fluid_dynamics_simulator/): is an interactive 2D smoke simulation that uses Jos Stam's Stable Fluids algorithm (1999) to approximate the incompressible Navier-Stokes equations fast enough to run in real time in a Matplotlib window.
- [Double Gyre Chaotic Mixing](../../../scripts/simulations/double_gyre_chaotic_mixing/): advects 720 000 passive dye tracers through the time-periodic double gyre and animates how the flow stretches and folds them into ever finer filaments.
- [Leapfrogging Vortex Pairs](../../../scripts/simulations/point_vortex_leapfrogging/): simulates two coaxial vortex pairs, four point vortices in all, that leapfrog: the rear pair contracts, speeds up and slips through the front pair, which widens and slows down, and then the two swap roles again and again.
- [SPH Dam Break](../../../scripts/simulations/sph_dam_break/): simulates the collapse of a water column in a closed tank, the classic dam-break problem, with weakly compressible smoothed particle hydrodynamics (SPH), and animates the water particles coloured by their speed.

## Exercises

**Exercise 1.** Decide for each instrument whether it is Eulerian or Lagrangian: (a) a tide gauge on a pier, (b) a drifting ocean buoy, (c) a police radar at the roadside, (d) a GPS logger in a car.

<details>
<summary>Answer</summary>

(a) and (c) stay in place and record whatever passes: Eulerian. (b) and (d) move along: Lagrangian. The radar is worth a second thought. It may record exactly the same speed all day, a steady flow, while every driver brakes when approaching it.

</details>

**Exercise 2.** The temperature in a stream of air is $T = 20 + 0.5x - 0.1t$ (in °C, m and s), and the air moves at $2\ \text{m/s}$. How quickly does the reading change (a) at a fixed point, (b) for a parcel, (c) for a bird flying *against* the wind so that it moves at $-1\ \text{m/s}$ over the ground?

<details>
<summary>Answer</summary>

(a) $-0.1$ K/s. (b) $-0.1 + 2 \times 0.5 = 0.9$ K/s. (c) The chain rule works for any observer, with the observer's own velocity: $-0.1 - 1 \times 0.5 = -0.6$ K/s. Only for an observer that drifts with the fluid is the result called the material derivative.

</details>

**Exercise 3.** The field $u = kx$, $v = -ky$ describes a stream that hits a wall. Find the path of a parcel released at $(X_0, Y_0)$, and show that its acceleration agrees with $(\vec{v}\cdot\nabla)\vec{v}$.

<details>
<summary>Answer</summary>

$dX/dt = kX$ gives $X = X_0e^{kt}$, and $dY/dt = -kY$ gives $Y = Y_0e^{-kt}$. Since $XY = X_0Y_0$, the paths are hyperbolas.

Differentiating twice, the acceleration is $(k^2X, k^2Y)$. From the field, $`u\,\partial u/\partial x + v\,\partial u/\partial y = kx \cdot k = k^2x`$ and $`u\,\partial v/\partial x + v\,\partial v/\partial y = (-ky)(-k) = k^2y`$. The two agree at the position of the parcel.

</details>

**Exercise 4.** For $u(x, t) = x/(1 + t)$, find the path of the parcel that is at $X_0$ when $t = 0$, and its acceleration. Compare with $Du/Dt$.

<details>
<summary>Answer</summary>

$dX/dt = X/(1+t)$ gives $X = X_0(1 + t)$. The parcel has the constant speed $X_0$ and no acceleration.

From the field, $\partial u/\partial t = -x/(1+t)^2$ and $`u\,\partial u/\partial x = x/(1+t)^2`$, which add up to zero. At every fixed point the speed falls, yet no parcel ever slows down. Slower parcels simply arrive after faster ones, as in a crowd of runners some time after the start.

</details>

## References

- P. K. Kundu, I. M. Cohen, D. R. Dowling, *Fluid Mechanics*, 6th ed., Academic Press, 2016.
- G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
- R. L. Panton, *Incompressible Flow*, 4th ed., Wiley, 2013.
