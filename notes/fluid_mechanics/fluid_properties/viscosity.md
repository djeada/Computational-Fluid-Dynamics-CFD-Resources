# Viscosity

Tilt a glass of water and it is empty in a second. Tilt a jar of honey and you wait. Both are fluids: both flow under the slightest sideways force. They differ in how much force a given flow costs, and viscosity is the number that says how much.

The word friction comes to mind, and it is a fair description, but viscosity is something more definite. It is the transport of momentum from fast fluid to slow fluid. This note measures it, explains it with molecules, and shows how the same number decides how quickly motion spreads through a fluid.

## Measuring It

Take two large parallel plates a small distance $h$ apart, with fluid between them. Hold the lower plate still and pull the upper one along at a constant speed $U$. Fluid sticks to solid surfaces, a fact called the **no-slip condition**, so the fluid at the bottom stays at rest and the fluid at the top moves at $U$. In between, the speed rises in a straight line:

$$
u(y) = U \frac{y}{h}
$$

Keeping the plate moving takes a force $F$, because the fluid drags on it. Experiments with water, air and oil all give the same result: the force is proportional to the area $A$ and the speed $U$, and inversely proportional to the gap. So the stress $\tau = F/A$ satisfies

$$
\tau = \mu \frac{U}{h},
\qquad \text{or in general}
\qquad \tau = \mu \frac{du}{dy}
$$

This is **Newton's law of viscosity**. The constant $\mu$ is the **dynamic viscosity**, with units of $\text{Pa s}$. The velocity gradient $du/dy$, also written $\dot\gamma$, is the **shear rate**, with units of $1/\text{s}$.

![Three fluid layers with different speeds; each interface pulls the slower layer forward and the faster one back](../../../scripts/plots/velocity_layers_viscosity/velocity_layers_viscosity.png)

The figure shows the fluid as three layers sliding over each other. Look at the pairs of orange arrows. At each interface the upper layer pulls the lower one forward, and the lower one holds the upper one back by the same amount. The middle layer is pulled forward from above and held back from below with equal force, so it keeps its speed.

| fluid at 20 °C | $\mu$ \[Pa s\] | $\rho$ \[kg/m³\] | $\nu = \mu/\rho$ \[m²/s\] |
| --- | --: | --: | --: |
| air | $1.81\times10^{-5}$ | $1.204$ | $1.50\times10^{-5}$ |
| water | $1.00\times10^{-3}$ | $998$ | $1.00\times10^{-6}$ |
| glycerin | $1.49$ | $1260$ | $1.18\times10^{-3}$ |

**Example.** A shaft $50\ \text{mm}$ in diameter turns at $3000$ revolutions per minute in a bearing $60\ \text{mm}$ long. The gap of $0.05\ \text{mm}$ is filled with warm oil of $\mu = 0.03\ \text{Pa s}$. How much power does friction take?

The surface of the shaft moves at $U = \pi \times 0.05 \times 50 = 7.85\ \text{m/s}$. The gap is so thin compared with the shaft that its curvature does not matter, and the plate formula applies:

$$
\dot\gamma = \frac{7.85}{5\times10^{-5}} = 1.57\times10^5\ \text{s}^{-1},
\qquad \tau = 0.03 \times 1.57\times10^5 = 4.71\ \text{kPa}
$$

The shaft surface in the bearing measures $\pi \times 0.05 \times 0.06 = 9.42\times10^{-3}\ \text{m}^2$, so the drag is $F = 44.4\ \text{N}$ and the power is $P = FU = 349\ \text{W}$. All of it turns into heat inside half a millilitre of oil. This is why bearing oil has to be circulated and cooled, and the [journal bearing script](../../../scripts/algorithms/bearings_journal_reynolds/) shows what else the film does: it carries the load.

## Where It Comes From

### Gases

The molecules of a gas fly freely between collisions. Consider a plane parallel to the flow, with faster gas above it and slower gas below. Molecules cross the plane in both directions all the time. Those that come down bring the higher momentum of the upper gas; those that go up bring less. Mass crosses equally both ways, but there is a net flow of momentum downward. To the gas below, this feels like a forward pull. That is the shear stress.

How large is it? A molecule typically starts its flight one mean free path $\lambda$ away from the plane, where the flow speed differs by $`\lambda\,du/dy`$. The mass crossing per unit area and time is of order $\rho\bar v$, with $\bar v$ the average molecular speed. Multiplying the two gives $`\tau \sim \rho\bar v\lambda\,du/dy`$. A careful average supplies a factor of about one half:

$$
\mu \approx \frac12 \rho \bar{v} \lambda
$$

For air at 20 °C, $\bar v = 463\ \text{m/s}$ and $\lambda = 66\ \text{nm}$ (see the [introduction](../intro.md)), so $\mu \approx \frac12 \times 1.204 \times 463 \times 6.6\times10^{-8} = 1.8\times10^{-5}\ \text{Pa s}$. The measured value is $1.81\times10^{-5}$.

The formula contains a surprise. Double the pressure of the gas and $\rho$ doubles, but $\lambda$ halves, so the viscosity stays the same. Twice as many molecules carry momentum, each half as far. Maxwell predicted this in 1860 and found it hard to believe until his own experiments confirmed it.

### Liquids

In a liquid the molecules are packed together, and each is held in place by its neighbours. To move past them it has to wait for a chance fluctuation that opens a gap. Shearing the liquid means forcing such moves, and the stronger the attraction, the more it costs.

This explains the opposite effect of heat.

![Viscosity relative to its value at 20 degrees: falling steeply for water, rising gently for air](../../../scripts/plots/velocity_layers_viscosity/viscosity_temperature.png)

Heating a liquid makes the escapes more frequent, and the viscosity falls. Water at 100 °C is more than six times thinner than at 0 °C. Heating a gas makes its molecules faster, so they carry more momentum, and the viscosity rises: by a quarter over the same range. The curves come from two common fits, with $T$ in kelvin:

```math
\mu_{\text{water}} = 2.414\times10^{-5} \times 10^{\,247.8/(T - 140)}\ \text{Pa s},
\qquad \mu_{\text{air}} = 1.716\times10^{-5}\left(\frac{T}{273}\right)^{3/2}
\frac{273 + 111}{T + 111}\ \text{Pa s}
```

The second is **Sutherland's law**. Pressure has little effect on either fluid until it reaches hundreds of atmospheres, although it matters a great deal for oil squeezed between gear teeth.

## How Motion Spreads

Which is more viscous, water or air? By the force it exerts, water, by a factor of 55. But ask how readily a disturbance spreads, and the answer is air. What counts then is the friction *relative to the inertia* of the fluid that has to be set in motion.

Consider a thin layer of thickness $\Delta y$ in a flow where $u$ depends only on $y$ and time. The fluid above pulls it forward with $\tau(y + \Delta y)$ and the fluid below holds it back with $\tau(y)$. Its mass per unit area is $\rho\Delta y$. Newton's second law gives

$$
\rho \Delta y \frac{\partial u}{\partial t} = \tau(y + \Delta y) - \tau(y)
\qquad \Longrightarrow
\qquad \frac{\partial u}{\partial t} = \nu \frac{\partial^2 u}{\partial y^2},
\qquad \nu = \frac{\mu}{\rho}
$$

This is the diffusion equation, the same one that governs heat in a metal bar. Velocity spreads through a fluid by diffusion, and the diffusion coefficient is the **kinematic viscosity** $\nu$. For air it is 15 times larger than for water.

As with any diffusion, covering a distance $h$ takes a time of about $h^2/\nu$. For one millimetre of water that is $(10^{-3})^2/10^{-6} = 1\ \text{s}$.

![Velocity between two plates at four times after the upper one starts to move](../../../scripts/plots/velocity_layers_viscosity/couette_startup.png)

The figure shows the exact solution for that case. The upper plate starts at $t = 0$. After $0.005\ \text{s}$ only the top fifth of the water has noticed. After $0.12\ \text{s}$ the middle has reached $0.31\ \text{m/s}$, and after one second the profile is the straight line we began with.

The square matters. A layer ten times as thick needs a hundred times as long. This is why viscosity rules thin films and small channels, and why in a large, fast flow its influence stays close to the walls, in the [boundary layer](../viscous_flow/boundary_layers.md). The comparison of the time $L^2/\nu$ that viscosity needs with the time $L/U$ that the flow allows is the Reynolds number,

$$
Re = \frac{L^2/\nu}{L/U} = \frac{UL}{\nu} = \frac{\rho U L}{\mu}
$$

A small value means that viscosity has time to smooth out every irregularity, and the flow is laminar. A large value means that it has not, and the flow may become turbulent. In a round pipe the change usually happens at $Re$ between about $2300$ and $4000$. The note on [dimensional analysis](../dimensions.md) takes this further.

## Fluids That Do Not Follow Newton's Law

Air, water and light oils obey $\tau = \mu\dot\gamma$ at every shear rate met in practice. They are called **Newtonian**. Paint, blood, ketchup, polymer melts and wet cement do not. For them the ratio $\tau/\dot\gamma$ still tells how thick the fluid feels, but it depends on how fast the fluid is sheared. It is called the **apparent viscosity**.

![Stress and apparent viscosity against shear rate for four kinds of fluid](../../../scripts/plots/velocity_layers_viscosity/flow_curves.png)

The four model fluids in the figure are chosen to have nearly the same stress at $100\ \text{s}^{-1}$. The right panel shows how differently they behave elsewhere: at $1\ \text{s}^{-1}$ their apparent viscosities are spread over a factor of 400.

- **Shear-thinning** fluids get thinner the faster they are sheared. Long molecules or clumps of particles line up with the flow and get in each other's way less. Paint, blood and ketchup are examples.
- **Shear-thickening** fluids do the reverse. In a dense suspension such as cornstarch in water, the grains jam when they are forced to move quickly.
- A **Bingham plastic** does not flow at all until the stress exceeds a **yield stress** $\tau_0$. Toothpaste stays on the brush because its own weight is not enough to make it yield.

All of them fit one formula, the Herschel–Bulkley law

```math
\tau = \tau_0 + K \dot\gamma^{\,n}
```

with $n < 1$ for thinning, $n > 1$ for thickening, and $n = 1$, $\tau_0 = 0$ for a Newtonian fluid. With $\tau_0 = 0$ it is called the *power law*. It is a fit over a limited range, not a law of nature. For $n < 1$ it predicts an infinite viscosity at rest, while real fluids level off at some finite value.

Two further effects lie outside any formula of this kind. In some fluids the viscosity depends on how *long* they have been sheared. Yoghurt thins while you stir it and recovers slowly; such fluids are called thixotropic. Others remember their earlier shape and partly spring back, like dough. These are viscoelastic.

## When the Picture Fails

Newton's law assumes that the molecules adjust to the shear much faster than the shear deforms them. In water they need about a picosecond, and no laboratory flow comes close to challenging that. Long polymer chains need milliseconds or more, so ordinary stirring is already too fast for them.

The no-slip condition holds extremely well for common liquids on solid walls. In a gas it fails once the mean free path exceeds about 1% of the channel width, which for air at atmospheric pressure means channels below about seven micrometres.

## Related Scripts

- [Velocity Layers and Viscosity](../../../scripts/plots/velocity_layers_viscosity/): illustrates Newton's law of viscosity with sliding layers, the start-up of flow between two plates, the flow curves of non-Newtonian fluids, and the effect of temperature.
- [Wall Shear in Pipe Cross-Section](../../../scripts/plots/wall_shear_pipe_cross_section/): plots fully developed laminar (Hagen-Poiseuille) flow in a circular pipe, with velocity arrows that follow the parabolic profile $u(r) = u_{max}(1 - (r/R)^2)$ next to the shear stress, which grows linearly from the axis to the wall.
- [Journal Bearing Reynolds Equation](../../../scripts/algorithms/bearings_journal_reynolds/): solves the Reynolds equation of a hydrodynamic journal bearing by finite differences and reproduces the classical load-capacity results: the closed-form full-Sommerfeld solution of the long bearing, the effect of film rupture under the Reynolds cavitation condition, and the Raimondi–Boyd design table for a bearing with $L/D = 1$.

## Exercises

**Exercise 1.** A flat plate of area $0.1\ \text{m}^2$ slides at $2\ \text{m/s}$ over a film of SAE 30 oil ($\mu \approx 0.29$ Pa s) that is $0.5\ \text{mm}$ thick. Find the shear rate, the shear stress, and the force needed to move the plate.

<details>
<summary>Answer</summary>

The shear rate is $\dot\gamma = 2/0.0005 = 4000$ s⁻¹, the stress is $\tau = 0.29 \times 4000 = 1160$ Pa, and the force is $F = 1160 \times 0.1 = 116$ N.

</details>

**Exercise 2.** Fluid flows at $0.08\ \text{m/s}$ through a pipe of diameter $25\ \text{mm}$. Find the Reynolds number for water and for glycerin, using the table above.

<details>
<summary>Answer</summary>

Water: $Re = 998 \times 0.08 \times 0.025/10^{-3} = 1996$. This is laminar, but close to the limit of about $2300$.

Glycerin: $Re = 1260 \times 0.08 \times 0.025/1.49 = 1.7$. Viscosity dominates completely.

</details>

**Exercise 3.** A paint follows the power law $\tau = K\dot\gamma^n$ with $K = 10$ Pa sⁿ and $n = 0.5$. Find its apparent viscosity at $1\ \text{s}^{-1}$ (sagging slowly on a wall) and at $100\ \text{s}^{-1}$ (under a brush). Why is this useful?

<details>
<summary>Answer</summary>

$`\mu_{app} = \tau/\dot\gamma = K\dot\gamma^{n-1} = 10\,\dot\gamma^{-0.5}`$, which is $10$ Pa s at $1$ s⁻¹ and $1$ Pa s at $100$ s⁻¹. The paint is ten times thinner under the brush, so it spreads easily, and thick once it is on the wall, so it does not run.

</details>

**Exercise 4.** Use Sutherland's law to find the viscosity of air at $373\ \text{K}$ and the ratio to its value at $273\ \text{K}$. Would the simple kinetic picture, in which $\mu$ grows like $\sqrt{T}$, have given the same ratio?

<details>
<summary>Answer</summary>

```math
\mu = 1.716\times10^{-5}\left(\frac{373}{273}\right)^{3/2}\frac{273 + 111}{373 + 111} = 2.17\times10^{-5}\ \text{Pa s}
```

The ratio is $1.27$. The square root gives only $\sqrt{373/273} = 1.17$. Real molecules attract each other a little, which makes slow ones easier to deflect. In hotter gas they pass each other with less disturbance, so the mean free path is longer than the hard-sphere formula says.

</details>

**Exercise 5.** You suddenly start to drag a wide plate along the surface of still water $5\ \text{cm}$ deep. Roughly how long does it take for the water at the bottom to feel it, if the motion spreads by viscosity alone? What about glycerin?

<details>
<summary>Answer</summary>

$h^2/\nu = 0.05^2/10^{-6} = 2500$ s for water, about 42 minutes. For glycerin it is $0.05^2/1.18\times10^{-3} = 2.1$ s. In real water, a small instability or a stray current would usually stir the layer long before viscosity had finished.

</details>

## References

- F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006.
- R. B. Bird, W. E. Stewart, E. N. Lightfoot, *Transport Phenomena*, 2nd ed., Wiley, 2002.
- R. P. Chhabra, J. F. Richardson, *Non-Newtonian Flow and Applied Rheology*, 2nd ed., Butterworth-Heinemann, 2008.
