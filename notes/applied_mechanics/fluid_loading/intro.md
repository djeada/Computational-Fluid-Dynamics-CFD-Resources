# Fluid Loading on Structures

An offshore wind turbine stands on a steel pile in 30 m of water. Air pushes on its rotor 90 m above the sea, waves push on the pile below, a current flows past, and all of this has to be held by one ring of steel at the seabed. Which of these loads matters? Can they simply be added? And will the tower stand still under them, or will it start to swing?

These are the questions of this section. This note goes through them once for the turbine, with round numbers. The other notes then take up the parts.

## Adding Up the Loads

Every force that a fluid exerts on a body consists of pressure, which acts at right angles to the surface, and friction, which acts along it. With $\mathbf{n}$ the normal pointing into the fluid, $p$ the pressure and $\boldsymbol{\tau}_w$ the shear stress at the wall,

```math
\mathbf{F} = \int_S\left(-p\,\mathbf{n} + \boldsymbol{\tau}_w\right)dA
```

Nobody computes this integral for every new structure. Experience with bodies of the same shape is condensed into a coefficient. For a steady stream of speed $U$ and density $\rho$,

```math
F = C\,\tfrac12\rho U^2A
```

where $A$ is an agreed area. A coefficient without its area means nothing. The note on [drag](../../fluid_mechanics/viscous_flow/drag.md) explains where $C$ comes from and on what it depends.

Take a rotor of 126 m diameter, about the size of the 5 MW reference turbine of Jonkman and others. In a wind of $11\ \text{m/s}$ it works hard, with a thrust coefficient of about 0.8 on the swept area of $`12\,470\ \text{m}^2`$. The dynamic pressure is $\frac12 \times 1.225 \times 11^2 = 74.1\ \text{Pa}$, so

```math
F = 0.8 \times 74.1 \times 12\,470 = 0.74\ \text{MN}
```

At the seabed, 120 m below the hub, that is a bending moment of $89\ \text{MN m}$. The waves on such a day are perhaps 2 m high. They push on the pile of 6 m diameter with at most $0.57\ \text{MN}$, not much less than the rotor. But they push low down, and their moment is only $12\ \text{MN m}$.

Now a storm: $45\ \text{m/s}$ at the hub and waves of 12 m. The rotor is stopped with its blades turned edgewise to the wind, and feels a third of the force it had on the working day, although the wind has 17 times the dynamic pressure.

![A wind turbine in a storm with the wind and wave loads drawn on it, and the bending moment at the seabed from each load on a working day and in a storm](../../../scripts/plots/fluid_loading_offshore_turbine/turbine_loads.png)

The arrows for wind and water are not drawn to the same scale, and could not be. The tower feels at most $4.3\ \text{kN}$ per metre, the pile $121\ \text{kN}$ per metre. The right panel is the more useful one. The two days end with nearly the same moment, about $100\ \text{MN m}$, but from quite different sources. No single load case is "the" design case, and a designer who looks only at the worst storm would miss that ordinary days load the structure just as much, and far more often.

Two warnings about this sum. It adds the peaks of wind and waves as if they came at the same instant, which is on the safe side. And it leaves out what gusts add to the mean wind and what water above the still-water level adds to the waves. The notes on [wind](./wind_loading.md) and [waves](./wave_loading.md) fill these gaps.

A last load has been forgotten on purpose. At the seabed the water presses on the pile with $\rho gh = 302\ \text{kPa}$, far more than any wave does. It presses from all sides equally and pushes the pile nowhere. It matters for buckling of the wall, and for a [gate or a dam](./pressure_forces.md), which has water on one side only.

## The Kinds of Load

| Load | Comes from | Size | Note |
| --- | --- | --- | --- |
| hydrostatic pressure | weight of a fluid at rest | $\rho gh$ | [Pressure Forces](./pressure_forces.md) |
| drag and lift | pressure differences and friction in a stream | $\frac12\rho U^2$ | [Wind](./wind_loading.md), [drag](../../fluid_mechanics/viscous_flow/drag.md) |
| inertia force | acceleration of the fluid past the body | $\rho V\dot u$ | [Waves](./wave_loading.md) |
| buffeting | gusts $u'$ in the stream | $\rho Uu'$ | [Wind](./wind_loading.md) |
| vortex shedding | the body's own wake | $\frac12\rho U^2$, alternating | [Flow-Induced Vibrations](./flow_induced_vibrations.md) |
| motion-dependent force | the body's own movement | grows with its velocity and acceleration | [Flow-Induced Vibrations](./flow_induced_vibrations.md), [Hydroelastic Applications](./hydroelastic_applications.md) |

The inertia force has no counterpart in a steady stream. In accelerated water there is a pressure gradient, and it pushes the body even where the velocity happens to be zero. For the wide pile of the turbine it is nearly the whole wave load.

## Does the Structure Follow?

The moments above are those of a structure that does not move. A real one has mass and stiffness and therefore a natural frequency $f_1$. What it does with a load that alternates at the frequency $f$ depends on the ratio $r = f/f_1$ and on the damping ratio $\zeta$. The [amplification](../dynamics/vibrations.md) is

$$
\frac{x_{\text{dynamic}}}{x_{\text{static}}} = \frac{1}{\sqrt{(1 - r^2)^2 + (2\zeta r)^2}}
$$

Slow loads, $r \ll 1$, may be treated as static. Fast ones are hardly noticed. In between lies resonance, where only the damping holds the motion in check. The first question to ask of a load is therefore not how large it is, but how fast.

![Spectra of gusts, storm waves and everyday waves with the frequencies of the rotor, and the amplification of the tower below](../../../scripts/plots/fluid_loading_offshore_turbine/turbine_frequencies.png)

The upper panel shows at which frequencies wind and waves carry their energy. The lower one shows how a tower with $f_1 = 0.28\ \text{Hz}$ and 1% damping responds. The violet bands belong to the rotor. It turns 6.9 to 12.1 times a minute, and an unbalance shakes the tower once per turn, at 0.12 to 0.20 Hz. Each blade that passes the tower disturbs the wind, so there is a second band at three times that.

The tower's frequency has been placed in the gap between the two bands. There is little room to either side. Storm waves arrive at 0.083 Hz, a third of $f_1$, and are amplified by 1.10. They are high but slow. Everyday waves of 6 s are small, but at 0.167 Hz their effect grows by 1.55, and the shortest of them hit the natural frequency itself. They decide the [fatigue](../strength_materials/fatigue.md) life more than the storms do.

There is one more push. The tower sheds vortices at $`f_s = 0.2\,U/D`$, with a diameter $D = 5\ \text{m}$. At $7\ \text{m/s}$ this gives $0.28\ \text{Hz}$, exactly $f_1$. A finished turbine is heavily damped by its rotor. A bare tower waiting on the quay for its nacelle has a different frequency and hardly any damping, and does get into trouble with ordinary winds.

## Does the Motion Talk Back?

So far the fluid did not notice that the structure moves. When it does, part of the fluid force depends on the motion. Bring these parts to the left side of the equation of motion and

```math
(m + m_a)\,\ddot{x} + (c + c_f)\,\dot{x} + (k + k_f)\, x = F(t)
```

The fluid adds mass, damping and stiffness, as the [theory note](../../fluid_mechanics/specialized_topics/fluid_structure_interaction.md) derives. How much effort this deserves can be decided in advance. There are three levels.

1. **Loads on a rigid body.** Compute the force as if nothing moved and apply it to the structure. This is right for dams, for buildings under the mean wind, for stiff braces.
2. **A coefficient for the feedback.** Add the mass of the water to a submerged beam, or the damping that a swaying tower gets from the wind. The structure is still computed alone.
3. **Both at once.** Vortex-induced vibration, flutter, sails, heart valves. The motion changes the flow so much that no coefficient known beforehand describes it.

A few numbers point to the right level.

| Number | Definition | Take care when |
| --- | --- | --- |
| relative deflection | sway / width | above a few percent |
| relative speed | $\dot x/U$ | not small; a swaying body feels a different wind |
| reduced velocity $U_r$ | $U/(f_1D)$ | near 5 for a cylinder (vortices), or large (galloping, flutter) |
| mass ratio $m^*$ | mass of body / mass of displaced fluid | below about 10 |
| Scruton number $Sc$ | $4\pi m\zeta/(\rho D^2)$, $m$ per length | below about 20 in air |

**Example.** A tube of diameter $0.1\ \text{m}$ and mass $16\ \text{kg/m}$ stands in a river of $2\ \text{m/s}$. Its natural frequency in water is $5\ \text{Hz}$. The Reynolds number is $2 \times 0.1/10^{-6} = 2\times10^5$, so drag and shedding frequency are those of a cylinder just before its drag crisis. Vortices are shed at $0.2 \times 2/0.1 = 4\ \text{Hz}$, and

$$
U_r = \frac{2}{5 \times 0.1} = 4,
\qquad m^* = \frac{16}{1000 \times \pi \times 0.1^2/4} = 2.0
$$

The added mass is half of the tube's own. The reduced velocity lies at the lower edge of the range where a light cylinder locks in. A slightly stronger current, and the tube will swing by a good part of its diameter. Computing a steady drag and declaring the tube safe would miss the load that breaks it. This is a case for level 3, or for a design that avoids it.

## What a Small Model Can Tell

Many coefficients come from models. A flow around a model resembles the real one if the ratios of the forces are the same, and each ratio is a dimensionless number: the Reynolds number for inertia against friction, the Froude number $U/\sqrt{gL}$ for inertia against gravity, the reduced velocity for the time scales of flow and structure.

One cannot have them all. In a wave basin gravity makes the waves, so the Froude number must agree. At a scale of 1:50, speeds and times then shrink by $\sqrt{50} = 7.1$, forces by $50^3$, and the Reynolds number is too small by $50^{1.5} = 354$. Forces from inertia come out right. Drag on thin round members does not, because it depends on the Reynolds number.

In a wind tunnel for buildings the same mismatch does less harm. A sharp edge fixes the point where the flow separates, whatever the Reynolds number. For cooling towers and chimneys it does harm, and their models are roughened to imitate the flow at full size.

A computation can run at full scale. It pays with a [turbulence model](../../numerical/cfd/turbulence_modeling.md), whose errors are largest where the flow separates, which is just where most of the load on a blunt body arises.

## Related Scripts

- [Loads and Frequencies of an Offshore Wind Turbine](../../../scripts/plots/fluid_loading_offshore_turbine/): adds up the bending moment that wind, waves and current cause at the foot of an offshore wind turbine, and compares the frequencies of these loads with that of the tower.
- [Surface Force Integration over Boundary Faces](../../../scripts/algorithms/fluid_loading_surface_force_integration/): integrates a surface pressure and wall-shear field over the flat faces of a body into a force and a moment, the same face sum a CFD code uses to report drag, lift and moment coefficients.
- [Morison Wave Force on a Vertical Pile](../../../scripts/algorithms/fluid_loading_morison_wave_force/): computes the wave force on a vertical pile by integrating the Morison equation over the depth with linear (Airy) wave kinematics.
- [Vortex-Induced Vibration with a Wake Oscillator](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/): models vortex-induced vibration of an elastically mounted cylinder with the coupled structure and van der Pol wake oscillators of Facchinetti, de Langre and Biolley (2004).
- [Partitioned Fluid–Structure Coupling and the Added-Mass Instability](../../../scripts/algorithms/fluid_loading_partitioned_fsi/): couples a structure solver and a fluid solver through their interface in the Dirichlet–Neumann way used by partitioned FSI codes, and shows that explicit coupling becomes unstable once the added mass of the fluid exceeds the structural mass, whatever the time step, while implicit coupling with Aitken relaxation converges to the monolithic solution.
- [Lattice Boltzmann Cylinder Flow Simulation](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/): simulates 2D flow past a circular cylinder with the lattice Boltzmann method (D2Q9 lattice, BGK collision operator) and animates the velocity magnitude and the vorticity with Matplotlib.
- [Ship Hull in Water](../../../scripts/plots/ship_hull_in_water/): draws a side view of a ship hull and the waves it makes at three Froude numbers $Fr = U/\sqrt{gL}$.

## Exercises

**Exercise 1.** A road sign of 3 m × 2 m faces a wind of 40 m/s ($\rho = 1.225$ kg/m³, $C = 1.2$). Its centre is 5 m above the ground. Find the force and the moment at the foot of the post.

<details>
<summary>Answer</summary>

The dynamic pressure is $0.5 \times 1.225 \times 40^2 = 980$ Pa, the force $1.2 \times 980 \times 6 = 7.06$ kN and the moment $7.06 \times 5 = 35.3$ kN m.

</details>

**Exercise 2.** A platform brace has a natural frequency of 1.8 Hz and a damping ratio of 0.02. Waves push it at 0.2 Hz and vortices at 1.6 Hz. Find the amplification of each. Which load may be treated as static?

<details>
<summary>Answer</summary>

Waves: $r = 0.111$ and the amplification is 1.01. This load is static for all practical purposes. Vortices: $r = 0.889$, and $1/\sqrt{0.210^2 + 0.0356^2} = 4.7$. A small increase of the current would bring it to resonance, where the amplification is $1/(2\zeta) = 25$.

</details>

**Exercise 3.** An offshore structure is tested at 1:50 in fresh water. Which model period represents a wave of 12 s? The model feels 8 N. What force does this mean for the real structure in sea water of 1025 kg/m³?

<details>
<summary>Answer</summary>

$12/\sqrt{50} = 1.70$ s. Forces scale with density and the cube of the length: $`1.025 \times 125\,000 = 128\,000`$, so 8 N stand for 1.03 MN.

</details>

**Exercise 4.** A steel riser of diameter 0.3 m and mass 150 kg/m has a first natural frequency of 0.4 Hz in sea water. The current is 0.6 m/s. Is a calculation with a steady drag coefficient enough?

<details>
<summary>Answer</summary>

$U_r = 0.6/(0.4 \times 0.3) = 5.0$, in the middle of the range where vortices lock on to the motion. The mass ratio is $150/(1025 \times 0.0707) = 2.07$, so the range is wide. The riser will vibrate across the current with an amplitude comparable to its diameter. The steady calculation misses this, and it also underestimates the drag, since a vibrating cylinder presents a broader obstacle.

</details>

**Exercise 5.** The turbine of this note is to stand in 45 m of water instead of 30. By how much does the moment of the rotor thrust grow? The natural frequency of a slender tower falls roughly like one over the square of its free length. Where does it go, and why is that a problem?

<details>
<summary>Answer</summary>

The arm grows from 120 m to 135 m and the moment from 89 to 100 MN m. The frequency falls to about $0.28 \times (120/135)^2 = 0.22$ Hz, close to the upper end of the once-per-turn band (0.20 Hz) and nearer to the waves. A wider and stiffer pile is needed, which in turn catches more wave load. This is one reason why deeper sites use lattice structures.

</details>

## References

- Simiu, E., and Yeo, D., *Wind Effects on Structures: Modern Structural Design for Wind*, 4th ed., Wiley-Blackwell, 2019.
- Sarpkaya, T., and Isaacson, M., *Mechanics of Wave Forces on Offshore Structures*, Van Nostrand Reinhold, 1981.
- Faltinsen, O. M., *Sea Loads on Ships and Offshore Structures*, Cambridge University Press, 1990.
- Blevins, R. D., *Flow-Induced Vibration*, 2nd ed., Van Nostrand Reinhold, 1990.
- Sumer, B. M., and Fredsøe, J., *Hydrodynamics Around Cylindrical Structures*, revised ed., World Scientific, 2006.
- Païdoussis, M. P., Price, S. J., and de Langre, E., *Fluid-Structure Interactions: Cross-Flow-Induced Instabilities*, Cambridge University Press, 2011.
- Rao, S. S., *Mechanical Vibrations*, 6th ed., Pearson, 2017.
- Jonkman, J., Butterfield, S., Musial, W., and Scott, G., *Definition of a 5-MW Reference Wind Turbine for Offshore System Development*, NREL/TP-500-38060, National Renewable Energy Laboratory, 2009.
