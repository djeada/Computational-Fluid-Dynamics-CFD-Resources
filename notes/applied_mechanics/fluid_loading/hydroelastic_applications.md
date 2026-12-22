# Hydroelastic Applications

A container ship 300 m long is a stiff steel box, and yet it can be made to ring like a tuning fork. In air its hull would vibrate up and down about 37 times a minute. In the sea it manages only 24. Nothing in the steel has changed. The hull has to push water aside with every stroke, and there is more of that water, by weight, than there is ship.

Whenever a structure vibrates in a liquid, or holds one, the liquid takes part. This note looks at four cases where that matters: a hull, a pipe with a fast flow inside, a rod in a narrow gap, and a tank that is only half full. The physical principle is in the [theory note](../../fluid_mechanics/specialized_topics/fluid_structure_interaction.md); here we want the numbers and their consequences.

## The Water That Comes Along

A body that accelerates in a fluid at rest must accelerate the fluid around it. The fluid resists with a force $-m_a\ddot x$, as if the body were heavier by the **added mass** $m_a$. For a circular cylinder in open water it equals the displaced mass. Other shapes have tabulated values.

| Body | Added mass |
| --- | --- |
| circular cylinder, across its axis | $\rho\pi a^2$ per length, all of the displaced mass |
| sphere | $\frac23\rho\pi a^3$, half of the displaced mass |
| flat plate of width $b$, face on | $\rho\pi b^2/4$ per length, a cylinder of water of diameter $b$ |
| flat plate, edge on | nearly none |

It is not a certain lump of water that travels with the body. All of the water around moves a little, and the added mass is the sum.

If the stiffness is unchanged, a vibration in water has the frequency

$$
f_{\text{wet}} = f_{\text{dry}} \sqrt{\frac{m_s}{m_s + m_a}}
$$

with $m_s$ the mass of the structure. The flat plate is instructive. A propeller blade or a ship's rudder is thin, so it has little mass of its own, but it moves as much water as a round body of the same width. Thin parts lose the most. A steel plate of 0.5 m width and 20 mm thickness weighs $78.5\ \text{kg}$ per metre and moves $196\ \text{kg}$ of water. Its frequencies fall to 53%.

**Example: a load on a crane.** A subsea module of 15 t is lowered on a wire with a stiffness of $500\ \text{kN/m}$. It displaces $18\ \text{m}^3$, and a computation has given an added mass of 0.68 times the displaced mass:

```math
m_a = 0.68 \times 1025 \times 18 = 12\,500\ \text{kg},
\qquad T = 2\pi \sqrt{\frac{15\,000 + 12\,500}{500\,000}} = 1.47\ \text{s}
```

In air the module bobs with $1.09\ \text{s}$. On the way down the period grows further with the length of the wire, towards the periods with which the ship heaves. At some depth the two may meet, and the lift has to be planned so that this depth is passed quickly.

In waves a floating body also radiates waves of its own. They carry energy away, which appears as damping, and both added mass and damping then depend on the frequency.

## The Ringing Hull

Model the ship as a uniform beam that floats, so both ends are free. Its lowest bending mode has two nodes, and the frequency of a beam gives

$$
f = \frac{4.730^2}{2\pi L^2} \sqrt{\frac{EI}{m + m_a}}
$$

With $L = 300\ \text{m}$, $EI = 8\times10^{13}\ \text{N m}^2$, a ship's mass of 333 t per metre and an added mass of 450 t per metre, this is $0.613\ \text{Hz}$ dry and $0.400\ \text{Hz}$ wet.

Can waves reach this frequency? A wave of 10 s has only 0.1 Hz. But the ship moves. It runs into the waves and meets them more often than a buoy does, at

$$
f_e = f + \frac{2\pi f^2U}{g}
$$

![Frequency at which a ship meets waves of a given period, with the bending frequency of the hull, and the bending moment of a hull after a slam](../../../scripts/plots/fluid_loading_hydroelastic/hull_girder.png)

The blue curve on the left is for a speed of $12\ \text{m/s}$, 23 knots. It crosses the frequency of the wet hull at a wave period of $5.8\ \text{s}$. Such waves are 53 m long and present in nearly every sea. The hull answers with a steady vibration that sailors call **springing**. The stresses are moderate, but they come 24 times a minute for years, and can use up a large part of the fatigue life. A designer who took the dry frequency would look for trouble at $4.4\ \text{s}$, among much smaller waves.

The other effect is more violent. When the bow comes out of the water and falls back, the bottom slams, and the hull rings on after the blow. This is **whipping**, sketched on the right for a damping of 1.5%. The vibration rides on the slow bending by the waves. Where the peaks add up, the hull bends more than the wave alone would bend it, here by about a quarter. The numbers are illustrative; what a slam does depends on the shape of the bow and the angle at which it hits.

Calculations of such effects range from a beam with strip-by-strip hydrodynamic coefficients to three-dimensional panel methods combined with finite elements, and, for slamming, to CFD with a free surface coupled to the hull.

## A Pipe with a Flow Inside

Turn on a garden hose too quickly, and the loose end begins to thrash about. The water in the hose does no more than follow the pipe. But if the pipe is bent, the water has to go round the bend, and this takes a force, $m_fU^2$ times the curvature. It pushes the pipe outward and bends it more.

For a pipe of bending stiffness $EI$ and mass $m_p$ per length, carrying the mass $m_f$ of fluid per length at the speed $U$, the balance of forces across the pipe is

```math
EI \frac{\partial^4y}{\partial x^4} + m_fU^2 \frac{\partial^2y}{\partial x^2} + 2m_fU
\frac{\partial^2y}{\partial x\,\partial t} + (m_f + m_p)
\frac{\partial^2y}{\partial t^2} = 0
```

The second term is the centrifugal force just described. It has exactly the form of a compressive load $m_fU^2$ on a [column](../strength_materials/buckling.md). The third is the Coriolis force on water that flows along a turning pipe.

If both ends rest on hinges, we can use what we know about columns. Euler's load is $\pi^2EI/L^2$, so the pipe buckles at

$$
U_{cr} = \frac{\pi}{L} \sqrt{\frac{EI}{m_f}}
$$

![Frequencies of a pipe held at both ends against flow speed, and growth rate of a hanging hose with a free end](../../../scripts/plots/fluid_loading_hydroelastic/pipe_conveying_fluid.png)

The left panel shows the way there. The first frequency falls with the speed and reaches zero at $U_{cr}$. The pipe has lost its stiffness.

**Example.** A steel pipe of 6 m between supports, 150 mm wide with a wall of 10 mm, has $EI = 2.27\times10^6\ \text{N m}^2$ and carries $13.3\ \text{kg}$ of water per metre. Then $U_{cr} = 217\ \text{m/s}$. Water pipes run at a few metres per second, so ordinary piping is safe by a wide margin. Its frequencies fall by $1 - \sqrt{1 - (U/U_{cr})^2}$, which is less than a thousandth.

With one end free, the pipe cannot buckle like a column. The jet that leaves the end always points along the last piece of pipe, and a force that follows the motion can do work on it. Below a critical speed the outflow takes energy out, and the pipe is damped. Above it the outflow puts energy in, and the hose flutters.

The right panel follows a rubber hose of 1.5 m that hangs straight down, 20 mm wide inside and 30 mm outside, with a modulus of $10\ \text{MPa}$. The growth rate was found by describing the shape with eight bending modes and computing eigenvalues. It is negative at first, more so the faster the water flows, and then it turns and crosses zero at $9.1\ \text{m/s}$. The weight of the hose helps to keep it straight. Without gravity the limit would be $6.0\ \text{m/s}$. A firefighter knows that the end must be held.

## A Rod in a Gap

The added mass of a cylinder in open water is equal to the displaced mass. Put the same cylinder into a tube of slightly larger radius $b$. When it moves to one side, the water has to rush around it through the narrow gap, and much faster than the rod itself. Its kinetic energy goes with the square of that speed. For concentric cylinders potential theory gives

$$
\frac{m_a}{\rho\pi a^2} = \frac{b^2 + a^2}{b^2 - a^2}
$$

![Added mass of a rod against the width of the gap around it, and first sloshing period of two tanks against the depth of the liquid](../../../scripts/plots/fluid_loading_hydroelastic/gap_and_tank.png)

At $b/a = 1.4$ this is 3.1 times the displaced mass, and at 1.1 it is 10.5. Control rods in reactors, shafts in seals and tubes in tight bundles have much lower frequencies than a table for open water suggests. In a very narrow gap friction must be added as well. It brings damping, which is often welcome.

## The Half-Filled Tank

Carry a tray of water across a room, and you learn quickly that water in a flat vessel has a rhythm of its own. In a rectangular tank of length $\ell$ filled to the depth $h$, the longest standing wave has half a wavelength between the walls, so $k = \pi/\ell$. Put this into the dispersion relation of [water waves](./wave_loading.md):

```math
T_1 = \frac{2\pi}{\sqrt{g\,\dfrac{\pi}{\ell}\tanh\dfrac{\pi h}{\ell}}}
```

A cargo tank 40 m long and filled to 10 m gives $8.8\ \text{s}$, at 20 m $7.5\ \text{s}$. A ship pitches and rolls with periods like these, as the band in the right panel shows. In resonance the liquid climbs the wall and hits the roof, with short and very high pressures that no two model tests reproduce exactly.

There are two remedies. A bulkhead that halves the length brings the period down to $5.3\ \text{s}$ at 10 m, out of the band. Tanks that cannot have bulkheads, such as those of many ships for liquefied gas, may only sail nearly full or nearly empty. Nearly full, there is no room for a wave, and nearly empty, the period is long and the moving mass small. The tanks of rockets and aircraft have the same problem, with the control system in place of the sea.

## How Much Modelling?

| Approach | Good for | Leaves out |
| --- | --- | --- |
| added mass from a table | first frequencies of submerged parts | damping, walls and neighbours |
| potential or acoustic fluid elements around a finite-element model | wet modes of tanks, hulls, dams | mean flow, large motion |
| panel method with the modes of the structure | ships and platforms in waves | slamming, breaking waves |
| CFD coupled with finite elements | slams, sloshing impacts, flexible blades | nothing in principle, but it is slow |

Start at the top. The added mass often settles whether there is a problem at all. If the last row is needed, the ratio of added mass to structural mass comes back in a new role: when it exceeds one, the simplest way of [coupling two programs](./fluid_structure_interaction.md) is unstable. The plate of 10 mm on 0.2 m of water used there keeps 35% of its first frequency and 84% of its tenth. Higher modes have shorter waves, which reach less deep into the water.

All formulas here assume small motion in a liquid without friction, away from a free surface unless stated. A free surface close to the body lowers the added mass at high frequency. A wall nearby raises it.

## Related Scripts

- [Hull, Pipe, Rod and Tank: Vibrating with Water](../../../scripts/plots/fluid_loading_hydroelastic/): computes how water changes the vibration of a ship's hull, of pipes that carry a flow, of a rod in a narrow gap and of the liquid in a tank.
- [Partitioned Fluid–Structure Coupling and the Added-Mass Instability](../../../scripts/algorithms/fluid_loading_partitioned_fsi/): couples a structure solver and a fluid solver through their interface in the Dirichlet–Neumann way used by partitioned FSI codes, and shows that explicit coupling becomes unstable once the added mass of the fluid exceeds the structural mass, whatever the time step, while implicit coupling with Aitken relaxation converges to the monolithic solution.
- [Ship Hull in Water](../../../scripts/plots/ship_hull_in_water/): draws a side view of a ship hull and the waves it makes at three Froude numbers $Fr = U/\sqrt{gL}$.

## Exercises

**Exercise 1.** A closed steel pipe of 0.5 m outer diameter weighs 150 kg/m. By how much does its frequency fall when it is put into sea water (1025 kg/m³)? What if the pipe is also flooded, with an inner diameter of 0.48 m?

<details>
<summary>Answer</summary>

The added mass is $1025 \times \pi \times 0.25^2 = 201$ kg/m, and $\sqrt{150/351} = 0.653$: a drop of 35%. The water inside weighs $1025 \times \pi \times 0.24^2 = 185$ kg/m and moves along like a solid, so $\sqrt{150/536} = 0.529$: a drop of 47%.

</details>

**Exercise 2.** The ship of this note slows down from 12 to 6 m/s. At which wave period does springing occur now?

<details>
<summary>Answer</summary>

With $\omega_e = 2\pi \times 0.400 = 2.513$ rad/s, solve $\omega + 6\omega^2/9.81 = 2.513$: $\omega = 1.368$ rad/s and $T = 4.6$ s. The waves are 33 m long instead of 53 m and usually much lower. Slowing down is what the crew can do.

</details>

**Exercise 3.** How long would the span of the steel pipe in the example have to be to buckle at 10 m/s?

<details>
<summary>Answer</summary>

$L = (\pi/10)\sqrt{2.27\times10^6/13.3} = 130$ m. Long before that its weight would break it. The formula matters for soft tubes, not for steel.

</details>

**Exercise 4.** A buoy that extracts energy from waves is excited in resonance by a force of amplitude $F$. It loses energy to the waves it radiates, with the damping constant $b_r$, and a generator adds the constant $b_p$. Which $b_p$ yields the most power? Evaluate it for $F = 500$ kN and $b_r = 200$ kN s/m.

<details>
<summary>Answer</summary>

In resonance the velocity has the amplitude $F/(b_r + b_p)$, and the generator takes $P = \frac12b_pF^2/(b_r + b_p)^2$. The derivative vanishes for $b_p = b_r$, and $P = F^2/(8b_r) = 156$ kW. A good absorber of waves must also be a good maker of waves.

</details>

**Exercise 5.** Which wire stiffness keeps the period of the module in the example below 1.0 s under water? What period results if the added mass is forgotten in the design?

<details>
<summary>Answer</summary>

$`k = 4\pi^2 \times 27\,546/1.0^2 = 1.09`$ MN/m. Without the added mass one would choose $`4\pi^2 \times 15\,000 = 0.59`$ MN/m, and the module would bob with $`\sqrt{27\,546/15\,000} = 1.36`$ s.

</details>

## References

- Bishop, R. E. D., and Price, W. G., *Hydroelasticity of Ships*, Cambridge University Press, 1979.
- Newman, J. N., *Marine Hydrodynamics*, MIT Press, 1977.
- Faltinsen, O. M., *Sea Loads on Ships and Offshore Structures*, Cambridge University Press, 1990.
- Faltinsen, O. M., and Timokha, A. N., *Sloshing*, Cambridge University Press, 2009.
- Païdoussis, M. P., *Fluid-Structure Interactions: Slender Structures and Axial Flow*, Vol. 1, Academic Press, 1998.
- Blevins, R. D., *Formulas for Natural Frequency and Mode Shape*, Van Nostrand Reinhold, 1979.
- Sumer, B. M., and Fredsøe, J., *Hydrodynamics Around Cylindrical Structures*, revised ed., World Scientific, 2006.
- Rao, S. S., *Mechanical Vibrations*, 6th ed., Pearson, 2017.
