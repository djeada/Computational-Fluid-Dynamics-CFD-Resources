# Bearings and Lubrication

In 1883 Beauchamp Tower was testing how much friction a loaded railway axle has in its bearing. He had drilled a hole through the top of the bearing for a lubricator, and before it was fitted, oil began to well up out of the hole while the axle turned. He hammered in a wooden plug. The oil slowly pushed it out again. A pressure gauge screwed into the hole went off its scale.

There was no pump. The turning axle itself had pressed oil into the narrow gap, with enough force to carry the load without touching the metal at all. Three years later Osborne Reynolds explained how, and his equation still designs the bearings of ships and power stations.

This note treats the two ways to hold a shaft. One puts balls in between, and then the question is how long they last. The other lets the shaft float, and then the question is how thin the film gets.

## Balls and Rollers

A ball touches its race at a tiny spot, under a pressure of a few gigapascals. Each passage of a ball squeezes the same metal once more, and one day a crack below the surface breaks out as a small pit. The bearing becomes loud and is finished. It has died of [fatigue](../strength_materials/fatigue.md), and fatigue is a matter of chance: identical bearings in identical machines last very different times.

So the catalogue does not promise a life. It gives the **rating life** $L_{10}$, in millions of turns, which 90 of 100 bearings reach. Experiments show that it depends strongly on the load $P$:

$$
L_{10} = \left(\frac{C}{P}\right)^p,
\qquad p = 3 \text{ for balls}, \quad p = \tfrac{10}{3} \text{ for rollers}
$$

The **dynamic load rating** $C$ comes from the catalogue. It is the load at which the rating life would be one million turns, eleven hours for a motor at 1500 rpm. No one loads a bearing like that.

If an axial load $F_a$ acts besides the radial one $F_r$, a combined load $P = XF_r + YF_a$ does the same harm. The factors are in the catalogue as well.

### An Example

A deep-groove ball bearing has $C = 29.1$ kN. It carries $F_r = 5$ kN and $F_a = 2$ kN at 1800 rpm. For this ratio of the loads the catalogue gives typical values of $X = 0.56$ and $Y = 1.45$, so

$$
P = 0.56 \times 5 + 1.45 \times 2 = 5.70\ \text{kN},
\qquad L_{10} = \left(\frac{29.1}{5.70}\right)^3 = 133 \text{ million turns}
$$

At 1800 rpm that is $133 \times 10^6/(60 \times 1800) = 1230$ hours, seven weeks of continuous running. Too short: machines that run in one shift are usually designed for 20 000 hours or more.

![Rating life against load for balls and rollers, and the share of bearings still running against time](../../../scripts/algorithms/bearings_journal_reynolds/bearing_life.png)

In the left panel, read off what half the load would do: eight times the life. Because of the third power, everything that adds load without being on the drawing (a misaligned shaft, a belt that is too tight, a bent housing) costs a great deal of life. The reverse is good news. For 20 000 hours at 5.70 kN one needs $C = 5.70 \times 2160^{1/3} = 73.7$ kN, two and a half times as much rating for sixteen times the life.

The right panel shows the scatter, with the usual statistical law (a Weibull distribution, here with the exponent 1.5). At the rating life 10% have failed. Half of them are still running at three and a half times that. If one failure in ten is too many, multiply the life by a factor $a_1$. ISO 281 gives 0.64 for 95% and 0.25 for 99% reliability, slightly kinder than this curve.

### Which Bearing

|  | carries | typical use |
| --- | --- | --- |
| deep-groove ball | radial, some axial both ways | motors, everything ordinary |
| angular-contact ball | radial and axial one way, used in pairs | machine-tool spindles |
| cylindrical roller | heavy radial, no axial | lets the shaft expand |
| tapered roller | heavy radial and axial, used in pairs | wheel hubs, gear shafts |
| spherical roller | very heavy, forgives a tilted shaft | crushers, rolling mills |
| needle roller | heavy radial in little space | gearboxes |
| thrust ball or roller | axial only | vertical shafts |

A shaft needs one bearing that fixes it along its axis and one that lets it grow when it gets warm. Two fixed ones press against each other until one gives up.

A bearing that stands still under a load can be dented by the balls. For this there is a static rating $C_0$. And life is not only load: grit in the grease or a missing film shortens it many times over, which the standard covers with a further factor.

## A Shaft That Floats

Now Tower's axle. A shaft of radius $R$ turns in a hole of radius $R + c$, with a clearance $c$ of about a thousandth of the radius. The load pushes the shaft to one side by $e$. With $\varepsilon = e/c$, and the angle $\theta$ measured in the direction of rotation from the widest place, the gap is

```math
h = c\,(1 + \varepsilon\cos\theta)
```

Oil sticks to the shaft and is dragged into the narrowing gap. More is dragged in than can get out through the narrow end, so pressure builds up until it holds the surplus back. This is the whole secret, and it needs three things: motion, viscosity and a gap that narrows. A sheet of paper that glides across a table on its own cushion of air does the same.

### The Equation of the Film

Unroll the film, with $x$ along the motion, $z$ along the shaft and $y$ across the gap. The gap is a thousand times thinner than long. In the [Navier–Stokes equations](../../fluid_mechanics/governing_equations/navier_stokes.md) nearly everything then drops out. Inertia is small against viscosity, and the pressure is the same all the way across the film. What remains is

$$
\frac{\partial p}{\partial x} = \mu \frac{\partial^2 u}{\partial y^2},
\qquad \frac{\partial p}{\partial z} = \mu \frac{\partial^2 w}{\partial y^2}
$$

These are the [flows between two plates](../../fluid_mechanics/governing_equations/navier_stokes.md#exact-solutions). The oil moves with the speed $U$ of the shaft at $y = 0$ and rests at $y = h$. Integrating across the gap gives the flow per unit width:

$$
q_x = \frac{Uh}{2} - \frac{h^3}{12\mu} \frac{\partial p}{\partial x},
\qquad q_z = -\frac{h^3}{12\mu} \frac{\partial p}{\partial z}
$$

The first term is the dragged oil, the others are driven by pressure. What flows into a small piece of the film must flow out again, or push the surfaces apart, $\partial q_x/\partial x + \partial q_z/\partial z + \partial h/\partial t = 0$. This is the **Reynolds equation**:

$$
\frac{\partial}{\partial x}\left(h^3 \frac{\partial p}{\partial x}\right) +
\frac{\partial}{\partial z}\left(h^3 \frac{\partial p}{\partial z}\right) = 6\mu U
\frac{\partial h}{\partial x} + 12\mu \frac{\partial h}{\partial t}
$$

The two terms on the right are the two ways to make pressure: a gap that narrows along the motion, and a gap that is being closed. The second one carries the piston pins of an engine, which only rock to and fro. If neither happens, there is no pressure and no load can be carried. A shaft running exactly in the middle of its hole carries nothing.

### Oil Does Not Pull

For a very long bearing the equation can be integrated by hand. Sommerfeld did it in 1904. The result, the dashed curve below, has a hill of pressure in front of the narrowest place and an equally deep valley of suction behind it.

![Film pressure for three models, and Sommerfeld number against eccentricity](../../../scripts/algorithms/bearings_journal_reynolds/bearings_journal_reynolds.png)

Real oil cannot be pulled like that. It breaks up into streaks with gas between them, and the pressure there stays near that of the surroundings. The solid curves require $p \ge 0$ and let the film end where both the pressure and its slope vanish. This changes more than the valley. The dashed curve, taken seriously, would move the shaft exactly sideways under its load, because hill and valley cancel along the line through the two centres. With the orange one the shaft moves at an angle, as in a real bearing.

The blue curve is a bearing as long as its diameter. Oil also escapes at the two ends, and the pressure is about half that of the long bearing.

All bearings of the same proportions lie on one curve if the load is written as the **Sommerfeld number**

$$
S = \frac{\mu N}{p_m}\left(\frac{R}{c}\right)^2
$$

with $N$ the turns per second and $p_m = W/(2RL)$ the load per projected area. The right panel shows it against the eccentricity. A heavy load or a slow, thin oil means a small $S$, and the shaft runs close to the wall. The crosses are the values that Raimondi and Boyd computed in 1958, which are still used in design. Our own solution lies within 1.5% of them. Neither of the two easy formulas, for very long and very short bearings, is any good at $L = D$.

### An Example

A journal of 80 mm diameter and 80 mm length carries 10 kN at 1200 rpm. The clearance is 0.06 mm and the oil has $\mu = 0.025$ Pa·s when warm. Then $`p_m = 10\,000/0.0064 = 1.56`$ MPa, $N = 20$ s⁻¹, $R/c = 667$ and

```math
S = \frac{0.025 \times 20}{1.5625 \times 10^6} \times 667^2 = 0.142
```

The table of Raimondi and Boyd has $S = 0.264$ at $\varepsilon = 0.4$ and $0.121$ at $0.6$. Interpolating in $\ln S$ gives $\varepsilon = 0.56$, and so does the computation. The thinnest film is

```math
h_{\min} = c\,(1 - \varepsilon) = 60 \times 0.44 = 26\ \text{µm}
```

That is about a third of a human hair, and many times the roughness of a ground shaft.

![Film pressure around the journal, and on its unrolled surface](../../../scripts/algorithms/bearings_journal_reynolds/journal_film.png)

The left panel shows the pressure at mid-length, with the clearance drawn a hundred times too large. The shaft turns counter-clockwise and is pushed down. It moves down *and to the right*, $53^\circ$ away from the load, because the oil is squeezed up to its highest pressure before it reaches the narrowest place. The peak is 3.6 MPa, more than twice the mean. If a hole for the oil supply were drilled there, the oil would come out, as Tower's did. Oil is fed in where the gap is wide.

## What the Oil Costs

For a light load the shaft runs nearly in the middle, and the friction is easy: the stress $\mu\omega R/c$ on the whole surface. As a friction coefficient this is Petroff's law,

```math
f = 2\pi^2\, \frac{\mu N}{p_m}\, \frac{R}{c}
```

For the example it gives 0.0042. The real shaft runs off-centre, where the film is thinner on one side, and the computation gives 0.0054. That is a hundred times less than dry steel. Still, it turns 270 W into heat, inside the film, and warm oil is thin. So a design goes in circles: guess the temperature, find $\mu$, compute the friction and the flow, find the temperature, repeat.

![Friction coefficient against speed and load, computed for a full film and sketched where the surfaces touch](../../../scripts/algorithms/bearings_journal_reynolds/journal_friction.png)

This is the **Stribeck curve**, for $R/c = 1000$. The blue part is computed; the dotted part is a sketch of what measurements show. Come from the right. As the speed falls, the friction falls too, and the film gets thinner. At some point it is no thicker than the roughness, the peaks begin to touch, and the friction rises by a factor of a hundred.

The minimum looks tempting, and it is a dangerous place to work. On the right of it, a bearing that gets warmer has thinner oil, less friction, and cools down again. On the left, less viscosity means more contact, more friction and more heat, and it ends with a seized shaft. Bearings are run well to the right. Every start and stop passes through the red region, and this is when they wear.

## The Film Between Balls

A ball on its race presses on a spot so small that the simple theory predicts no film whatever. There is one nevertheless. Under a gigapascal oil becomes thousands of times more viscous, almost a solid, and the steel flattens. The oil has no time to get out. This **elastohydrodynamic** film is 0.1 to 1 µm thick. Hamrock and Dowson fitted computed solutions with

```math
\frac{h_{\min}}{R_x} = 3.63\, U^{0.68}\, G^{0.49}\, W^{-0.073}\left(1 - e^{-0.68k}\right)
```

where $U$, $G$ and $W$ are dimensionless forms of the speed, of the way the oil thickens under pressure, and of the load, $R_x$ is the effective radius of curvature and $k$ describes the shape of the contact spot. Look at the exponents. The speed matters, the load hardly at all: ten times the load thins the film by 15%.

Whether it suffices depends on the roughness. The film is compared with the combined roughness of both surfaces, $\Lambda = h_{\min}/\sqrt{R_{q1}^2 + R_{q2}^2}$. Above about 3 the surfaces are apart, below 1 they touch. The life of a rolling bearing depends strongly on this number.

## What Has Been Left Out

The film theory took the shaft as straight and parallel to its bearing. If one end of the example sits 53 µm lower than the other, a slope of one in fifteen hundred, it touches at the edge. The theory took the viscosity as constant, although that of a mineral oil may fall by half when it warms by twenty degrees. And it took the flow as laminar, which is wrong for the largest turbine bearings.

The film also acts as a spring and a damper for the shaft, and not always a kind one. At high speed and light load it can drive the shaft round in its clearance. That story belongs to [Rotating Machinery](./rotating_machinery.md).

## Related Scripts

- [Journal Bearing Reynolds Equation](../../../scripts/algorithms/bearings_journal_reynolds/): solves the Reynolds equation with film rupture, compares it with the classical solutions, and draws the life of rolling bearings.

## Exercises

**Exercise 1.** A ball bearing carries 3.5 kN at 1450 rpm and must last 20 000 hours. Which load rating does it need? Which, if 99% shall survive?

<details>
<summary>Answer</summary>

$`60 \times 1450 \times 20\,000 = 1740`$ million turns, so $C = 3.5 \times 1740^{1/3} = 42.1$ kN. With $a_1 = 0.25$ the rating life has to be 6960 million turns, and $C = 3.5 \times 6960^{1/3} = 66.8$ kN.

</details>

**Exercise 2.** A machine has five bearings, each with a reliability of 90% over ten years. What are the chances that it runs for ten years without a bearing failure?

<details>
<summary>Answer</summary>

All five must survive: $`0.9^5 = 59\%`$. The rating life of a machine is shorter than that of its bearings.

</details>

**Exercise 3.** The journal bearing of the example is slowed down from 1200 to 300 rpm, with the oil at the same temperature. Use $\varepsilon = 0.8$ at $S = 0.0446$ and $0.9$ at $0.0188$ to estimate the thinnest film.

<details>
<summary>Answer</summary>

$S = 0.142/4 = 0.0356$. Interpolating in $\ln S$,

```math
\varepsilon = 0.8 + 0.1 \times \frac{\ln(0.0446/0.0356)}{\ln(0.0446/0.0188)} = 0.826
```

(the solver gives 0.832), so $h_{\min} = 60 \times 0.174 = 10$ µm. A quarter of the speed has cost more than half of the film. A more viscous oil would help.

</details>

**Exercise 4.** Show with the Reynolds equation that two flat, parallel plates sliding past each other carry no load. What happens when one of them is pushed towards the other?

<details>
<summary>Answer</summary>

With $h$ constant in space and time the right side is zero, and the pressure that satisfies the equation with zero at all edges is zero everywhere. If the gap closes, $\partial h/\partial t < 0$ acts like a source of oil and gives $\nabla^2 p = 12\mu\dot{h}/h^3$, a hill of pressure that resists. It grows with $1/h^3$: it takes a long time to squeeze out the last of a film.

</details>

**Exercise 5.** The film in a rolling contact is 0.35 µm thick, and the surfaces have a roughness of 0.10 and 0.15 µm. Are they separated? By how much must the speed rise for $\Lambda = 3$?

<details>
<summary>Answer</summary>

$\Lambda = 0.35/\sqrt{0.10^2 + 0.15^2} = 1.94$, so the highest peaks touch. The film has to grow by the factor 1.55, and with $h \propto U^{0.68}$ the speed by $1.55^{1/0.68} = 1.9$. Smoother surfaces are cheaper.

</details>

## References

- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020. Chapters 11 and 12.
- Hamrock, B. J., Schmid, S. R., and Jacobson, B. O., *Fundamentals of Fluid Film Lubrication*, 2nd ed., Marcel Dekker, 2004.
- Szeri, A. Z., *Fluid Film Lubrication*, 2nd ed., Cambridge University Press, 2010.
- Raimondi, A. A., and Boyd, J., "A solution for the finite journal bearing and its application to analysis and design", Parts I–III, *ASLE Transactions*, 1(1), 1958.
- Tower, B., "First report on friction experiments", *Proceedings of the Institution of Mechanical Engineers*, 34, 632–659, 1883.
- Reynolds, O., "On the theory of lubrication and its application to Mr. Beauchamp Tower's experiments", *Philosophical Transactions of the Royal Society of London*, 177, 157–234, 1886.
- Harris, T. A., and Kotzalas, M. N., *Rolling Bearing Analysis*, 5th ed., CRC Press, 2006.
- ISO 281:2007, *Rolling bearings — Dynamic load ratings and rating life*, International Organization for Standardization, 2007.
