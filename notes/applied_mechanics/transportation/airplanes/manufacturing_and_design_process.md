# Aircraft Design and Manufacturing

An airline would like an airplane that carries 150 passengers over 5000 km. How heavy will it be?

The question seems impossible to answer before the airplane is designed, and no design can start without the answer, because the wing, the engines and the landing gear all have to be sized for the weight. Engineers get out of this circle by guessing, computing the consequences, and correcting the guess. In a sense the whole development of an aircraft works like that. It starts with a few numbers on one page and goes round and round, each time with more detail, until there are drawings of a million parts and a machine that flies.

This note follows that path. The first two steps, weight and wing, can be done here in full. The later ones are described more briefly: how the shape is tested, how strong it must be, and how it is made.

## The First Number: Weight

The take-off weight consists of the payload with the crew, the fuel, and the empty airplane:

$$
W_0 = W_p + W_f + W_e \quad\Longrightarrow\quad W_0 = \frac{W_p}{1 - W_f/W_0 - W_e/W_0}
$$

The second form looks like a trick, but it is useful. The payload is known, and the two *fractions* are much easier to guess than the weights. (As usual in this field, "weights" are given in kilograms.)

**Fuel.** Let the engines burn $c$ kilograms of fuel per second for each newton of thrust. In cruise the thrust equals the drag, and the drag is the weight divided by $L/D$. The airplane gets lighter at the rate

```math
\frac{dW}{dt} = -\frac{c\,g\,W}{L/D}
```

During $dt$ it flies $`V\,dt`$. Dividing the two and integrating from the initial weight $W_i$ to the final $W_f$ at constant speed and $L/D$ gives the **Breguet equation** for the range:

```math
R = \frac{V}{c\,g}\,\frac{L}{D}\,\ln\frac{W_i}{W_f}
```

Three crafts meet in this line: the engine builders in $V/c$, the aerodynamicists in $L/D$, the structural engineers in the logarithm.

For our airliner take $V = 230$ m/s, $L/D = 17$ and $c = 1.6\times10^{-5}$ kg/(N s), typical values for modern jets. For 5000 km

$$
\frac{W_f}{W_i} = \exp\left(-\frac{5\times10^6 \times 1.6\times10^{-5} \times 9.81}{230 \times 17}\right) = 0.818
$$

Take-off, climb and landing burn a little as well. Raymer's textbook suggests factors of 0.970, 0.985 and 0.995 for them. Together 0.778 of the weight is left at the end. With 6% for reserves the fuel fraction is $1.06 \times (1 - 0.778) = 0.236$.

**Empty weight.** Here experience must help. When the empty fractions of existing jet transports are plotted against their weight, they fall close to $`W_e/W_0 = 1.02\,W_0^{-0.06}`$ with $W_0$ in pounds (Raymer). Larger airplanes are slightly better.

Now guess. For 50 000 kg the formula gives an empty fraction of 0.508. With a payload of 15 500 kg, $`W_0 = 15\,500/(1 - 0.236 - 0.508) = 60\,500`$ kg. That disagrees with the guess, so take it as the next one: 59 200, then 59 300, and there it stays. The airplane will weigh about 59.3 t, of which 29.8 t is structure, engines and systems, and 14.0 t fuel.

![Guessed and resulting take-off weight for two ranges, and the take-off weight against range for three lift-to-drag ratios](../../../../scripts/plots/aircraft_design_constraint_diagram/aircraft_takeoff_weight.png)

On the left the iteration is a picture. The answer lies where the curve crosses the diagonal. On the right you see how the weight reacts to the range. For 9000 km it is 100 t, for 12 000 km 171 t. More fuel needs a stronger wing and larger engines, which need more fuel. With $L/D = 15$ the curve ends shortly before 13 000 km. Beyond, there is no solution at any weight. The airplane cannot be built with this technology, however large we make it.

The feedback works in small things too. Each additional kilogram of payload costs 3.4 kg at take-off. If the empty airplane turns out 5% heavier than hoped, the design weight grows not by 1.5 t but by 5.5 t. One point more in $L/D$ saves 1.8 t on every flight. This is why weight engineers fight for grams and aerodynamicists for tenths of a percent.

## The Second Step: Wing and Engine

How large should the wing be, and how strong the engines? Divide both by the weight, and we have two unknowns, the **wing loading** $W/S$ and the **thrust-to-weight ratio** $T/W$. Every requirement on the performance becomes a curve in the plane of these two.

In level flight the thrust must equal the drag. With the polar $C_D = C_{D0} + kC_L^2$ from [How Airplanes Fly](how_airplanes_work.md#the-bill-in-one-formula) and the dynamic pressure $q = \frac12\rho V^2$,

```math
\frac TW = \frac{q\,C_{D0}}{W/S} + \frac kq\, \frac WS
```

A climb at the rate $V_V$ adds $V_V/V$. A steady turn at the load factor $n$ multiplies the last term by $n^2$. For the take-off run of length $S_G$ the airplane has to be accelerated to the lift-off speed, which costs $V_{LOF}^2/(2gS_G)$ on average, plus drag and rolling friction. And the landing speed limits the wing loading directly, whatever the engine: $W/S \le \frac12\rho V_s^2C_{L,max}$. For cruise at height one must also allow for the thinner air, in which the engine gives less, and for the fuel already burned.

![Constraint diagram of a light business jet, and the Breguet range against the lift-to-drag ratio](../../../../scripts/plots/aircraft_design_constraint_diagram/aircraft_design_constraint_diagram.png)

The left panel is for a light business jet that shall take off with a ground run of 900 m, climb at 12 m/s, cruise at 210 m/s at 11 km and stall at no more than 48 m/s. Above all curves and left of the red line every wish is granted. The least engine is needed at the lower corner, where take-off and cruise meet: $W/S = 2327$ N/m² and $T/W = 0.221$.

A jet of 10 t would then have a wing of 42 m² and engines with 21.7 kN of thrust at take-off. Follow the curves to see who pushes in which direction. A smaller wing (to the right) cruises better but needs a long runway. A larger one takes off easily and drags its unused area through the cruise. The climb requirement does not matter here. It has 12% to spare, and relaxing it would gain nothing. That may be the most useful thing the diagram tells a designer: which demand is expensive.

The curves rest on assumed coefficients, so the corner is a starting point and not a result. A real design stays a little away from it.

## Freezing the Shape

These first calculations are the **conceptual design**. A few dozen people compare configurations for some months. When one has won, **preliminary design** gives it a real shape and a real structure, with hundreds of people, and at its end the outer shape is frozen. **Detail design** then draws every bracket. The effort grows with each phase, while the freedom to change things shrinks. By the time most of the money is being spent, most of its fate has been decided.

The tools follow the same line. At first there are handbook formulas and panel methods, which are fast enough to try a thousand wings. During preliminary design come computations of the whole airplane with the [Reynolds-averaged equations](../../../numerical/cfd/turbulence_modeling.md), and models in wind tunnels. Later the computer fills tables with loads for thousands of combinations of speed, angle and rudder position.

Tunnel and computer complement each other. A tunnel uses real air, but a model at 1:20 has a Reynolds number twenty times too small unless the gas is compressed or cooled ([The Reynolds Number in Flight](reynolds_number.md#the-model-in-the-wind-tunnel)). A computation has the right Reynolds number and shows the whole flow, but it relies on a turbulence model, which is least trustworthy exactly where the flow separates, at the largest lift and in buffet. So the computation is first [checked against the tunnel](../../../numerical/cfd/verification_and_validation.md) and then carried on to flight conditions.

## How Strong?

Ordinary loads do not size an airplane. Rare ones do: a sharp pull, a gust, a hard landing. The worst that is expected in service is called the **limit load**. For large transport airplanes the American rules (14 CFR 25.337) require a load factor of

```math
n = 2.1 + \frac{24\,000}{W + 10\,000}
```

with $W$ in pounds, but at least 2.5 and never more than 3.8. Our airliner weighs 131 000 lb and falls under the minimum, 2.5. So its wing must carry two and a half times the weight of the airplane without being bent for good. It must also carry 1.5 times this, the **ultimate load**, for three seconds without breaking. In the test of a complete airframe the wing tips of a large airliner rise by several metres before that point.

Breaking once is not the only danger. A fuselage is inflated and emptied on each flight, tens of thousands of times, and small cracks grow in this rhythm ([Fatigue](../../strength_materials/fatigue.md)). The structure is therefore designed so that a crack is found by inspection long before it becomes dangerous, and a second airframe is loaded in a rig through several lifetimes to prove it.

The authority, in the United States the FAA and in Europe EASA, compares all this with its rules, paragraph by paragraph. For each one the manufacturer shows compliance by analysis, ground test or flight test. The first airplanes then fly for a year or more: at the stall, at the highest speed with the wing deliberately shaken to look for flutter, with an engine stopped, in ice, heat and cold. At the end stands the type certificate.

## What It Is Made Of

A material for airplanes should be stiff and strong for its weight, but it also must forgive cracks, resist corrosion, and be affordable in the shape that is needed.

| Material | $\rho$ (kg/m³) | $E$ (GPa) | $E/\rho$ (10⁶ m²/s²) | Used for |
| --- | --- | --- | --- | --- |
| aluminium 2024-T3 | 2780 | 73 | 26 | fuselage skin, lower wing skin; tolerates cracks well |
| aluminium 7075-T6 | 2810 | 72 | 26 | upper wing skin, frames; stronger, less tolerant |
| titanium Ti-6Al-4V | 4430 | 114 | 26 | hot or highly loaded fittings, neighbours of carbon fibre |
| steel, high strength | 7800 | 205 | 26 | landing gear |
| carbon fibre laminate, equal in all directions | 1600 | 50–70 | 31–44 | wings, tails, fuselages |

The values are typical. Look at the fourth column. All the metals have the same stiffness per weight. A metal airplane does not get stiffer by changing the metal, only by changing the shape. Carbon fibre breaks this rule, and much more so when most of the fibres are laid in the direction of the load. It also hardly suffers from fatigue. In return it hides damage: a dropped tool can split layers inside while the surface looks sound. About half the structural weight of the Boeing 787 and of the Airbus A350 is composite.

## Building It

Metal parts begin as plate, forging or sheet. A long wing spar may be milled from one piece of plate, with nine tenths of the metal ending as chips. That sounds wasteful, but it replaces hundreds of small parts and the fasteners between them. Skins are stretched over forms, and stringers are rolled.

Carbon fibre parts grow layer by layer. A machine lays tape soaked with resin on a mould, each layer in its own direction. The part is sealed in a bag, evacuated and baked in an **autoclave**, a pressurized oven, at around 180 °C for common resins. Then it is trimmed and scanned with ultrasound for bubbles and separated layers.

Panels become wing boxes and fuselage sections, and these meet in final assembly. Most joints are still riveted or bolted, by the hundred thousand and more in a large airliner. Fasteners can be inspected and replaced, which is hard to say of glue. Laser instruments hold the big parts in position to a fraction of a millimetre, and where two composite parts do not quite meet, the gap is filled with a shim. Pulling it shut with bolts would leave a stress in the structure that nobody had calculated.

Then the airplane is painted, tested on the ground and flown. Its weight is measured, too. After several years of work somebody finally learns whether the first number was right.

## Related Scripts

- [Aircraft Design Constraint Diagram](../../../../scripts/plots/aircraft_design_constraint_diagram/): closes the weight balance, draws the constraint diagram and finds its corner.

## Exercises

**Exercise 1.** An airliner starts its cruise at 70 000 kg with 15 000 kg of fuel for the cruise. It flies at 230 m/s with $L/D = 18$ and $c = 1.6\times10^{-5}$ kg/(N s). How far does it get? Which fuel load would be needed for 6000 km?

<details>
<summary>Answer</summary>

$V/(cg) = 1.465\times10^6$ m, so $R = 1.465\times10^6 \times 18 \times \ln(70/55) = 6360$ km. For 6000 km, $W_i/W_f = \exp(6/(1.465 \times 18)) = 1.255$, and the fuel is $`70\,000 \times (1 - 1/1.255) = 14\,200`$ kg.

</details>

**Exercise 2.** Show from the cruise equation that the least thrust is needed at $W/S = q\sqrt{C_{D0}/k}$. Evaluate it for $\rho = 0.38$ kg/m³, $V = 230$ m/s, $C_{D0} = 0.020$ and $k = 0.0442$. Why do airliners have a larger wing than this?

<details>
<summary>Answer</summary>

At the minimum of $Ax + B/x$ the two terms are equal: $qC_{D0}/(W/S) = (k/q)(W/S)$. With $`q = 10\,050`$ Pa, $`W/S = 10\,050 \times 0.673 = 6760`$ N/m², and $T/W = 2\sqrt{kC_{D0}} = 0.0595$. This is flight at the best $L/D$, 16.8. Such a small wing would take off and land very fast. Take-off and landing decide, and the flaps can only partly make up for it.

</details>

**Exercise 3.** Compare the induced drag at $C_L = 0.5$ and $e = 0.8$ for aspect ratios 9 and 11. What speaks against 20?

<details>
<summary>Answer</summary>

$C_{Di} = 0.25/(\pi \times 0.8 \times AR)$ is 0.0111 and 0.0090, 18% less. A longer wing carries its lift further out, so the bending moment at the root grows while the box that must carry it gets thinner. It becomes heavier and more flexible, holds less fuel, and no longer fits between two gates at the airport. Some recent airplanes fold their wing tips for this reason.

</details>

**Exercise 4.** An aluminium part follows $`\sigma = 1000\,(2N)^{-0.1}`$ MPa, with the stress amplitude $\sigma$ and the number of cycles $N$. How many cycles does it survive at 250 MPa? What does a reduction of the stress by 10% bring?

<details>
<summary>Answer</summary>

$2N = (1000/250)^{10} = 1.05\times10^6$, so $N = 5.2\times10^5$. At 225 MPa the life grows by $(1/0.9)^{10} = 2.9$ to $1.5\times10^6$ cycles. A tenth of the stress is worth two extra lives, which is why the edge of every rivet hole gets so much attention.

</details>

**Exercise 5.** Find $W_0$ for the airliner by iteration if new engines reduce $c$ by 10%.

<details>
<summary>Answer</summary>

The exponent falls from 0.2007 to 0.1806, the cruise ratio rises to 0.835, the mission ratio to 0.794 and the fuel fraction falls to 0.219. Starting at 59 300 kg with $W_e/W_0 = 0.503$: $`15\,500/0.278 = 55\,700`$ kg; the next step gives 56 100, and there it stays. The fuel falls from 14.0 to 12.3 t, by 12%, more than the engines alone would give.

</details>

## References

- Raymer, D. P., *Aircraft Design: A Conceptual Approach*, 6th ed., American Institute of Aeronautics and Astronautics, 2018.
- Gudmundsson, S., *General Aviation Aircraft Design: Applied Methods and Procedures*, Butterworth-Heinemann, 2014.
- Anderson, J. D., Jr., *Aircraft Performance and Design*, McGraw-Hill, 1999.
- Torenbeek, E., *Synthesis of Subsonic Airplane Design*, Delft University Press, 1982.
- Megson, T. H. G., *Aircraft Structures for Engineering Students*, 6th ed., Butterworth-Heinemann, 2017.
- Niu, M. C. Y., *Airframe Structural Design*, 2nd ed., Conmilit Press, 1999.
- Dowling, N. E., *Mechanical Behavior of Materials*, 4th ed., Pearson, 2013.
- U.S. Code of Federal Regulations, Title 14, Part 25, *Airworthiness Standards: Transport Category Airplanes*, §§ 25.305 and 25.337.
