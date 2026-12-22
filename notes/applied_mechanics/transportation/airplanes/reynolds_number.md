# The Reynolds Number in Flight

Build an exact copy of a light aircraft at one tenth of its size, with every curve of the wing right to a hair, and blow air at it at the speed of the real one. Then measure its drag, scale it up, and you will be wrong. The model pays about a third more drag for its wing sections than the airplane will, and it stalls earlier.

Nothing is wrong with the model. The air is at fault. Its viscosity did not shrink with the wing. This note explains the one number that keeps the account of size, speed and viscosity, and what it does to wings from that of a fruit fly to that of an airliner.

## One Number for Size, Speed and Air

Write the equation of motion of the air with all lengths measured in chords $c$ and all speeds in flight speeds $V$. For steady incompressible flow it becomes

```math
(\mathbf{u}\cdot\nabla)\mathbf{u} = -\nabla p + \frac{1}{Re}\nabla^2\mathbf{u},
\qquad
Re = \frac{\rho V c}{\mu} = \frac{Vc}{\nu}
```

Density $\rho$, viscosity $\mu$, speed and size have disappeared from the equation except in this one combination, the **Reynolds number**. ($\nu = \mu/\rho$ is the kinematic viscosity.) Two wings of the same shape at the same angle and the same $Re$ have the same flow in dimensionless form, and so the same lift and drag coefficients. [Dimensional Analysis](../../../fluid_mechanics/dimensions.md) shows how to find such numbers in general.

$Re$ compares two influences. Inertia lets a parcel of air keep its motion, viscosity makes it follow its neighbours. For a light aircraft with a chord of 1.5 m at 55 m/s near the ground, with $\nu = 1.46\times10^{-5}$ m²/s,

$$
Re = \frac{55 \times 1.5}{1.46\times10^{-5}} = 5.6\times10^6
$$

One is tempted to conclude that viscosity does not matter. In most of the flow it does not. But the air touching the wing is at rest, and in between there must be a layer in which it does. A [laminar boundary layer](../../../fluid_mechanics/viscous_flow/boundary_layers.md) of length $x$ has a thickness $5x/\sqrt{Re_x}$. A large Reynolds number does not switch viscosity off. It presses its influence into a thin layer, here two thousandths of the chord if the layer stayed laminar. Everything that follows is about what this layer does.

## From Fruit Fly to Airliner

![Chord Reynolds numbers of fourteen flyers, and the friction of a flat plate over the same range](../../../../scripts/plots/airplane_reynolds_number_scale/airplane_reynolds_number_scale.png)

The left panel places fourteen flyers on one scale. The chords and speeds are typical values, not measurements of particular species or types.

| Flyer | Chord (m) | Speed (m/s) | $Re$ |
| --- | --- | --- | --- |
| Fruit fly (wing) | 0.0008 | 1.5–3 | 80–160 |
| Honeybee (wing) | 0.003 | 5–7 | 1000–1400 |
| Sparrow | 0.05 | 8–12 | 27 000–41 000 |
| Pigeon | 0.10 | 10–20 | 68 000–140 000 |
| Model glider | 0.20 | 8–15 | 110 000–210 000 |
| Sailplane | 0.65 | 25–60 | 1.1–2.7 million |
| Light aircraft | 1.5 | 26–60 | 2.7–6.2 million |
| Airliner in cruise | 5.0 | 220–250 | 28–32 million |

For the fruit fly the boundary layer would be half as thick as the wing is wide. It is hardly right to speak of a layer at all. The fly swims in something like syrup. The airliner's laminar layer would be a thousandth of its chord.

The airliner holds a surprise. It takes off at 80 m/s and cruises at 230, and yet its Reynolds number hardly changes. The viscosity $\mu$ depends on temperature alone and falls a little in the cold at 11 km, but the density falls to 30%. So $\nu$ grows by a factor of 2.7 and eats up the speed.

| Height, standard atmosphere | $T$ (K) | $\rho$ (kg/m³) | $\mu$ ($10^{-5}$ Pa s) | $\nu$ ($10^{-5}$ m²/s) |
| --- | --- | --- | --- | --- |
| 0 m | 288.15 | 1.225 | 1.789 | 1.461 |
| 3000 m | 268.65 | 0.909 | 1.694 | 1.863 |
| 5000 m | 255.65 | 0.736 | 1.628 | 2.212 |
| 11 000 m | 216.65 | 0.364 | 1.422 | 3.906 |

Look now at the shaded band in the figure, between about 50 000 and a million. Birds, models and small drones live there, and it is the most difficult place to fly.

## A Race Along the Upper Surface

The air over the top of a wing first accelerates, then slows down toward the tail against rising pressure. The boundary layer starts out laminar. Two things can happen to it, and what matters is which comes first.

It may become turbulent. Small waves in the layer grow, and after some distance it breaks into eddies. On a smooth plate this happens at about $Re_x = 5\times10^5$, on a wing earlier or later, depending on the pressure. Or it may separate. A laminar layer is weak and gives up soon after the pressure starts to rise. Its separation point does not depend on the Reynolds number at all, because the slope of the pressure is the same at every size. The point of transition does.

![Where transition or laminar separation occurs on a NACA 2412 against Reynolds number, and the resulting drag](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/airplane_boundary_layer_regimes.png)

The left panel shows a calculation for NACA 2412 at $4^\circ$. The laminar layer would separate at 34% of the chord, whatever the size. For $Re = 10^7$ transition comes long before that, at 9%. For a million it is at 24%. The two events meet at $4.6\times10^5$, and below that the laminar layer separates first. (The transition rule used here is a simple one and tends to be early. The crossing of a real, smooth wing lies somewhat higher.)

On the right side of the crossing a turbulent layer arrives at the pressure hill, with eddies that keep feeding it fast air, and it climbs. On the left the laminar layer leaves the surface. Free of the wall it becomes turbulent soon, and with luck it comes back down, enclosing a **separation bubble**. This costs drag, and it makes the wing moody: the lift curve gets kinks, and the wing may behave differently on the way up and on the way down. Below about 50 000 the flow often does not return at all. Then a thin, sharp, curved plate is better than a rounded airfoil, and this is indeed what insects and small birds have.

It explains a curious habit of model builders, who roughen the front of a wing on purpose. A turbulent layer has more friction, but it stays attached. Do the same to a sailplane at a Reynolds number of a million and you spoil it: tripping the layer at 5% of the chord raises the drag of our section at $2^\circ$ from 0.0077 to 0.0116, by half.

## Drag Falls Slowly, Lift Rises

A plate shows the trend for friction. If $L$ is its length, the mean coefficient of one side is

```math
C_f = \frac{1.328}{\sqrt{Re_L}} \ \text{(laminar)},
\qquad
C_f = \frac{0.074}{Re_L^{1/5}} \ \text{(turbulent)},
\qquad
C_f = \frac{0.074}{Re_L^{1/5}} - \frac{1742}{Re_L} \ \text{(transition at } 5\times10^5\text{)}
```

The turbulent formulas are fits, good to about $10^7$. For our light aircraft at $5.6\times10^6$ they give 0.00056, 0.0033 and 0.0030. If the layer could be kept laminar the friction would fall to a fifth. That is the prize laminar airfoils play for, and why sailplane pilots polish their wings.

The right panel of the last figure shows the whole section, both sides together. From one million to ten its drag coefficient falls from 0.0088 to 0.0067, a quarter for ten times the size. Bigger is better, but slowly.

The largest lift coefficient moves the other way. A thinner turbulent layer climbs a steeper hill, so the stall comes later. The [XFOIL values](airfoil_tools_walkthrough.md) for NACA 2412 are 1.17 at 50 000, 1.33 at 200 000 and 1.58 at a million. Above several million the gain becomes small.

## The Model in the Wind Tunnel

Back to the model at one tenth. At 55 m/s its Reynolds number is $5.6\times10^5$. The calculation gives its section a drag coefficient of 0.0097 at $4^\circ$, against 0.0072 at full scale. The scaled-up drag is 35% too high.

Can we restore $Re$? With a tenth of the chord we need ten times the speed, 550 m/s. That is Mach 1.6. We would match one number and ruin another, because the pressure waves of supersonic flow never appear on the airplane. In the same air, a small model can match the Reynolds number or the Mach number, but not both.

The way out is to change the air. $Re = \rho Vc/\mu$ grows with the density, and the Mach number does not notice it. A tunnel under ten atmospheres would do for our model. Cooling helps in three ways at once: cold gas is denser, less viscous, and its speed of sound is lower, so the required speed falls too. Some large tunnels do both. The European Transonic Windtunnel in Cologne blows nitrogen at temperatures down to 110 K and pressures up to 4.5 bar over its models and reaches $Re = 5\times10^7$, enough for a large airliner.

Here is what each step gives for nitrogen at Mach 0.78, on a model with a chord of 0.15 m:

| Nitrogen | $\rho$ (kg/m³) | Speed (m/s) | $\mu$ ($10^{-5}$ Pa s) | $Re$ |
| --- | --- | --- | --- | --- |
| 300 K, 1 bar | 1.14 | 275 | 1.79 | 2.6 million |
| 300 K, 4.5 bar | 5.05 | 275 | 1.79 | 11.7 million |
| 115 K, 4.5 bar | 13.2 | 171 | 0.78 | 43 million |

Most tests have to do without such a tunnel. One then sticks a strip of fine grit on the model to force transition at the place where the airplane will have it. The layer is still too thick, but at least it is of the right kind. The rest is done by calculation.

A CFD code can use any Reynolds number it likes. It pays in the mesh. To resolve the layer near the wall the first cell must be about as high as the viscous length there, which shrinks roughly like $`c\,Re^{-0.9}`$. On an airliner wing with $c = 5$ m that is 5 or 6 micrometres ([more on this](../../../fluid_mechanics/viscous_flow/boundary_layers.md#what-this-means-for-a-cfd-mesh)).

## Related Scripts

- [Reynolds Numbers of Flyers](../../../../scripts/plots/airplane_reynolds_number_scale/): the scale of flyers and the friction laws of a plate.
- [Thin-Airfoil Theory, Panel Method and Drag Polar](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/): finds transition, separation and drag of a section at any Reynolds number.
- [Laminar vs Turbulent Pipe Flow](../../../../scripts/plots/laminar_vs_turbulent_pipe/): shows the fuller profile of turbulent flow, the reason for its larger friction.

## Exercises

**Exercise 1.** An airliner cruises at 230 m/s at 11 km. Its mean chord is 5 m. Find its Reynolds and Mach numbers, with $\gamma = 1.4$ and $R = 287$ J/(kg K). Compare $Re$ with that of a pigeon with a 0.10 m chord at 10 m/s near the ground.

<details>
<summary>Answer</summary>

$Re = 230 \times 5/3.906\times10^{-5} = 2.9\times10^7$. The speed of sound is $\sqrt{1.4 \times 287 \times 216.65} = 295$ m/s and $M = 0.78$. The pigeon has $Re = 6.8\times10^4$, smaller by a factor of 430.

</details>

**Exercise 2.** The layer on a smooth plate becomes turbulent at $Re_x = 5\times10^5$. How far from the leading edge is that at 60 m/s near the ground, and how thick is the laminar layer there? Why can this only be a rough guide for a wing?

<details>
<summary>Answer</summary>

$x = 5\times10^5 \times 1.46\times10^{-5}/60 = 0.12$ m and $\delta = 5 \times 0.12/\sqrt{5\times10^5} = 0.86$ mm. On a chord of 1.5 m that is 8%. The pressure on a wing is not constant. Where it falls, the layer stays laminar longer, on special sections to half the chord. Where it rises, or where insects have left their marks, transition comes sooner.

</details>

**Exercise 3.** Up to which speed can air near the ground be treated as incompressible, if the limit is $M = 0.3$? How large is the change of density at the nose of an airplane at 60 m/s?

<details>
<summary>Answer</summary>

$a = \sqrt{1.4 \times 287 \times 288.15} = 340$ m/s, so the limit is 102 m/s. At 60 m/s, $M = 0.18$, and the density at the stagnation point is higher by about $`M^2/2 = 1.6\%`$.

</details>

**Exercise 4.** A drone with a chord of 0.10 m flies at 12 m/s near the ground. Its designer wants to test a model three times larger in a water channel with $\nu = 1.0\times10^{-6}$ m²/s. At what speed? What must be true of the water surface?

<details>
<summary>Answer</summary>

$Re = 12 \times 0.10/1.46\times10^{-5} = 8.2\times10^4$. The model needs $V = 8.2\times10^4 \times 10^{-6}/0.30 = 0.27$ m/s. A slow walk replaces the flight, which makes it easy to see and film the flow. The model must be deep enough not to make waves, since the drone has none.

</details>

**Exercise 5.** Mars has at its surface roughly $\rho = 0.02$ kg/m³ and $\mu = 1.1\times10^{-5}$ Pa s. What does a rotor blade with a chord of 0.10 m, moving at 150 m/s, have as its Reynolds number? What kind of section would you look for?

<details>
<summary>Answer</summary>

$Re = 0.02 \times 150 \times 0.10/1.1\times10^{-5} = 2.7\times10^4$, that of a small bird, in spite of the high speed. Thin and curved with a sharp nose, like the wings of small birds and insects, rather than the thick rounded section of a helicopter on Earth. The Mach number is a second worry, because the speed of sound there is only about 230 m/s.

</details>

## References

- Anderson, J. D., Jr., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill Education, 2017.
- Anderson, J. D., Jr., *Introduction to Flight*, 8th ed., McGraw-Hill Education, 2016.
- Schlichting, H., and Gersten, K., *Boundary-Layer Theory*, 9th ed., Springer, 2017.
- Lissaman, P. B. S., "Low-Reynolds-number airfoils", *Annual Review of Fluid Mechanics*, vol. 15, pp. 223–239, 1983.
- Mueller, T. J., and DeLaurier, J. D., "Aerodynamics of small vehicles", *Annual Review of Fluid Mechanics*, vol. 35, pp. 89–111, 2003.
- Barlow, J. B., Rae, W. H., Jr., and Pope, A., *Low-Speed Wind Tunnel Testing*, 3rd ed., Wiley, 1999.
- NOAA, NASA, and USAF, *U.S. Standard Atmosphere, 1976*, U.S. Government Printing Office, 1976.
