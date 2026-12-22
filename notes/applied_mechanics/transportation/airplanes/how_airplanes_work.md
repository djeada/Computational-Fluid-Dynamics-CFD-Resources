# How Airplanes Fly

A light aircraft with four seats weighs about 1100 kg and hangs on 16 square metres of wing. That is a load of 666 N on every square metre, or 666 Pa. The air around it presses on everything with 101 325 Pa. To keep the airplane up, the wing only has to arrange that the pressure on its lower side exceeds the pressure on its upper side by two thirds of one percent of an atmosphere.

Seen this way flight is less mysterious than it looks. The questions that remain are how a wing arranges such a difference, what it costs, and what the bill means for the speed at which an airplane can fly, climb and glide. We take them in that order, with the same aircraft all the way through.

## Four Forces, Two of Them Small

Four forces act on an airplane in flight. Its weight $W$ points down. The engine pulls with the thrust $T$. The air supplies the rest, and we split its force into two parts by the direction of motion: **lift** $L$ at right angles to the flight path, **drag** $D$ straight against it. Note that lift is not defined as "up". In a climb it leans backward.

Let the path rise at the angle $\gamma$. If speed and direction do not change, the forces along the path and across it must balance:

$$
T = D + W\sin\gamma,
\qquad L = W\cos\gamma
$$

![An aircraft climbing at six degrees with its four forces drawn to scale, and the same forces joined head to tail](../../../../scripts/plots/airplane_four_forces/airplane_four_forces.png)

Here is our aircraft, climbing at $6^\circ$ and 40 m/s, with all arrows to one scale. Look first at the sizes. Lift and weight are about 10.8 kN each. Drag is 815 N and thrust 1943 N. An airplane is a machine for holding up a large force at the price of a small one, and the ratio $L/D$, here 13.2, measures how good it is at that.

Now compare lift and weight. The lift is 59 N *smaller*. An airplane does not climb because its wings lift more. It climbs because the engine pulls harder than the drag, and the surplus of 1128 N carries a part of the weight up the slope. On the right the arrows are joined head to tail and return to their starting point, as forces in balance must.

## How a Wing Makes Lift

The air can touch the wing in only two ways, by pressing on it and by rubbing along it. The rubbing gives drag. Lift is almost entirely pressure: a little more than the atmosphere below, and noticeably less above.

Where the air is fast its pressure is low, says [Bernoulli](../../../fluid_mechanics/inviscid_flow/bernoulli.md). So the air must be faster over the top. That much is true, but why should it be? A popular answer goes like this. Two neighbouring parcels of air part at the nose, one takes the longer way over the curved top, the other the shorter way below, and they have to meet again at the tail. So the upper one must hurry.

Nobody has told the parcels. We can compute the flow around a wing section and follow them.

![Columns of air parcels drifting past an airfoil; those that pass above reach the trailing edge long before those that pass below](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/airplane_transit_time.png)

Each dotted line started as a straight vertical column of air, far ahead of the section. Look at the columns after they have passed. The upper half is well ahead, and it never waits for the lower half. Along the surface of this section, at an angle of attack of $4^\circ$, a parcel needs $`0.83\,c/V`$ to pass above and $`1.10\,c/V`$ to pass below, where $c$ is the chord and $V$ the flight speed. When the upper one reaches the tail, the lower one is still at 76% of the chord.

The story fails in its numbers too. The upper surface of this section is 1.4% longer than the lower one. A speed 1.4% higher would give a lift coefficient of $1.014^2 - 1 = 0.03$. The real one is about 0.7. And a flat plate, or an airplane flying upside down, would not fly at all.

What decides the speeds is the sharp trailing edge. The air cannot turn around it, so it has to leave smoothly, and only one flow does that. In this flow the air over the top runs faster and the air below slower than it would without lift. The excess is measured by the circulation $\Gamma$, the sum of velocity along a closed loop around the wing. [Potential Flow Theory](../../../fluid_mechanics/inviscid_flow/potential_flow.md#an-airfoil) derives both the rule and its consequences: a lift of $\rho V\Gamma$ on every metre of span, and for a thin section

$$
c_l = 2\pi(\alpha - \alpha_{L0})
$$

The **angle of attack** $\alpha$, in radians, is the angle between the oncoming air and the chord, the line from nose to tail. At the zero-lift angle $\alpha_{L0}$ the section carries nothing. It is $0$ for a symmetric section and about $-2^\circ$ for the slightly curved one in the figure. The dimensionless **lift coefficient** $c_l$ is the lift divided by the chord area and the dynamic pressure $\tfrac12\rho V^2$.

## What the Air Gets in Return

There is a second way to look at lift, and it leads straight to its price. The airplane is pushed up, so by Newton's third law the air is pushed down. A wing leaves behind it a broad stream of sinking air, the **downwash**.

How much air is involved? For the best possible distribution of lift along the span, Prandtl's wing theory gives a simple picture. A wing of span $b$ acts as if it took hold of all the air passing through a circle of diameter $b$ and sent it down at one speed $w$. In a second the aircraft, with $b = 11$ m and $V = 55$ m/s at sea level, meets

$$
\dot m = \rho V \frac{\pi b^2}{4} = 1.225 \times 55 \times 95.0 = 6400\ \text{kg/s}
$$

and to carry its weight $W = \dot m w$, this air must be sent down at $`w = 10\,791/6400 = 1.7`$ m/s. That is a modest breeze, but six tonnes of it every second.

The moving air has kinetic energy that it did not have before, and the airplane has to supply it. The power is $\tfrac12\dot m w^2$, and dividing by the speed turns it into a drag:

$$
D_i = \frac{\dot m w^2}{2V} = \frac{L^2}{2V\dot m} = \frac{2L^2}{\pi\rho V^2b^2}
$$

This is the **induced drag**. For our aircraft it is 165 N, and no smoothness of the surface can remove it. It falls when the airplane flies faster or has a longer span, because then more air shares the work and each kilogram needs less speed. This is why gliders and albatrosses have long wings.

Written with the coefficients $C_L$ and $C_D$ of the whole wing, both referred to its area $S$, and with the **aspect ratio** $AR = b^2/S$, the same formula reads

```math
C_{Di} = \frac{C_L^2}{\pi e\,AR}
```

A real wing does a little worse than the best one, and the factor $e$, about 0.7 to 0.9, accounts for that. The downwash also means that the wing flies in air that is already sinking. Its effective angle of attack is smaller, so the lift curve is flatter: if the slope of the section is $a$, that of the wing is $a/(1 + a/(\pi e AR))$. For $AR = 7.47$, $e = 0.8$ and $a = 2\pi$ it is 4.71 per radian, a quarter less.

## The Bill in One Formula

The rest of the drag is friction and the pressure of a thin wake ([Understanding Drag](../../../fluid_mechanics/viscous_flow/drag.md)). It hardly depends on the lift, so we give it a constant coefficient $C_{D0}$. Together:

```math
C_D = C_{D0} + kC_L^2,
\qquad k = \frac{1}{\pi e\,AR}
```

This is the **drag polar**. It holds for attached flow and below the speeds at which shock waves appear, so not close to the stall and not above a Mach number of roughly 0.7.

In level flight the lift equals the weight, and this ties the coefficient to the speed. A slow airplane needs a large one:

```math
C_L = \frac{2W}{\rho V^2 S},
\qquad D = \tfrac12\rho V^2 S\, C_{D0} + \frac{2kW^2}{\rho V^2 S}
```

The first part of the drag grows with the square of the speed. The second falls with it. So somewhere between there is a best speed, at which the drag is least. At a minimum of $Ax + B/x$ the two terms are equal, so there

$$
C_L^* = \sqrt{\frac{C_{D0}}{k}},
\qquad \left(\frac{L}{D}\right)_{max} = \frac{1}{2\sqrt{kC_{D0}}}
$$

![Lift curves of a section and of a finite wing, the drag polar with its tangent, and the power needed in level flight](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/airplane_lift_curve_and_polar.png)

The left panel shows the loss of slope from the section to the finite wing. In the middle is the polar. The best ratio is found by laying a line through the origin against the curve. On the right is the power, $P = DV$, with its two parts. Look at its left end: below 30 m/s the curve *rises* again. There an airplane needs more power to fly slower.

## One Aircraft in Numbers

Our aircraft has $m = 1100$ kg, so $`W = 10\,791`$ N, with $S = 16.2$ m², $b = 11.0$ m, $e = 0.80$ and $C_{D0} = 0.027$. Its lift coefficient cannot exceed 1.6 without flaps. These are typical values for a small single-engine type. The air is that of sea level, $\rho = 1.225$ kg/m³.

First the polar. $AR = 121/16.2 = 7.47$ and $k = 1/(\pi \times 0.80 \times 7.47) = 0.0533$. The best coefficient is $`C_L^* = \sqrt{0.027/0.0533} = 0.712`$ and the best ratio $L/D = 13.2$. The least drag is $`10\,791/13.2 = 818`$ N.

The slowest speed is the one at which the wing must use all it has:

```math
V_{stall} = \sqrt{\frac{2W}{\rho S C_{L,max}}} = \sqrt{\frac{2 \times 10\,791}{1.225 \times 16.2 \times 1.6}} = 26.1\ \text{m/s}
```

The least drag occurs at $V_{md} = 39.1$ m/s. The least power needs $`C_L = \sqrt{3}\,C_L^*`$ and so a speed smaller by $3^{-1/4} = 0.76$, which is 29.7 m/s; it is 28.1 kW.

In cruise at 55 m/s, $C_L = 0.360$ and $C_D = 0.027 + 0.0533 \times 0.360^2 = 0.0339$. The drag is 1017 N, one fifth of it induced ($165/0.8 = 207$ N, the number from the last section divided by $e$). The power is 55.9 kW. With a propeller of 80% efficiency the engine must deliver 70 kW, which is about what such engines give at cruise setting.

Which of these speeds should a pilot choose? That depends on the wish.

| Wish | Best $C_L$ | Speed here |
| --- | --- | --- |
| glide as far as possible; longest range with a propeller | $`C_L^*`$ | 39.1 m/s |
| stay up as long as possible with a propeller; sink as slowly as possible | $`\sqrt{3}\,C_L^*`$ | 29.7 m/s |
| stay up as long as possible with a jet | $`C_L^*`$ | 39.1 m/s |
| longest range with a jet at a given height | $`C_L^*/\sqrt{3}`$ | 51.4 m/s |

A propeller engine burns fuel in proportion to its power, a jet in proportion to its thrust. The propeller aircraft therefore covers most ground per kilogram where the *drag* is least. A jet does better to fly $3^{1/4} = 1.32$ times faster: its drag rises by 15%, but it covers 32% more distance per hour.

## Up, Down and Around

Multiply the balance along the path by the speed. The rate of climb is

$$
V\sin\gamma = \frac{TV - DV}{W}
$$

It is the *surplus* of power divided by the weight. With 80 kW at the propeller and 35 kW needed to overcome drag, the surplus of 45 kW lifts our aircraft at 4.2 m/s. When the surplus is zero, the airplane has reached its ceiling.

With the engine stopped, $T = 0$ and the path slopes down with $\tan\gamma = D/L$. From 1500 m the aircraft glides $13.2 \times 1500 = 19.8$ km. The weight has dropped out: a loaded aircraft glides just as far, only faster.

Here the left end of the power curve becomes dangerous. A pilot who comes in at 27 m/s and sinks too fast will be tempted to raise the nose. That slows the aircraft and so increases the drag, and it sinks faster still. On the "back side" of the curve the cure for sinking is to lower the nose or add power.

To turn, the pilot banks. The lift now has a sideways part that pulls the aircraft around, and the upward part must still carry the weight, so $L = W/\cos\phi$ at the bank angle $\phi$. At $60^\circ$ the lift must be doubled, and everyone on board feels twice their weight. The stall speed rises by $\sqrt2$ to 36.9 m/s. A turn that would be harmless at cruising speed can end in a stall during a slow approach.

The movable surfaces on the wing and tail are ways of changing the curvature of a part of the wing. The elevator on the tailplane changes the tail's lift and so pitches the nose. The ailerons, moving in opposite directions near the wing tips, roll the aircraft. The rudder on the fin turns the nose sideways and keeps a turn free of sideslip. Flaps add curvature and area for landing, slats at the leading edge delay the stall, and spoilers destroy lift on purpose after touchdown. Whether the aircraft returns by itself after a disturbance is the subject of [Airplane Stability and Control](airplane_stability.md), and what limits $C_{L,max}$ that of [Airfoil Design](airfoil_design.md).

## Related Scripts

- [Forces on an Aircraft in a Steady Climb](../../../../scripts/plots/airplane_four_forces/): the force diagram, to scale, and a check that the four arrows close.
- [Thin-Airfoil Theory, Panel Method and Drag Polar](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/): follows the air parcels around a section, and computes the lift curves, the polar and the power curve.
- [Airfoil Angle of Attack](../../../../scripts/plots/airfoil_angle_attack/): shows a section at several angles to the wind.

## Exercises

**Exercise 1.** With flaps down the aircraft reaches $C_{L,max} = 2.1$. Find its stall speed at sea level, in m/s and knots (1 kt = 0.514 m/s). By what fraction does the kinetic energy at touchdown fall compared with a landing without flaps?

<details>
<summary>Answer</summary>

$`V_{stall} = \sqrt{2 \times 10\,791/(1.225 \times 16.2 \times 2.1)} = 22.8`$ m/s, or 44 kt, against 26.1 m/s (51 kt) without flaps.

The energy goes with $V^2$, and $V^2$ with $1/C_{L,max}$. It falls by $`1 - 1.6/2.1 = 24\%`$, and the landing run shrinks by about as much.

</details>

**Exercise 2.** The section of the wing has $\alpha_{L0} = -2.08^\circ$ and the wing a lift slope of 4.71 per radian. At what angle of attack does the aircraft cruise at 55 m/s?

<details>
<summary>Answer</summary>

$C_L = 0.360$, so $\alpha - \alpha_{L0} = 0.360/4.71 = 0.0764$ rad $= 4.38^\circ$ and $\alpha = 2.3^\circ$. In cruise the wing uses less than a quarter of its largest lift coefficient. The rest is there for take-off, landing, turns and gusts.

</details>

**Exercise 3.** Compute $C_L$, the drag, the power and the induced share of the drag at 30, 55 and 110 m/s. What would someone conclude who assumed a constant $C_D$?

<details>
<summary>Answer</summary>

| $V$ (m/s) | $C_L$ | $C_D$ | $D$ (N) | $P$ (kW) | induced share |
| --- | --- | --- | --- | --- | --- |
| 30 | 1.208 | 0.1048 | 936 | 28.1 | 74% |
| 55 | 0.360 | 0.0339 | 1017 | 55.9 | 20% |
| 110 | 0.090 | 0.0274 | 3293 | 362 | 1.6% |

With a constant $C_D$ the drag at 30 m/s would come out at 30% of that at 55 m/s. In reality it is 92%. Doubling the speed from 55 to 110 m/s takes 6.5 times the power, which is why small aircraft do not fly at 110 m/s.

</details>

**Exercise 4.** The aircraft cruises at 55 m/s at 3000 m, where $\rho = 0.909$ kg/m³. Find $C_L$, the drag and the power. Why is it worth climbing?

<details>
<summary>Answer</summary>

$C_L = 0.485$, $C_D = 0.027 + 0.0533 \times 0.485^2 = 0.0395$, $D = 880$ N and $P = 48.4$ kW, 13% less than at sea level. In thinner air the same speed is closer to the speed of least drag. The stall speed rises as well, to 30.3 m/s.

</details>

**Exercise 5.** The engine stops at 1500 m, and there is a headwind of 10 m/s. Compare the glide over the ground at 39.1 m/s with that at 42.3 m/s. What is the rule?

<details>
<summary>Answer</summary>

At 39.1 m/s the glide angle is $\arctan(1/13.2) = 4.3^\circ$. Forward speed over the ground is $39.0 - 10 = 29.0$ m/s and the sink rate 2.97 m/s, a ratio of 9.8, so 14.7 km. At 42.3 m/s the drag is 829 N, the sink rate 3.25 m/s and the ratio $(42.1 - 10)/3.25 = 9.9$, so 14.9 km. Against the wind, fly somewhat faster than the best glide speed. The gain is small, though, and the loss to the wind, 5 km, cannot be recovered.

</details>

## References

- Anderson, J. D., Jr., *Introduction to Flight*, 8th ed., McGraw-Hill Education, 2016.
- Anderson, J. D., Jr., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill Education, 2017.
- McLean, D., *Understanding Aerodynamics: Arguing from the Real Physics*, Wiley, 2013.
- Raymer, D. P., *Aircraft Design: A Conceptual Approach*, 6th ed., AIAA, 2018.
- Hess, J. L., and Smith, A. M. O., "Calculation of potential flow about arbitrary bodies", *Progress in Aerospace Sciences*, vol. 8, pp. 1–138, 1967.
- Federal Aviation Administration, *Pilot's Handbook of Aeronautical Knowledge*, FAA-H-8083-25B, 2016.
