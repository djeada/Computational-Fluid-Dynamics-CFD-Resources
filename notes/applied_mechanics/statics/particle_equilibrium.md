# Particle Equilibrium

A traffic light of 20 kg hangs in the middle of a wire stretched across a street. The sag looks untidy, so someone proposes to pull the wire straight. How hard would one have to pull?

Infinitely hard, as it turns out. No wire can be pulled straight with something hanging from it, and trying is a good way to tear it off the wall. This follows from the simplest balance in mechanics, that of forces meeting in one point. There is nothing to turn, so moments do not enter, and the body may be treated as a **particle** however large it is. Hooks, rings, the knots of a net and the joints of a truss all belong here.

## The Light on Its Wire

Cut the wire on both sides of the light. Three forces meet at the hook: the weight $W = 20 \times 9.81 = 196$ N and the pull $T$ of the two halves, each rising at an angle $\theta$ to the horizontal. The horizontal parts cancel. The vertical parts have to carry the light:

$$
2T \sin \theta = W \quad \implies \quad T = \frac{W}{2 \sin \theta}
$$

At $\theta = 15^\circ$ the tension is 379 N, almost twice the weight. At $5^\circ$ it is 1126 N, nearly six times. The flatter the wire, the smaller the part of its pull that points upwards, and the more it has to pull. As $\theta$ goes to zero the tension grows without limit.

![Two cables holding a weight, their force triangle, and the tension of a loaded cable against its slope](../../../scripts/plots/statics_cable_force_polygon/statics_cable_force_polygon.png)

The right panel plots this law. Overhead lines, washing lines and safety lines live on the steep left end of the curve, and are therefore loaded far more than the weight they carry would suggest.

### So how much does it sag?

A formula that says "infinite" at zero sag cannot tell what happens when a straight wire is loaded. Something has to give, and what gives is the wire. It stretches, sags a little, and settles where the tension it develops equals the tension it needs.

Let the wire be just taut before the light is hung, with half span $a = 5$ m. When the middle has dropped so that the halves slope at $\theta$, each half has grown from $a$ to $a/\cos\theta$, a strain of $1/\cos\theta - 1 \approx \theta^2/2$ for a small angle. A wire with cross-section $A$ and Young's modulus $E$ then pulls with $T = EA\theta^2/2$. Set this equal to the tension needed, $W/(2\theta)$:

$$
\theta^3 = \frac{W}{EA},
\qquad T = \frac{1}{2} \left(W^2 EA\right)^{1/3}
$$

For a steel wire of 5 mm² with $E = 200$ GPa, $EA = 10^6$ N. So $\theta = (1.962 \times 10^{-4})^{1/3} = 0.0581$ rad, or $3.3^\circ$, and the tension is 1690 N. The light sinks by 29 cm.

![Tension needed to carry the light and tension supplied by the stretched wire, crossing at the equilibrium slope](../../../scripts/plots/statics_cable_force_polygon/elastic_cable.png)

The orange curve is what balance demands, the blue one what the wire supplies. They cross once. Look also at the exponent in the formula: twice the weight raises the tension only by a factor of 1.59, because the wire sags further and pulls at a better angle. A thicker wire, on the other hand, sags less and is pulled harder. The stress in this one is $1690/5 = 338$ MPa. That is within reach of a hard-drawn wire but above what mild steel can stand.

This little problem already contains the main lesson about structures that are held "too well": the forces depend on stiffness. [Structural Analysis](./structural_analysis.md) develops it.

## Two Cables, Two Equations

Now an ordinary case. A mass of 100 kg hangs from two cables. One rises to the right at $30^\circ$, the other to the left at $45^\circ$. In a plane, balance gives two equations:

$$
T_1 \cos 30^\circ - T_2 \cos 45^\circ = 0,
\qquad T_1 \sin 30^\circ + T_2 \sin 45^\circ = 981\ \text{N}
$$

From the first, $`T_2 = 1.225\,T_1`$. Put into the second, $T_1(0.5 + 0.866) = 981$, so $T_1 = 718$ N and $T_2 = 880$ N. With general angles the same steps give

$$
T_1 = \frac{W \cos \theta_2}{\sin(\theta_1 + \theta_2)},
\qquad T_2 = \frac{W \cos \theta_1}{\sin(\theta_1 + \theta_2)}
$$

The steeper cable takes the larger share.

There is also a picture for this. Forces that balance add up to zero, so if they are drawn head to tail they lead back to the start. The middle panel of the first figure shows the triangle: 981 N down, then along one cable, then along the other. Before calculators, engineers drew such triangles to scale and measured the answers. A quick sketch still catches a wrong sign, since a triangle with one side reversed does not close. The law of sines applied to the triangle gives Lami's theorem: of three forces in balance, each is proportional to the sine of the angle between the other two.

## Three Cables in Space

In space there are three equations, so three unknown pulls can be found. The directions come from coordinates, as in [Vector Analysis](../fundamentals/vector_analysis.md): the vector from the particle to the anchor, divided by its length.

**Example.** A weight of 500 N at the origin hangs from anchors at $A(3, 0, 4)$, $B(-2, 2, 5)$ and $C(1, -3, 6)$ m. The cable lengths are 5, $\sqrt{33} = 5.745$ and $\sqrt{46} = 6.782$ m. Along the three axes,

```math
\begin{aligned} x: &\quad 0.600\,T_A - 0.348\,T_B + 0.147\,T_C = 0 \\ y: &\quad 0.348\,T_B - 0.442\,T_C = 0 \\ z: &\quad 0.800\,T_A + 0.870\,T_B + 0.885\,T_C = 500 \end{aligned}
```

The second equation gives $`T_B = 1.271\,T_C`$. The first then gives $`T_A = 0.491\,T_C`$, and the third $T_C(0.393 + 1.106 + 0.885) = 500$. The result is

$$
T_A = 103\ \text{N},
\qquad T_B = 267\ \text{N},
\qquad T_C = 210\ \text{N}
$$

Together they pull with 580 N to hold 500, because part of every pull goes sideways and only cancels against the others.

In general, with the unit vectors $\mathbf{u}_i$ of the cables as columns of a matrix $U$, the balance is the linear system $U\mathbf{T} = -\mathbf{F}$, where $\mathbf{F}$ is the known load. It has one solution if the three directions do not lie in one plane. If they do, nothing resists a push out of that plane.

### Cables cannot push

A solver does not know what a cable is. It will happily return a negative tension. For a rod that would mean compression; for a cable it means the calculation describes a structure that does not exist.

Push the weight sideways, in the $x$ direction. That is towards the side of anchor $A$, so cable $A$ is relieved.

![Tensions in three cables while the weight is pushed sideways, with one cable going slack](../../../scripts/plots/statics_cable_force_polygon/cable_slack.png)

At 74 N its tension reaches zero. Beyond that, the dotted lines are what the equations say: $A$ pushes. In reality it hangs loose, the weight swings out of its place, and only two cables hold it in a new position. Every answer for a cable, a rope or a chain needs this check, and so do contacts that can only press.

## Springs: When the Place Is Part of the Answer

A linear spring pulls back with a force $F = k\delta$, where $\delta$ is its change of length and $k$ its stiffness in N/m. For a particle on springs, the position of rest is unknown as well, and the balance of forces determines it.

Two springs side by side share the load while stretching equally, so their stiffnesses add. Two springs end to end carry the same force while their extensions add:

$$
k_{\text{parallel}} = k_1 + k_2,
\qquad \frac{1}{k_{\text{series}}} = \frac{1}{k_1} + \frac{1}{k_2}
$$

A mass of 50 kg (490.5 N) on springs of 1000 and 1500 N/m side by side sinks by $490.5/2500 = 0.196$ m. End to end the stiffness is only 600 N/m, and it sinks by 0.818 m. In the first case the stiffer spring carries more of the load, 294 N against 196 N. It is the same rule as for the wire: where there is a choice of paths, load follows stiffness.

## Pulleys

An ideal pulley turns freely, so the rope must pull equally on both sides, or the wheel would start to spin. It changes the direction of a force and not its size. The pulley itself is then a particle on which the two rope pulls and the force of its axle balance.

Hang a load from a movable pulley with both parts of the rope vertical, and each part carries half: 50 N lifts 100 N. The price is distance, as the rope has to be pulled in by 2 m for every metre of lift. If the rope slides on a fixed drum instead, friction makes the two pulls differ, by a surprising amount ([Friction](./friction.md)).

## When Is a Body a Particle?

The size of the body does not decide it. What decides is whether the lines of all forces pass through one point. A ship held by tugs that pull at bow and stern is not a particle, for they can turn it. A ship in a storm at sea, seen on a chart, is. If the lines do not meet, moments matter, and the next note on [rigid bodies](./rigid_body_equilibrium.md) takes over.

## Related Scripts

- [Cable Force Polygon](../../../scripts/plots/statics_cable_force_polygon/): solves the cable problems of this note, including the stretching wire and the cable that goes slack.

## Exercises

**Exercise 1.** The traffic light is replaced by one of 40 kg. Find the new slope and tension of the 5 mm² wire. Then find them for the old light on a wire of 10 mm².

<details>
<summary>Answer</summary>

Heavier light: $\theta = (392.4/10^6)^{1/3} = 0.0732$ rad $= 4.2^\circ$ and $T = 392.4/(2 \times 0.0732) = 2680$ N, 1.59 times as much.

Thicker wire: $\theta = (196.2/(2 \times 10^6))^{1/3} = 0.0461$ rad $= 2.6^\circ$ and $T = 2127$ N. The force has gone up by a quarter, but the stress has come down from 338 to 213 MPa.

</details>

**Exercise 2.** What do the formulas for $T_1$ and $T_2$ give when both cables are vertical? What does that mean?

<details>
<summary>Answer</summary>

$\cos 90^\circ/\sin 180^\circ = 0/0$. Both cables now act along the same line, so only one of the two equations is left, $T_1 + T_2 = W$. Any split satisfies it. Which one occurs depends on how stiff the cables are.

</details>

**Exercise 3.** In the example with three cables, anchor $C$ is lowered to $(1, -3, 3)$ m. Find the new tensions, and explain why $T_C$ falls although the other two rise.

<details>
<summary>Answer</summary>

The length of $C$ is now $\sqrt{19} = 4.359$ m. The $y$ equation gives $0.348T_B = 0.688T_C$, the $x$ equation $0.6T_A = 0.348T_B - 0.229T_C$. With the third, $T_A = 126.6$ N, $T_B = 327.2$ N and $T_C = 165.5$ N.

Cable $C$ is flatter. Each newton in it now pushes more to the side, against $B$, and lifts less. The other two have to lift the rest.

</details>

**Exercise 4.** A ring carries 600 N and hangs from three cables to $(-2, -1, 4)$, $(2, -1, 4)$ and $(0, 2, 4)$ m, measured from the ring. Find the tensions.

<details>
<summary>Answer</summary>

By symmetry $T_A = T_B$. The lengths are $\sqrt{21} = 4.583$ m twice and $\sqrt{20} = 4.472$ m. The $y$ equation: $2T_A/4.583 = 2T_C/4.472$. Vertically: $8T_A/4.583 + 4T_C/4.472 = 600$. So the force per metre of length is 50 N/m for all three, which gives $T_A = T_B = 229$ N and $T_C = 224$ N. Each cable lifts 200 N.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., and Mazurek, D. F., *Vector Mechanics for Engineers: Statics*, 12th ed., McGraw-Hill Education, 2019.
- Meriam, J. L., Kraige, L. G., and Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Pytel, A., and Kiusalaas, J., *Engineering Mechanics: Statics*, 4th ed., Cengage Learning, 2016.
