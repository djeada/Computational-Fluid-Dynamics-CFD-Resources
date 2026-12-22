# Airfoil Design

Saw through the wing of a light aircraft and look at the cut. It is a long drop lying on its side, round in front, sharp behind, a little more curved above than below. For a chord of 1.5 m it is perhaps 18 cm thick. This shape is an **airfoil**, and it decides how much lift the wing gives, how much drag it pays, how it behaves when asked for too much, and whether there is room inside for a spar and the fuel.

Those wishes pull in different directions. A structural engineer wants the section thick, an engineer who thinks of drag wants it thin, and a pilot wants it to stall gently. This note first draws a section from three numbers, then reads the pressure on it, and from the pressure explains what each change of shape buys and what it costs.

## A Shape from Three Numbers

In the 1930s the American NACA tested airfoils systematically and gave them numbers that can still be read as a recipe. In **NACA 2412** the first digit says that the centre line is bent upward by 2% of the chord, the second that this bend, the **camber**, is largest at 40% of the chord, and the last two that the section is 12% thick.

![A NACA 4412 section with its chord, camber line, thickness and nose circle, and four sections of different camber and thickness](../../../../scripts/plots/airfoil_profile/airfoil_profile.png)

The upper picture shows the parts on a section with more camber. The straight line from nose to tail is the **chord** $c$, the dashed one halfway between the surfaces is the **camber line**. The lower picture separates the two: camber bends a section, thickness swells it.

Measure $\xi = x/c$ along the chord, and let $m$ be the camber, $p$ its position and $t$ the thickness, all as fractions of $c$. The camber line consists of two parabolas that meet with a horizontal tangent at $\xi = p$:

```math
\frac{z}{c} = \begin{cases} \dfrac{m}{p^2}\left(2p\xi - \xi^2\right), & \xi < p \\[2mm] \dfrac{m}{(1-p)^2}\left(1 - 2p + 2p\xi - \xi^2\right), & \xi \ge p \end{cases}
```

Half the thickness is a formula fitted to good airfoils of that time,

```math
\frac{y_t}{c} = 5t\left(0.2969\sqrt{\xi} - 0.1260\,\xi - 0.3516\,\xi^2 + 0.2843\,\xi^3 - 0.1015\,\xi^4\right)
```

The square root makes the nose round, with a radius of $`1.1019\,t^2c`$. The largest thickness lies at 30% of the chord. At $\xi = 1$ a gap of $`0.021\,t\,c`$ remains; panel methods prefer the last coefficient $-0.1036$, which closes it. The thickness is laid off at right angles to the camber line, whose slope is $\tan\theta = dz/dx$:

$$
x = \xi c \mp y_t\sin\theta,
\qquad y = z \pm y_t\cos\theta
$$

with the upper signs for the upper surface.

One point by hand, for NACA 2412 at $\xi = 0.3$. The camber line is at $z/c = 0.125 \times (0.24 - 0.09) = 0.0188$ and its slope is $0.25 \times (0.4 - 0.3) = 0.025$, so $\theta = 1.43^\circ$. The bracket gives $0.1000$ and $y_t/c = 0.0600$, half of 12%. The upper surface is at $(0.2985,\ 0.0787)$ and the lower at $(0.3015,\ -0.0412)$. A few dozen such points and a file for the milling machine is ready.

## Reading a Pressure Plot

How the air flows around such a section can be computed with a [panel method](../../../fluid_mechanics/inviscid_flow/potential_flow.md#walls-and-panels). The result is best shown as the **pressure coefficient**

$$
C_p = \frac{p - p_\infty}{\tfrac12\rho V_\infty^2} = 1 -
\left(\frac{V}{V_\infty}\right)^2
$$

It is 1 where the air comes to rest and 0 where it moves at flight speed. Negative values mean faster air and suction. By tradition suction is plotted upward, so that the upper surface of the wing is the upper curve.

![Pressure on the two surfaces of a NACA 2412 at four degrees, and the difference between them along the chord](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/airplane_airfoil_pressure.png)

At $\alpha = 4^\circ$ the air races around the nose and reaches $C_p = -1.4$, a speed of $\sqrt{2.4} = 1.56$ times that of flight. From there the pressure rises all the way to the tail. The shaded area between the curves is the lift coefficient, 0.74. Of this area 56% lies in the first third of the chord, and four fifths of the lift come from suction on the upper side. The wing hangs from the air more than it rests on it.

The dashed curve in the right panel is thin-airfoil theory, which squeezes the section onto its camber line. For such a line the lift grows as $c_l = 2\pi(\alpha - \alpha_{L0})$, and two integrals over the camber line give the **zero-lift angle** and the moment about the quarter chord. With $\xi = \frac12(1 - \cos\theta)$,

```math
\alpha_{L0} = -\frac{1}{\pi}\int_0^\pi \frac{dz}{dx}(\cos\theta - 1)\,d\theta,
\qquad
c_{m,c/4} = \frac{1}{2}\int_0^\pi \frac{dz}{dx}\left(\cos 2\theta - \cos\theta\right)d\theta
```

(This $\theta$ is a coordinate along the chord, not the slope above.) For three well-known sections:

| Section | $\alpha_{L0}$ | $c_{m,c/4}$ | $c_l$ at $\alpha = 0$ |
| --- | --- | --- | --- |
| NACA 0012 | $0^\circ$ | 0 | 0 |
| NACA 2412 | $-2.08^\circ$ | $-0.053$ | 0.23 |
| NACA 4412 | $-4.15^\circ$ | $-0.106$ | 0.46 |

Both numbers are proportional to the camber. Twice the camber gives twice the lift at $\alpha = 0$ and twice the moment that tries to push the nose down. A minus sign means nose-down, and the tailplane has to hold against it. The panel method, which knows the thickness, finds a moment of $-0.060$ for the 2412 and a lift slope about 10% above $2\pi$. In a real flow the boundary layer takes most of this back.

## The Point That Moves and the Point That Stays

Where along the chord does the lift act? Call $x_{cp}$ the **centre of pressure**, the point about which the pressures have no moment. The lift there must produce the known moment about the quarter chord, $-c_l(x_{cp}/c - \frac14) = c_{m,c/4}$, so

$$
\frac{x_{cp}}{c} = \frac14 - \frac{c_{m,c/4}}{c_l}
$$

![Suction on the upper surface at four angles of attack, and the position of the centre of pressure against the lift coefficient](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/airplane_center_of_pressure.png)

Follow the right panel from right to left. At $c_l = 0.74$ the lift acts at 33% of the chord. At $c_l = 0.26$ it has moved to 46%, and at small lift it leaves the wing altogether through the trailing edge. Nothing dramatic happens to the airplane. A vanishing force with a finite moment simply has no sensible point of action. Whoever builds a stability calculation on the centre of pressure must chase it through every flight condition.

There is a better way. The moment about the *quarter chord* does not change with the angle of attack at all, in thin-airfoil theory exactly and in reality to within a percent or two of the chord. This fixed point is the **aerodynamic centre**. Put the lift there, add the constant moment, and the books balance at every angle. [Airplane Stability and Control](airplane_stability.md) works this way throughout.

## Why Wings Stall

The left panel of the last figure explains the rest of airfoil design. As the angle of attack grows, the suction near the nose grows much faster than the lift. From $4^\circ$ to $12^\circ$ the lift rises by a factor of 2.3, but the peak from $-1.4$ to $-8.2$. The air there should move at three times the flight speed, and a few percent of the chord later it should be slow again.

For the thin [boundary layer](../../../fluid_mechanics/viscous_flow/boundary_layers.md#separation) next to the surface this is a steep hill. It has lost speed by friction and has to run against rising pressure. At some angle it cannot. The flow leaves the surface, the suction collapses, and the wing **stalls**.

![A NACA 2412 at three angles to the wind with the lift coefficient of thin-airfoil theory](../../../../scripts/plots/airfoil_angle_attack/airfoil_angle_attack.png)

The theory without friction knows nothing of this. For the third picture, at $16^\circ$, it promises $c_l = 1.98$. Computed with friction at a Reynolds number of 1 million, the section reaches 1.58 at $16.5^\circ$ and no more. At 200 000 it stops at 1.33, at $14.3^\circ$. A designer who trusts the straight line lands too slowly.

How a section stalls matters as much as when. McCullough and Gault described three ways in 1951. On thick sections, from about 12%, the separation starts at the tail and creeps forward, and the lift bends over gently. On sections of 9 to 12% a small bubble of separated laminar flow near the nose may burst, and the lift drops at once. On very thin sections a long bubble grows from the sharp nose, early and gently, with little lift in total. A pilot likes the first kind. Wings are often twisted a little, too, so that the root stalls before the tips, where the ailerons are.

## Paying for Thickness

Now the quarrel between the engineers can be put into numbers. Let us compare a NACA 2408, 2412 and 2418 at a Reynolds number of 3 million, using the panel method and a boundary-layer calculation on its pressures.

| Section | Drag $c_d$ at $4^\circ$ | Lowest $C_p$ at $8^\circ$ | Bending stiffness of the skins |
| --- | --- | --- | --- |
| 2408 | 0.0072 | $-7.0$ | 0.44 |
| 2412 | 0.0077 | $-4.0$ | 1 |
| 2418 | 0.0082 | $-2.8$ | 2.25 |

The stiffness is that of two thin skins a distance $t$ apart, which goes with $t^2$. (It is relative to the 2412.) Going from 12% to 18% makes the wing 2.25 times as stiff for 6% more profile drag. Going to 8% saves another 6% in drag, but the nose is so sharp that its suction peak is three quarters higher, and the section will stall early. No wonder that slow aircraft have wings of 12 to 18%.

The bill changes near the speed of sound. A thick section accelerates the air more, and shock waves appear on it at a lower flight speed. Airliners therefore use sections of about 10 to 12% over most of the span, swept back, and with a flat top that keeps the peak speed low.

Camber is chosen by the lift the wing has to give most of the time. At its design lift a section should not need a high peak at the nose. For the light aircraft with $C_L = 0.36$ in cruise, 2% is a good choice. More camber raises the largest lift but also the nose-down moment, and it makes inverted flight laborious. Aerobatic aircraft and tailplanes, which must work in both directions, have none.

## Reynolds-Number Effects

A model of the wing with the same section does not behave the same. The pressure plot is almost the same, but the boundary layer on a small or slow wing is thicker and stays laminar for longer, and a laminar layer cannot climb the pressure hill. Drag goes up and the largest lift goes down. Below about half a million this becomes the main concern of the designer, and there are families of thin sections made for models and sailplanes that accept a separation bubble and keep it small. [The Reynolds Number in Flight](reynolds_number.md) follows this through ten million to one.

Laminar sections turn the same effect to use. Their thickest point lies far back, so the air accelerates over the front half and the layer there stays laminar, with much less friction. The gain is real but delicate. Insects, rain or a badly fitted panel can undo it, and it is confined to a narrow range of lift.

## A Different Airfoil for Landing

A wing sized for cruise is too small for landing. Instead of a second wing the airplane carries devices that change the section. A flap adds camber at the rear. If it also slides backward (a Fowler flap), it adds chord. A slot between wing and flap lets fresh air through, which starts a new thin boundary layer on the flap. A slat does the same at the nose, where it also lowers the suction peak behind it.

| Device | Typical gain in largest $c_l$ (Raymer) |
| --- | --- |
| plain or split flap | 0.9 |
| single-slotted flap | 1.3 |
| Fowler flap | $`1.3\,c'/c`$ |
| double-slotted flap | $`1.6\,c'/c`$ |
| slat | $`0.4\,c'/c`$ |
| Krueger flap | 0.3 |

Here $c'$ is the chord with the device extended. The values are for the section; a wing with flaps over a part of its span gains accordingly less. Flaps move the whole lift curve up, and the stall comes at a slightly smaller angle. Slats extend the curve to larger angles. That is why airliners approach with their noses so high, and why they need both.

## Related Scripts

- [NACA 4-Digit Airfoil Profile](../../../../scripts/plots/airfoil_profile/): draws any four-digit section with its construction lines.
- [Thin-Airfoil Theory, Panel Method and Drag Polar](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/): computes the pressures, moments, centre of pressure and profile drag used here.
- [Airfoil Angle of Attack](../../../../scripts/plots/airfoil_angle_attack/): shows a section at chosen angles with the lift of thin-airfoil theory.

## Exercises

**Exercise 1.** A wing with a chord of 1.5 m has the section NACA 2412. Find the largest camber and thickness in millimetres, their positions, and the nose radius.

<details>
<summary>Answer</summary>

The camber is $0.02 \times 1500 = 30$ mm, 0.60 m behind the nose. The thickness is 180 mm, 0.45 m behind the nose. The nose radius is $1.1019 \times 0.12^2 \times 1500 = 23.8$ mm. Because it goes with $t^2$, an 8% section would have only 10.6 mm.

</details>

**Exercise 2.** Verify $\alpha_{L0}$ of NACA 2412 by carrying out the integral. The slope is $(2m/p^2)(p - \xi)$ in front of $\xi = p$ and $(2m/(1-p)^2)(p - \xi)$ behind it.

<details>
<summary>Answer</summary>

With $\xi = \frac12(1 - \cos\theta)$ we have $p - \xi = p - \frac12 + \frac12\cos\theta$, and the parabolas meet at $\cos\theta_p = 1 - 2p = 0.2$, $\theta_p = 1.3694$. The integrals needed are elementary:

```math
\int_0^{\theta_p}\!\! = \frac{2m}{p^2}\left[(p - \tfrac12)(\sin\theta_p - \theta_p) + \tfrac12\left(\tfrac{\theta_p}{2} + \tfrac{\sin 2\theta_p}{4} - \sin\theta_p\right)\right] = -0.01490
```

```math
\int_{\theta_p}^{\pi}\!\! = \frac{2m}{(1-p)^2}\left[(p - \tfrac12)\left(\theta_p - \pi - \sin\theta_p\right) + \tfrac12\left(\tfrac{\pi - \theta_p}{2} - \tfrac{\sin 2\theta_p}{4} + \sin\theta_p\right)\right] = 0.12879
```

So $\alpha_{L0} = -0.11390/\pi = -0.03625$ rad $= -2.08^\circ$. Almost all of it comes from behind the point of greatest camber. That is why a small flap at the trailing edge is so effective.

</details>

**Exercise 3.** Estimate $c_l$ of NACA 0012 and NACA 2412 at $4^\circ$ from thin-airfoil theory. At which angle does an inverted 2412 give the same lift upward as an upright one at $4^\circ$?

<details>
<summary>Answer</summary>

$c_l = 2\pi \times 0.0698 = 0.44$ for the 0012 and $2\pi \times 6.08^\circ \times \pi/180^\circ = 0.67$ for the 2412. Inverted, the camber works against the lift, and the angle must be $6.08 + 2.08 = 8.2^\circ$. The 0012 needs $6.1^\circ$ either way up.

</details>

**Exercise 4.** For a section with $c_{m,c/4} = -0.05$, find the centre of pressure at $c_l = 1.0$, 0.5 and 0.05. What does the last result mean?

<details>
<summary>Answer</summary>

$x_{cp}/c = 0.25 + 0.05/c_l$ gives 0.30, 0.35 and 1.25. The last point lies behind the trailing edge. There is no air pressing at that place. A small lift near the quarter chord together with a nose-down moment is equivalent to the same small lift acting further back.

</details>

**Exercise 5.** At $12^\circ$ the panel method finds $C_p = -8.2$ at the nose of the 2412. The aircraft flies at 55 m/s, and the speed of sound is 340 m/s. How fast is the air there, and can the flow still be treated as incompressible?

<details>
<summary>Answer</summary>

$V = 55\sqrt{1 + 8.2} = 167$ m/s, a Mach number of 0.49. The usual limit is 0.3, so the density changes noticeably in a small region at the nose, although the airplane itself flies at Mach 0.16. (At $12^\circ$ and 55 m/s this aircraft would also be pulling a load factor of about 3.)

</details>

## References

- Abbott, I. H., and von Doenhoff, A. E., *Theory of Wing Sections: Including a Summary of Airfoil Data*, Dover, 1959.
- Anderson, J. D., Jr., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill Education, 2017.
- Jacobs, E. N., Ward, K. E., and Pinkerton, R. M., "The characteristics of 78 related airfoil sections from tests in the variable-density wind tunnel", NACA Report No. 460, 1933.
- McCullough, G. B., and Gault, D. E., "Examples of three representative types of airfoil-section stall at low speed", NACA TN 2502, 1951.
- Raymer, D. P., *Aircraft Design: A Conceptual Approach*, 6th ed., AIAA, 2018.
- Drela, M., "XFOIL: An analysis and design system for low Reynolds number airfoils", in Mueller, T. J. (ed.), *Low Reynolds Number Aerodynamics*, Lecture Notes in Engineering, vol. 54, Springer, 1989, pp. 1–12.
- Katz, J., and Plotkin, A., *Low-Speed Aerodynamics*, 2nd ed., Cambridge University Press, 2001.
