# Shear Force and Bending Moment Diagrams

Lay a plank across a ditch and walk over it. It sags under your feet, most when you are in the middle, and if it is too weak it will break. But where? And if you had to reinforce it with a second, shorter plank, where would you put it?

To answer this we must know what each cross-section of the plank has to endure. That is the purpose of the two diagrams in this note. They show the internal shear force and the internal bending moment along a beam, and every later calculation of [stress and deflection](./beam_bending.md) starts from them.

## Cutting the Plank

The plank is 3 m long, and a person of 800 N stands 1 m from the left end. Neglect the weight of the plank. The supports share the load according to the lever rule: the left one carries $800\times2/3 = 533$ N, the right one 267 N.

Now cut the plank in thought at $x = 2$ m and look at the left part.

![A plank with a person, the left part with the internal shear force and moment at the cut, and both diagrams](../../../scripts/algorithms/beams_shear_moment_diagrams/beams_plank_cut.png)

On this part act 533 N upward and 800 N downward. The rest of the plank must therefore push it up with 267 N at the cut, or it would fall. These forces also turn it, and the other part must provide a moment that prevents this:

$$
M = 533\times2 - 800\times1 = 267\ \text{N m}
$$

The force across the cut is the **shear force** $V$, the couple is the **bending moment** $M$. No other forces are needed for equilibrium, and they are found without knowing anything about the plank, neither its thickness nor its material.

Repeat this for every $x$ and draw the results. The shear force is $+533$ N to the left of the person and $-267$ N to the right. The moment grows from zero to 533 N m under the feet and falls back to zero. It is largest where the load is, so that is where the plank will break and where the second plank belongs.

## Internal Forces and Sign Convention

On the right face of a cut, forces point the other way than on the left face. A sign can therefore not refer to a direction in space. It refers to the deformation. These notes follow Gere and Goodno:

| Quantity | Positive if |
| --- | --- |
| Load $w$ (N/m) and force $P$ | it acts downward |
| Applied couple $C$ | it turns clockwise |
| Shear force $V$ | the forces to the left of the cut have an upward resultant |
| Bending moment $M$ | the beam sags, and its upper side is compressed |
| Deflection $v$ | the beam moves up |

In practice: walk along the beam from the left. $V$ is the sum of all upward minus all downward forces you have passed. $M$ is the sum of their moments about the point where you stand, positive if they make the beam sag. Other books choose other signs, Hibbeler for instance counts $w$ upward. The physics is the same, but mixing the conventions gives wrong results.

## Load, Shear, Moment

The diagrams are related, and knowing how saves most of the work. Cut out a short piece of the beam, from $x$ to $x + dx$, with the load $`w\,dx`$ on it. The shear force changes from $V$ to $V + dV$ and the moment from $M$ to $M + dM$. Vertical equilibrium and moments about the right end give

```math
V - w\,dx - (V + dV) = 0,
\qquad
(M + dM) - M - V\,dx + w\,dx\,\frac{dx}{2} = 0
```

The last term is of second order and vanishes in the limit. What remains is

$$
\frac{dV}{dx} = -w,
\qquad \frac{dM}{dx} = V
$$

The slope of the shear diagram is minus the load, and the slope of the moment diagram is the shear. Integrated, the change of $M$ between two points is the *area* under the shear diagram. For the plank, $533\ \text{N}\times1\ \text{m} = 533$ N m.

Everything about the shape of the diagrams follows. Where there is no load, $V$ is constant and $M$ a straight line. Under a uniform load $V$ is a sloping line and $M$ a parabola. A concentrated force makes $V$ jump by its size and puts a kink into $M$. A clockwise couple $C$ lets $M$ jump by $+C$ and leaves $V$ unchanged.

And where is $M$ largest? Either where $V$ passes through zero, or at a support, an end or a couple. All of these places have to be checked. Looking only for $V = 0$ is the most common mistake.

### A Uniform Load

A beam of span $L = 6$ m on two supports carries $w = 10$ kN/m. Each support takes $wL/2 = 30$ kN. Then

$$
V = 30 - 10x,
\qquad M = 30x - 5x^2
$$

in kN and kN m. The shear vanishes in the middle, where $M = wL^2/8 = 45$ kN m. If the 60 kN were concentrated there, the moment would be $PL/4 = 90$ kN m. Spreading the load halves it.

For a cantilever with a force $P$ at its tip, the shear is constant and the moment grows linearly to $-PL$ at the wall. It is negative, since the beam bends downward and its upper side is in tension. This is why balconies are reinforced at the top.

## Overhanging Beam with a Couple

The following beam contains every kind of load. It rests on supports at A ($x = 0$) and B ($x = 6$ m) and extends to C ($x = 8$ m). It carries 10 kN/m on the first 3 m, a clockwise couple of 9 kN m at $x = 4.5$ m, and 15 kN at C.

First the reactions. Moments about A give

$$
6R_B - 30\times1.5 - 9 - 15\times8 = 0,
\qquad R_B = 29\ \text{kN},
\qquad R_A = 45 - 29 = 16\ \text{kN}
$$

Now walk along the beam.

- **From 0 to 3 m.** $V = 16 - 10x$ falls from 16 to $-14$ kN and vanishes at $x = 1.6$ m. The moment there is the area of the triangle, $\frac12\times16\times1.6 = 12.8$ kN m. At 3 m it has fallen to $48 - 45 = 3$ kN m.
- **From 3 to 6 m.** $V$ stays at $-14$ kN. The moment falls to $-18$ kN m at the couple, jumps up by 9 to $-9$, and falls further to $-30$ kN m at B.
- **From 6 to 8 m.** The support lifts $V$ by 29 to $+15$ kN. The moment rises to $-30 + 15\times2 = 0$ at the free end.

The last zero is a check. The moment at a free end must vanish, and if it does not, something went wrong on the way.

![Loads, shear, moment and deflection of the overhanging beam and of a propped cantilever](../../../scripts/algorithms/beams_shear_moment_diagrams/beams_shear_moment_diagrams.png)

In the left column the diagrams stand below each other, as they should always be drawn. Compare the rows: the zero of $V$ lies above the peak of $M$, and where $M$ changes its sign, at $x = 3.21$ m, the curvature of the deflected beam changes too. The largest moment is not in the span but over the support B, 30 kN m, more than twice the 12.8 kN m of the span. The beam has to be reinforced there, at the top.

The right column shows a beam with one support too many. Its reactions cannot be found from equilibrium. How they are found is shown in [Bending of Beams](./beam_bending.md#statically-indeterminate-beams).

## Singularity Functions

With many loads it becomes tedious to write a formula for each segment. Macaulay proposed in 1919 a bracket that switches itself on:

```math
\langle x - a\rangle^n =
\begin{cases}
0, & x < a \\
(x - a)^n, & x \ge a
\end{cases}
```

It is integrated like an ordinary power. A single formula now covers the whole beam. Each load is written down once, beginning at the place where it starts to act:

| Action at $x = a$ | Contribution to $V$ | Contribution to $M$ |
| --- | --- | --- |
| Upward force $R$ | $R\langle x - a\rangle^0$ | $R\langle x - a\rangle^1$ |
| Clockwise couple $C$ | 0 | $C\langle x - a\rangle^0$ |
| Uniform load $w$ from $a$ onward | $-w\langle x - a\rangle^1$ | $-\frac12w\langle x - a\rangle^2$ |
| Load growing by $s$ per metre from $a$ onward | $-\frac12s\langle x - a\rangle^2$ | $-\frac16s\langle x - a\rangle^3$ |

A load that ends at $b$ is written as one that goes on forever minus the same load beginning at $b$. For the overhanging beam, in kN and m,

```math
M = 16x - 5\langle x\rangle^2 + 5\langle x - 3\rangle^2 + 9\langle x - 4.5\rangle^0 + 29\langle x - 6\rangle^1
```

At $x = 8$ this is $128 - 320 + 125 + 9 + 58 = 0$, as it should be. Integrated twice, the same line gives the deflection of the whole beam with only two constants, instead of two for each segment. With $EI = 16$ MN m² the tip at C goes down by 5.85 mm.

## Loads That Move

On a bridge the load is not fixed. Where must a vehicle stand to be most dangerous?

For a single force the answer is the middle, by symmetry. Suppose a vehicle has two axles, 80 and 40 kN, 3 m apart, and the bridge spans 10 m. With the heavy axle in the middle, the moment beneath it is 240 kN m. But this is not the maximum.

![Moment diagrams for three positions of a two-axle vehicle on a bridge and the envelope of all positions](../../../scripts/algorithms/beams_shear_moment_diagrams/beams_moving_load.png)

Let the heavy axle stand at $z$, with the light one further to the right. Moments about the right support give the left reaction, $R_A = [80(10 - z) + 40(7 - z)]/10 = 108 - 12z$, and the moment under the heavy axle is $M = R_Az = 108z - 12z^2$. The derivative vanishes at $z = 4.5$ m, where $M = 243$ kN m. The general rule is neat: the middle of the span must lie halfway between the axle and the resultant of all loads.

The gain over 240 is small. The figure shows the more important lesson. The thin lines are the diagrams for three positions of the heavy axle. The thick line gives for every section the largest moment that occurs while the vehicle passes, the **envelope**. It is much fuller than the diagram for any single position, and this envelope, together with its mirror image for the opposite direction, is what the beam has to be designed for. Near the supports the shear force has an envelope of its own, with its maximum when an axle has just entered the bridge.

The moment at one fixed section as a function of the position of a unit load is called its **influence line**. For a section at $a$ in a simple span it is a triangle with the height $a(L - a)/L$.

## What Was Assumed

The loads act perpendicular to the beam, and the deflections are so small that the lever arms do not change. For a member that is also compressed along its axis this fails, because the axial force acquires a lever arm from the deflection itself. That leads to [buckling](./buckling.md). The material plays no part as long as the beam is statically determinate.

## Related Scripts

- [Shear and Moment Diagrams of Beams](../../../scripts/algorithms/beams_shear_moment_diagrams/): solves statically determinate and indeterminate beams with Euler–Bernoulli finite elements and draws the load, shear-force, bending-moment and deflection diagrams with their extreme values.

## Exercises

**Exercise 1.** A cantilever of length $L$ carries a uniform load $w$. Without detailed calculation, state the shapes of the shear and moment diagrams, their maximum values and where they occur.

<details>
<summary>Answer</summary>

Since $dV/dx = -w$ is constant, the shear is linear, from zero at the free end to magnitude $wL$ at the wall. Since $dM/dx = V$, the moment is parabolic, with zero slope at the free end (where $V = 0$) and magnitude $wL^2/2$ at the wall. The moment is hogging (negative) along the whole beam.

</details>

**Exercise 2.** A simply supported beam of span 6 m carries a triangular load rising from zero at A to $w_0 = 12$ kN/m at B. Find the reactions, the location of zero shear and the maximum moment.

<details>
<summary>Answer</summary>

The total load is $w_0L/2 = 36$ kN, acting at $2L/3 = 4$ m from A, so $R_B = 36(4)/6 = 24$ kN and $R_A = 12$ kN.

With $w(x) = 2x$ kN/m, $V(x) = 12 - x^2$, which is zero at $x = \sqrt{12} = 3.46$ m. Then

```math
M(x) = 12x - \frac{x^3}{3}, \qquad M_{\max} = 12(3.464) - \frac{3.464^3}{3} = 27.7 \ \mathrm{kN\,m}
```

which agrees with the closed form $w_0L^2/(9\sqrt{3})$.

</details>

**Exercise 3.** A simply supported beam of span 8 m carries a single clockwise couple $M_0 = 40$ kN m at $x = 3$ m and no other load. Find the reactions and sketch the shear and moment diagrams, giving the key values.

<details>
<summary>Answer</summary>

Moments about A, counterclockwise positive: $8R_B - 40 = 0$, so $R_B = 5$ kN upward and $R_A = -5$ kN, that is 5 kN downward.

The shear is $V = -5$ kN over the whole span; the couple does not change it.

The moment is $M = -5x$ up to the couple, so $M(3^-) = -15$ kN m. The clockwise couple makes it jump by $+40$ to $M(3^+) = +25$ kN m, and it then decreases linearly to $M(8) = 25 - 5(5) = 0$.

</details>

**Exercise 4.** A beam is supported at A ($x = 0$) and B ($x = 6$ m) with an overhang to C ($x = 8$ m), and carries 10 kN/m over its whole length. Find the reactions, the maximum positive and negative moments, and the point of contraflexure between A and B.

<details>
<summary>Answer</summary>

Moments about A: $6R_B = 80(4)$, so $R_B = 53.3$ kN and $R_A = 26.7$ kN.

In AB, $V = 26.7 - 10x$, which is zero at $x = 2.67$ m, where

```math
M_{\max}^+ = 26.67(2.667) - 5(2.667)^2 = 35.6 \ \mathrm{kN\,m}
```

At B the overhang gives $M_B = -10(2)^2/2 = -20$ kN m.

Contraflexure: $26.67x - 5x^2 = 0$ gives $x = 5.33$ m.

</details>

**Exercise 5.** Write $V(x)$ and $M(x)$ with singularity functions for a simply supported beam of span 10 m carrying 20 kN at $x = 3$ m and 6 kN/m over $5 \le x \le 10$ m. Find the reactions and the maximum moment.

<details>
<summary>Answer</summary>

The distributed load totals 30 kN acting at 7.5 m. Moments about A: $10R_B = 20(3) + 30(7.5) = 285$, so $R_B = 28.5$ kN and $R_A = 50 - 28.5 = 21.5$ kN.

```math
V(x) = 21.5 - 20\langle x - 3\rangle^0 - 6\langle x - 5\rangle^1
```

```math
M(x) = 21.5x - 20\langle x - 3\rangle^1 - 3\langle x - 5\rangle^2
```

The shear is $+21.5$ kN up to the load, then $+1.5$ kN, and it reaches zero where $1.5 - 6(x - 5) = 0$, at $x = 5.25$ m. There

```math
M_{\max} = 21.5(5.25) - 20(2.25) - 3(0.25)^2 = 67.69 \ \mathrm{kN\,m}
```

slightly above $M(3) = 64.5$ kN m under the point load. Check: $M(10) = 215 - 140 - 75 = 0$.

</details>

## References

- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Hibbeler, R. C., *Mechanics of Materials*, 10th ed., Pearson, 2017.
- Beer, F. P., Johnston, E. R., DeWolf, J. T., and Mazurek, D. F., *Mechanics of Materials*, 7th ed., McGraw-Hill Education, 2015.
- Hibbeler, R. C., *Structural Analysis*, 10th ed., Pearson, 2018.
- Macaulay, W. H., "Note on the deflection of beams", *Messenger of Mathematics*, 48, 129–130, 1919.
- Timoshenko, S. P., and Young, D. H., *Elements of Strength of Materials*, 5th ed., Van Nostrand, 1968.
