# Free-Body Diagrams

A small crane is bolted to a workshop wall. A horizontal boom, 3 m long, is hinged to the wall at $A$. A cable runs from its tip $B$ up to the wall at $C$, 2 m above the hinge. A hoist hangs from the boom and carries 10 kN. Will the cable hold?

Nobody can answer that by looking at the crane. The wall, the hinge, the boom, the cable, the hoist and the load all push and pull on each other at once. So we do what an anatomist does: cut one part out and look at it alone. Wherever the knife passes, something was pushing or pulling, and we replace it by an arrow. The result is a **free-body diagram**, and it is the only thing the laws of mechanics can be applied to. A wrong diagram gives a wrong answer, however careful the algebra.

## The Crane, Cut Free

Take the boom. Three things touch it: the hinge, the cable and the hoist. Let the hoist be at the tip first.

![A wall crane, and the free-body diagrams of its boom with the load at the tip and halfway](../../../scripts/plots/fundamentals_free_body_diagram/boom_free_bodies.png)

The hoist pulls down with 10 kN. The cable can only pull, and only along itself, so there is one unknown, its tension $T$. The hinge stops the end of the boom from moving in any direction but lets it turn, so it can supply any force but no couple. That makes two unknowns, $A_x$ and $A_y$. Three unknowns and three equations of balance in the plane will do.

The cable rises 2 m over 3 m, so its slope angle has $\sin\theta = 2/\sqrt{13} = 0.555$ and $\cos\theta = 0.832$. Take moments about $A$, where both hinge forces drop out:

$$
T(0.555)(3) = 10(3) \quad \implies \quad T = 18.0\ \text{kN}
$$

The other two balances give the hinge: $A_x = T\cos\theta = 15.0$ kN, pushing the boom away from the wall, and $A_y = 10 - T\sin\theta = 0$.

The cable carries nearly twice the load. And the hinge does not carry any of the weight at all. Is that a coincidence?

It is not. With the hoist at the tip, forces act on the boom at only two points, its ends. If two forces are to balance, they must be equal and opposite, and they must share one line, or else they would form a couple. So the force at each end points along the boom. A part loaded at two points only is called a **two-force member**, and whatever its shape, the force in it runs along the straight line between those points. The bars of a [truss](../statics/trusses_frames.md) are of this kind, and so are cables, hydraulic cylinders and connecting rods. Spotting one saves an unknown.

Now roll the hoist halfway in. The third panel of the figure shows the new diagram. The tension halves to 9.0 kN, and the hinge now carries 5 kN of the weight. Three points are loaded, and the hinge force no longer points along the boom. It is the same boom with the same drawing on the plan, but a different free body. An engineer who had learnt "the boom is a two-force member" would leave out $A_y$ and could no longer balance the forces.

## What a Support Can Do

To draw the arrows we have to know what each cut connection was able to do. There is no need to memorize this, since one question settles it: which motions does the support prevent? For every translation it prevents, it can exert a force. For a rotation it prevents, it can exert a couple. What it does not prevent, it does not resist.

![Eight common supports in the plane, each with the reactions that replace it](../../../scripts/plots/fundamentals_support_reactions/fundamentals_support_reactions.png)

| Support in the plane | What replaces it | Unknowns |
| --- | --- | --- |
| cable, rope, chain | a pull along the cable | 1 |
| weightless link | a force along the link, either way | 1 |
| roller, smooth surface | a push at right angles to the surface | 1 |
| pinned collar on a smooth rod | a force at right angles to the rod | 1 |
| pin or hinge | two force components | 2 |
| fixed collar on a smooth rod | a force across the rod, and a couple | 2 |
| rough surface | a normal force and a friction force | 2 |
| fixed (built-in) end | two force components and a couple | 3 |

For most reactions the direction along the line is not known in advance. Pick one. If the result comes out negative, the force acts the other way, and nothing else changes. Two entries deserve more care. A cable cannot push, and a roller or a smooth surface cannot pull. A negative sign there does not mean "the other way". It means that the cable has gone slack or the body has lifted off, and the diagram was wrong.

In space a body can move in three directions and turn about three axes.

| Support in space | What replaces it | Unknowns |
| --- | --- | --- |
| cable | a pull along the cable | 1 |
| smooth surface | a normal force | 1 |
| ball and socket | three force components | 3 |
| journal bearing | two forces and two couples across the shaft | 4 |
| thrust bearing | three forces, two couples across the shaft | 5 |
| hinge | three forces, two couples across the pin | 5 |
| fixed support | three forces and three couples | 6 |

There is a subtlety in the rows with couples. A door on a single hinge would lean on that hinge with a couple. A door on two hinges keeps itself upright with a pair of forces, one at each hinge, and the couples can be left out. The same holds for a shaft in two aligned bearings.

## Worked Example: A Pin-Roller Beam

An 8 m beam rests on a pin at $A$ and a roller at $B$. A load of 20 kN pushes on it at 3 m, slanting down to the right at $60^\circ$, and a uniform load of 5 kN/m covers the last 3 m. What do the supports carry?

![A beam on its supports, and below it the free-body diagram with the computed reactions](../../../scripts/plots/fundamentals_free_body_diagram/fundamentals_free_body_diagram.png)

Compare the two drawings. In the lower one, the ground is gone. The pin has become two arrows and the roller one. All that remains is a beam and forces, drawn to scale.

Before writing equations, split the slanted force into $20\cos 60^\circ = 10$ kN to the right and $20\sin 60^\circ = 17.32$ kN down, and replace the uniform load by its resultant, $5 \times 3 = 15$ kN at the middle of its length, $x = 6.5$ m. Moments about $A$, then forces:

```math
8B_y - 17.32(3) - 15(6.5) = 0 \quad \implies \quad B_y = 18.68\ \text{kN}
```

```math
A_y = 17.32 + 15 - 18.68 = 13.64\ \text{kN}, \qquad A_x = -10\ \text{kN}
```

We had drawn $A_x$ to the right, and the minus sign turns it round: the pin holds the beam back. Moments about $B$ have not been used yet, so they can check the rest: $-8(13.64) + 5(17.32) + 1.5(15) = 0$ to the digits shown.

## Cutting Through a Body

Nothing says that the cut has to follow the surface. Cut the beam itself at 2 m and keep the left piece. What used to hold it to the right piece now has to be drawn: a force $N$ along the beam, a force $V$ across it and a couple $M$. These **internal forces** decide whether a beam breaks. They were there all along, in opposite pairs that cancelled. The cut brings one of each pair into view.

The usual signs are: $N$ positive in tension, $V$ positive when it points down on the right face of the left piece, $M$ positive when the beam sags. For the piece from 0 to 2 m, only the pin acts on it, so

$$
N = 10\ \text{kN},
\qquad V = 13.64\ \text{kN},
\qquad M = 13.64 \times 2 = 27.3\ \text{kN·m}
$$

Repeat this for every position of the cut and the values form curves, the [shear and moment diagrams](../strength_materials/shear_moment.md).

![Normal force, shear force and bending moment along the beam, with the error made by replacing the distributed load before cutting](../../../scripts/plots/fundamentals_free_body_diagram/section_cut.png)

The red dashed line in the bottom panel is a warning. It results from replacing the uniform load by its 15 kN resultant first and cutting afterwards. That was allowed for the reactions, because they belong to the whole beam. A cut at 6.5 m, however, has only half of the load on its left. The dashed line gives 28.0 kN·m there, the true value is 22.4. The rule is short: **cut first, then replace** what lies on the piece.

## Are There Enough Equations?

A body in the plane can move in two directions and turn, so there are three balances. Count the unknown reactions $r$ on the diagram.

With fewer than three, something is free to move. With exactly three, well placed, the reactions follow from statics; the body is **statically determinate**. With more than three it is **indeterminate** of degree $r - 3$, and the way it deforms decides how the supports share the load ([Structural Analysis](../statics/structural_analysis.md)).

The words "well placed" matter. Three rollers on a level floor give three unknowns, but all three point upwards, and the lightest sideways push sends the beam rolling. Three reactions whose lines meet in one point cannot stop a turn about that point. [Rigid Body Equilibrium](../statics/rigid_body_equilibrium.md) shows how to detect this, and how the forces grow when a layout comes close to it.

For a body with exactly three forces on it there is a graphical shortcut. The lines of two of them meet in a point, unless they are parallel. About that point those two have no moment, so the third can have none either and must pass through the same point. For the crane with the load halfway, the load and the cable meet 1 m above the middle of the boom. So the hinge force points there: 1 m up for 1.5 m along, which is exactly the ratio of 5.0 to 7.5 kN.

## Drawing One

A good diagram comes from asking the same questions each time.

1. Which body? Draw its outline alone. Choose it so that the force you want is cut.
2. What touches it? Go round the outline, and at each contact ask what the support prevents.
3. What acts without touching? Usually the weight, at the centre of gravity.
4. Where are the forces? Add the dimensions and angles that the moments will need, and axes.
5. How many unknowns, and how many equations?

Then check for passengers. A force belongs on the diagram only if you can name the body that exerts it and that body is not part of the free body. "The force of the motion" has no such body. Nor does the reaction to a load belong next to the load; by Newton's third law it acts on something else. When two bodies that touch are drawn separately, the force between them appears on both, equal and opposite, under one name.

The same diagram serves for moving bodies. Only the right-hand sides change, from zero to $m\mathbf{a}_G$ and the rate of change of angular momentum, as [Kinetics of Rigid Bodies](../dynamics/rigid_body_kinetics.md) explains.

## Related Scripts

- [Free-Body Diagram of a Beam](../../../scripts/plots/fundamentals_free_body_diagram/): solves and draws the crane, the beam and its internal forces.
- [Support Reactions in 2D](../../../scripts/plots/fundamentals_support_reactions/): draws the chart of plane supports and the reactions that replace them.

## Exercises

**Exercise 1.** Determinate, indeterminate or badly supported? (a) A pin at one end and a roller at the other. (b) Built in at one end, roller at the other. (c) Pins at both ends. (d) Three vertical rollers. (e) A pin at one end, and at the other a link that points straight at the pin.

<details>
<summary>Answer</summary>

(a) Three unknowns: determinate. (b) Four: indeterminate of degree 1. (c) Four: indeterminate of degree 1, since statics cannot tell the two horizontal forces apart. (d) Three, but all parallel: free to roll. (e) Three, but all through the pin: free to turn about it.

</details>

**Exercise 2.** A 6 m ladder that weighs 200 N leans against a smooth wall at $60^\circ$ to a rough floor. Draw the diagram, find the reactions and the ratio of friction to normal force at the foot.

<details>
<summary>Answer</summary>

There are three unknowns: normal force $N$ and friction $F$ at the foot, and a horizontal push $P$ from the smooth wall. Moments about the foot: $P(6\sin 60^\circ) = 200(3\cos 60^\circ)$, so $P = 57.7$ N. Then $F = 57.7$ N and $N = 200$ N, and the ratio is 0.289.

</details>

**Exercise 3.** A cantilever, 4 m long and built in at its left end, carries 3 kN/m over its whole length and 5 kN at its tip. Find the reactions, and then the moment in the middle.

<details>
<summary>Answer</summary>

At the wall: $A_x = 0$, $A_y = 12 + 5 = 17$ kN, and the couple is $12(2) + 5(4) = 44$ kN·m counterclockwise.

Cut in the middle and keep the right piece, on which no reaction acts: $M = -(6 \times 1 + 5 \times 2) = -16$ kN·m. Negative means that the top is stretched. Note that only 6 kN of the distributed load lies on this piece.

</details>

**Exercise 4.** An L-shaped frame is built in at $A$. It runs 4 m to the right and then 3 m up to $C$, where a horizontal force of 10 kN pushes to the right. Find the reactions. Where did the 4 m go?

<details>
<summary>Answer</summary>

$A_x = -10$ kN, $A_y = 0$, and $M_A = 10 \times 3 = 30$ kN·m counterclockwise. The line of the force is horizontal, 3 m above $A$. How far along that line it acts makes no difference to its moment.

</details>

**Exercise 5.** A load of 50 kN hangs from a joint. One bar leaves the joint upwards to the left at $45^\circ$, another one horizontally to the right. Both are two-force members. Find their forces from the free-body diagram of the joint.

<details>
<summary>Answer</summary>

Draw both bars pulling away from the joint. Vertically $S_1\sin 45^\circ = 50$, so $S_1 = 70.7$ kN. Horizontally $S_2 = S_1\cos 45^\circ = 50.0$ kN. Both are positive: both bars are in tension.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., Mazurek, D. F., & Eisenberg, E. R., *Vector Mechanics for Engineers: Statics and Dynamics*, 12th ed., McGraw-Hill, 2019.
- Meriam, J. L., Kraige, L. G., & Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Gere, J. M., & Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
