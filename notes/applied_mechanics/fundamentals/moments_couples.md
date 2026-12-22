# Moments and Couples

A bolt is stuck. You push at the end of the spanner and it does not move, so you do one of three things: push harder, slip a pipe over the handle to push further out, or stop pushing at a slant. All three help, and for the same reason. What turns the bolt is neither the force nor the length of the spanner but the product of the two, taken in a particular way.

That product is the **moment** of the force. It sizes shafts and beams, tips cranes, holds doors open and pitches aircraft, and a flow solver reports it next to lift and drag. This note builds it up from the spanner, extends it to space, and ends with a strange object that turns things without pushing them: the couple.

## The Arm of a Force

Push with $F = 200$ N at right angles to a handle of length $r = 0.30$ m. The moment about the bolt is $200 \times 0.30 = 60$ N·m.

Now push at $60^\circ$ to the handle. Split the force into a part along the handle, $200\cos 60^\circ = 100$ N, and a part across it, $200\sin 60^\circ = 173$ N. The part along the handle pulls straight at the bolt and turns nothing. Only the part across it counts:

$$
M = 173 \times 0.30 = 52\ \text{N·m}
$$

There is another way to read the same product. Attach the sine to the length instead of to the force:

$$
M = F \cdot (r \sin \theta) = F d,
\qquad d = 0.30 \sin 60^\circ = 0.26\ \text{m}
$$

The length $d$ is the perpendicular distance from the bolt to the **line of action**, the line along which the force acts. It is called the moment arm.

![A spanner with the line of action and arm of a slanted force, and the moment against the angle of the push](../../../scripts/algorithms/fundamentals_moment_about_axis/spanner_moment.png)

In the left panel the arm does not end at the hand. It ends on the dashed line, at a point off the spanner, where it meets it at a right angle. Using the 0.30 m from the bolt to the hand regardless of the angle is the most common error with moments. The curve on the right shows what it costs: nothing at $90^\circ$, 15% at $60^\circ$ and a factor of two at $30^\circ$.

The arm also shows that a force may be slid along its own line without changing its moment about any point. For the balance of a rigid body only the line matters, not the point on it. (For a body that deforms the point matters very much: squeeze a sponge or stretch it by the same pair of forces.)

## In a Plane: Two Products and a Sign

It is often easier to work with components. A force $(F_x, F_y)$ acts at the point $(x, y)$, measured from $O$. The upward component turns counterclockwise with arm $x$, the rightward one clockwise with arm $y$. Counting counterclockwise as positive,

$$
M_O = x F_y - y F_x
$$

We have used, without saying so, that the moment of a force is the sum of the moments of its components. This is **Varignon's theorem**, and it makes a tilted force as easy as a straight one.

**Example.** A beam of 6 m rests on supports $A$ and $B$ at its ends and carries 10 kN at 2 m and 15 kN at 4 m from $A$. How much does $B$ carry? Take moments about $A$, where the unknown force at $A$ has no arm and drops out:

$$
6R_B - 10 \times 2 - 15 \times 4 = 0 \quad \implies \quad R_B = 13.33\ \text{kN},
\qquad R_A = 25 - 13.33 = 11.67\ \text{kN}
$$

Moments about $B$ were not used and so provide an honest check: $6 \times 11.67 - 10 \times 4 - 15 \times 2 = 0$. Placing the moment centre where the unwanted unknowns act is the trick behind most of [statics](../statics/rigid_body_equilibrium.md).

## In Space: the Cross Product

In a plane the moment is a number with a sign. In space it needs an axis as well, and becomes a vector:

$$
\mathbf{M}_O = \mathbf{r} \times \mathbf{F}
$$

Here $\mathbf{r}$ runs from $O$ to any point on the line of action. The length of the vector is $rF\sin\theta = Fd$, as before. Its direction is the axis about which the force tries to turn the body, and the right hand gives the sense: thumb along $\mathbf{M}_O$, fingers in the direction of the turn.

Why may any point on the line be used? Another point has $\mathbf{r}' = \mathbf{r} + \lambda\mathbf{F}$, and the extra piece is parallel to $\mathbf{F}$, so its cross product with $\mathbf{F}$ is zero. And because the cross product can be multiplied out term by term, $\mathbf{r} \times (\mathbf{F}_1 + \mathbf{F}_2) = \mathbf{r} \times \mathbf{F}_1 + \mathbf{r} \times \mathbf{F}_2$, which is Varignon's theorem in space.

**Example.** A bracket is loaded by $\mathbf{F} = (100, -200, 50)$ N at $P(0.3, 0.4, 0.2)$ m. Then

```math
\mathbf{M}_O = \begin{bmatrix} 0.4 \cdot 50 - 0.2(-200) \\ 0.2 \cdot 100 - 0.3 \cdot 50 \\ 0.3(-200) - 0.4 \cdot 100 \end{bmatrix} = \begin{bmatrix} 60 \\ 5 \\ -100 \end{bmatrix}\ \text{N·m}, \qquad |\mathbf{M}_O| = 116.7\ \text{N·m}
```

The result must be perpendicular to the force, and it is: $6000 - 1000 - 5000 = 0$.

## About an Axis: What the Bearing Lets Through

Put the bracket on a shaft. It can now turn only about the line of that shaft, whatever the direction of $\mathbf{M}_O$. The part that tries to turn it is the projection of the moment on the axis,

```math
M_a = \hat{\mathbf{u}} \cdot (\mathbf{r} \times \mathbf{F})
```

where $\hat{\mathbf{u}}$ is the unit vector along the axis and $\mathbf{r}$ starts at any point of the axis. If the shaft runs through $O$ in the direction $(2, 1, 2)$, then $\hat{\mathbf{u}} = (2, 1, 2)/3$ and

$$
M_a = \frac{2(60) + 1(5) + 2(-100)}{3} = -25\ \text{N·m}
$$

Of a moment of 116.7 N·m only 25 N·m tries to turn the shaft. The other component, $\sqrt{116.7^2 - 25^2} = 114$ N·m, bends it, and the bearings must hold it.

![A bracket on an inclined axis with the moment vector and its projection, and both quantities for different points on the axis](../../../scripts/algorithms/fundamentals_moment_about_axis/fundamentals_moment_about_axis.png)

The right panel moves the reference point $Q$ along the shaft. The size of $\mathbf{M}_Q$ changes wildly, from 25.3 to 342 N·m within two metres. The moment about the axis does not change at all. That is as it should be, since the shaft does not know where we put the origin. The reason is short: moving $Q$ by $s\hat{\mathbf{u}}$ changes the moment by $`-s\hat{\mathbf{u}} \times \mathbf{F}`$, which is perpendicular to $\hat{\mathbf{u}}$ and leaves no trace in the projection.

So "the moment is 117 N·m" is half a statement. It needs the point. A motor chosen from the length of $\mathbf{M}_O$ would be nearly five times too strong here, and somewhere else on the shaft the same rule would give a different motor.

Two kinds of force have no moment about an axis at all: those parallel to it and those whose line meets it. Think of a door. Lifting the handle does not open it, and neither does pushing at the hinges.

## Couples: Turning Without Pushing

Hold a steering wheel with both hands and turn it, 50 N up on the right and 50 N down on the left, 0.38 m apart. The forces cancel, so the wheel is not pushed anywhere. Yet it turns, with

$$
M = 50 \times 0.38 = 19\ \text{N·m}
$$

A pair of equal and opposite forces on different lines is called a **couple**.

![A steering wheel turned by two hands and by one hand, with the reaction of the column in the second case](../../../scripts/algorithms/fundamentals_moment_about_axis/steering_couple.png)

With one hand the same turning effect takes 100 N at the rim, and then the column must push back with 100 N, as the red arrow shows. The driver feels the same resistance, but the bearing carries a sideways load that was absent before.

A couple has a remarkable property. Let $\mathbf{F}$ act at $A$ and $-\mathbf{F}$ at $B$, and take moments about any point $O$:

$$
\mathbf{M} = \mathbf{r}_{OA} \times \mathbf{F} - \mathbf{r}_{OB} \times
\mathbf{F} = (\mathbf{r}_{OA} - \mathbf{r}_{OB}) \times \mathbf{F} = \mathbf{r}_{BA}
\times \mathbf{F}
$$

The point $O$ has gone. A couple has the same moment about every point in space, so it has no place of its own. It can be drawn anywhere on a rigid body, and replaced by any other pair with the same product $Fd$ in the same plane: 50 N at 0.38 m or 190 N at 0.10 m. That is why the torque of a motor is given as one number, without saying about which point.

## Moving a Force

Now the two ideas can be combined into the most useful operation of this note. A bracket holds a load of 10 kN at 0.25 m from the centre line of a column. What does the column feel?

Imagine two extra forces on the centre line, 10 kN down and 10 kN up. Together they are nothing, so we may add them. But read the picture again. The original force and the new upward one form a couple of $10 \times 0.25 = 2.5$ kN·m. What remains is a force of 10 kN down on the centre line. The column is pressed by 10 kN and bent by 2.5 kN·m.

In general, a force $\mathbf{F}$ at $A$ is equivalent to the same force at $O$ together with the couple

$$
\mathbf{M} = \mathbf{r}_{OA} \times \mathbf{F}
$$

Leave out the couple, and the column has been checked for the wrong load. The couple is no artefact of the algebra; it is what cracks an eccentrically loaded column on one side.

The step also works in reverse. A force $F$ with a couple $M$ in the same plane is equivalent to the force alone, shifted sideways by $d = M/F$. Used on every force of a loaded body, these two moves reduce any load to a single force and a single couple. [Force Systems and Resultants](./force_systems.md) carries this out.

Aerodynamics does it all the time. Tables of [airfoils](../../fluid_mechanics/inviscid_flow/potential_flow.md) usually quote the lift at a quarter of the chord behind the nose, with a pitching moment about that point. Take the moment about another point and it changes by the lift times the distance.

## Related Scripts

- [Moment of a Force About a Point and an Axis](../../../scripts/algorithms/fundamentals_moment_about_axis/): computes the spanner, the bracket on its axis and the steering wheel, and shows which moments depend on the reference point.
- [Coplanar Force Resultant](../../../scripts/plots/fundamentals_force_resultant/): moves every force on a plate to one point and combines force and couple into a single force.

## Exercises

**Exercise 1.** A force of 500 N, directed $30^\circ$ above the $x$ axis, acts at $(2, 1)$ m. Find its moment about the origin and its arm.

<details>
<summary>Answer</summary>

The components are 433 and 250 N, so $M_O = 2(250) - 1(433) = 67.0$ N·m, counterclockwise. The arm is $67.0/500 = 0.134$ m. The force acts more than two metres from the origin, but its line passes almost through it.

</details>

**Exercise 2.** A force $(-40, 60, -80)$ N acts at $(1.5, 2, 0.5)$ m on a pipe that can turn only about the line from $A(0, 0, 0)$ to $B(3, 0, 4)$ m. Find the moment about this axis, first with $A$ and then with $B$ as the reference point.

<details>
<summary>Answer</summary>

The axis has direction $(0.6, 0, 0.8)$. From $A$: $\mathbf{r} \times \mathbf{F} = (-190, 100, 170)$ N·m, and $M_a = 0.6(-190) + 0.8(170) = 22$ N·m.

From $B$: $\mathbf{r} = (-1.5, 2, -3.5)$ m, $\mathbf{r} \times \mathbf{F} = (50, 20, -10)$ N·m, and $M_a = 0.6(50) + 0.8(-10) = 22$ N·m. The two vectors have little in common except this projection.

</details>

**Exercise 3.** A beam carries 10 kN down at 1 m from its left end $A$, 6 kN up at 3 m, 8 kN down at 5 m, and a counterclockwise couple of 12 kN·m. Which single force is equivalent, and where does it act?

<details>
<summary>Answer</summary>

The force is $10 - 6 + 8 = 12$ kN down. About $A$, counterclockwise positive: $M_A = -10(1) + 6(3) - 8(5) + 12 = -20$ kN·m.

A downward force of 12 kN at distance $x$ gives $-12x$, so $x = 20/12 = 1.67$ m. The couple entered without any arm, and it would not have mattered where on the beam it was applied.

</details>

**Exercise 4.** A force of 30 N acts upwards at $A(1, 0, 0)$ m, and one of 30 N downwards at $B(0, 2, 0)$ m. Find the couple as a vector, and check its size against force times distance.

<details>
<summary>Answer</summary>

$`\mathbf{r}_{BA} = (1, -2, 0)`$ m, so $\mathbf{M} = (1, -2, 0) \times (0, 0, 30) = (-60, -30, 0)$ N·m, of size 67.1 N·m.

Both forces are vertical and $`\mathbf{r}_{BA}`$ is horizontal, so the distance is $\sqrt{5} = 2.24$ m and $Fd = 67.1$ N·m.

</details>

**Exercise 5.** A wheel nut is to be tightened to 110 N·m with a wrench 0.40 m long. What force is needed at right angles to the handle? And what moment does the same hand produce if it pulls at $70^\circ$ to the handle instead?

<details>
<summary>Answer</summary>

$110/0.40 = 275$ N. At $70^\circ$ the moment is $110\sin 70^\circ = 103$ N·m, 6% low. The sine is flat near its top, which forgives small errors of angle; at $45^\circ$ it would be 29% low.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., Mazurek, D. F., & Eisenberg, E. R., *Vector Mechanics for Engineers: Statics and Dynamics*, 12th ed., McGraw-Hill, 2019.
- Meriam, J. L., Kraige, L. G., & Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Anderson, J. D., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill, 2017.
