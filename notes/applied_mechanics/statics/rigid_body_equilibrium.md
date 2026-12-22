# Rigid Body Equilibrium

A mobile crane stands on four outriggers and swings a load out over its front. The crane is strong enough, the cable is strong enough, and the ground is firm. Yet if the load goes a little too far out, the rear outriggers leave the ground and the whole machine goes over. What sets the limit is not strength. It is a balance of moments.

A body that is not a particle can turn, so it needs two things to stay at rest: the forces on it must cancel, and so must their moments. This note uses these conditions to find what supports have to do, asks when they are enough to find it, and looks closely at arrangements that seem to hold a body and do not.

## The Crane as a Beam

Seen from the side, the crane is a beam with an overhang. It weighs 300 kN, and its centre of gravity lies 2.5 m behind the front outriggers. The rear ones are 5 m behind the front ones. The load of 100 kN hangs at an outreach $a$ in front. (These are plausible figures for a mid-sized machine, not those of a particular one.)

![A mobile crane with its weights and outrigger forces, and the two outrigger forces against the outreach](../../../scripts/plots/statics_support_reactions/crane_tipping.png)

Take moments about the front outriggers, where the unknown front force has no arm. The rear force $R$ and the load turn the crane one way, its own weight the other:

$$
5R + 100a = 300 \times 2.5 \quad \implies \quad R = 150 - 20a\ \text{kN}
$$

At $a = 4$ m the rear outriggers carry 70 kN. The front ones take the rest, $400 - 70 = 330$ kN, more than the whole crane weighs.

Now move the load out. In the right panel the blue line falls steadily and reaches zero at $a = 7.5$ m. The formula continues happily below zero, along the red dots, but the ground cannot pull the outriggers down. At 7.5 m the crane tips. The condition for any load is that its moment stays below that of the crane's own weight, $Pa < 750$ kN·m, so the safe load falls off as one over the outreach: 100 kN at 7.5 m, only 50 kN at 15 m. That is the shape of the load charts posted in crane cabins. Real charts stay well below the tipping line, to leave room for wind, swinging loads and soft ground.

Two habits from this example are worth keeping. We chose a moment centre that removed an unknown. And we asked of the answer whether the support could really do what the formula demanded.

## The Conditions of Balance

With $\mathbf{r}$ the vector from a point $O$ to each force, and $\mathbf{C}$ the couples applied to the body,

$$
\sum \mathbf{F} = \mathbf{0},
\qquad \sum \mathbf{r} \times \mathbf{F} + \sum \mathbf{C} = \mathbf{0}
$$

In a plane these are three equations: two for the forces and one for the moments. In space there are six.

Why is one point $O$ enough? Because for another point $P$ all the arms change by the same vector, and the total moment changes by $`\mathbf{r}_{PO} \times \sum \mathbf{F}`$, which is zero once the forces balance. A second moment equation therefore brings nothing new, but it may *replace* a force equation. In a plane one can use moments about two points $A$ and $B$ and the forces along a direction that is not perpendicular to $AB$, or moments about three points that do not lie on one line. A good choice gives equations with a single unknown each.

The word **rigid** hides an assumption: the arms are measured on the undeformed body. For most structures that is fair. For a fishing rod it is not.

**Example.** A 6 m beam has a pin at $A$ and a roller at $B$. It carries 10 kN at 2 m and 5 kN/m over its right half. The spread load amounts to 15 kN and acts at its middle, $x = 4.5$ m, not at the middle of the beam. Then

$$
6B_y = 10(2) + 15(4.5) = 87.5 \quad \implies \quad B_y = 14.58\ \text{kN},
\qquad A_y = 25 - 14.58 = 10.42\ \text{kN}
$$

Moments about $B$ confirm it: $6(10.42) = 62.5 = 10(4) + 15(1.5)$. The beam is drawn at the top of the figure below.

**Example.** A bracket is built into a wall at $A$. It goes 0.4 m straight down and then 0.3 m to the right, where a force of 500 N pulls to the right. A built-in end has to be asked for a couple too. The forces give $A_x = -500$ N and $A_y = 0$. The force acts at $(0.3, -0.4)$ m, so its moment about $A$ is $0 - (-0.4)(500) = 200$ N·m counterclockwise, and the wall answers with 200 N·m clockwise. The 0.3 m does not matter, since the force runs along it.

## A Pole in Space

A pole 4 m high stands on a ball joint. Its top is pulled in the $x$ direction by 2 kN, say by a power line that ends there. Two cables run from the top back to the ground at $(-3, 2, 0)$ and $(-3, -2, 0)$ m. How strong must they be?

Every force acts either at the foot or at the top. So the pole is loaded at two points only, and the total force at the top must point along the pole. Its horizontal part vanishes. Each cable has the length $\sqrt{9 + 4 + 16} = \sqrt{29} = 5.385$ m, both carry the same tension $T$ by symmetry, and

$$
2T \cdot \frac{3}{\sqrt{29}} = 2\ \text{kN} \quad \implies \quad T = 1.795\ \text{kN}
$$

The cables also pull down, with $2T \times 4/\sqrt{29} = 2.67$ kN, and this presses on the foot. A horizontal pull has put the pole in compression, by more than the pull itself.

We have used five of the six equations. The sixth, moments about the axis of the pole, reads $0 = 0$, since every force passes through that axis. Nothing prevents the pole from spinning about its own axis. Here this is harmless. It would not be if the line were attached to a cross-arm.

## Enough Supports?

Each support contributes as many unknowns as it prevents motions; the [chart of supports](../fundamentals/free_body_diagrams.md#what-a-support-can-do) lists them. In a plane, with $r$ unknown reactions and three equations:

- if $r < 3$, the body can move;
- if $r = 3$, statics gives every reaction, provided the supports are well arranged;
- if $r > 3$, statics gives $r - 3$ equations too few, and the stiffness of the body decides.

![A beam with its computed reactions, and six support layouts classified as determinate, indeterminate or improper](../../../scripts/plots/statics_support_reactions/statics_support_reactions.png)

The bottom row of the figure is where counting fails. Three rollers in a row give three unknowns, but none of them can stop the beam from rolling away. A pin with a roller that points straight at it has three unknowns as well, and cannot stop the beam from turning about the pin. Such supports are called **improper**. The reactions are all parallel, or all pass through one point.

A test that does not rely on a sharp eye is to write each reaction as a column: its $x$ component, its $y$ component and its moment about the origin, for a force of one. The loads $\mathbf{F}$ and the reactions $\mathbf{R}$ then satisfy $A\mathbf{R} = -\mathbf{F}$. The supports are proper if the matrix $A$ has rank 3. For three rollers at 0, 3 and 6 m,

```math
A = \begin{bmatrix} 0 & 0 & 0 \\ 1 & 1 & 1 \\ 0 & 3 & 6 \end{bmatrix}
```

The first row is empty, the rank is 2, and a horizontal load has no answer.

### Close to improper

One might think that improper supports are a curiosity that a sensible person never builds. The trouble is with those that come close.

Take a 6 m beam with a pin at $A$ and 10 kN in the middle. At $B$ it is held by a link that slopes at an angle $\alpha$ to the beam. The link has to supply a vertical force of 5 kN, and only the sine of its pull is vertical:

$$
S = \frac{5}{\sin \alpha}\ \text{kN}
$$

![A beam held by a link in three positions, and the force in the link against its angle](../../../scripts/plots/statics_support_reactions/nearly_improper.png)

Upright, the link carries 5 kN. At $30^\circ$ it carries 10 kN, at $10^\circ$ 29 kN, and at $1^\circ$ 286 kN, all to hold up the same load. The pin takes the horizontal part of it. The limit $\alpha = 0$ is the improper layout, and the forces announce it long before. It is the traffic light on its wire [again](./particle_equilibrium.md): a force that has to work almost at right angles to its line becomes enormous.

In a computer program the same thing shows up as an ill-conditioned matrix. If a small change of geometry changes the reactions a lot, the cure is a better support, not a better solver.

## More Than Enough

A beam on a pin and two rollers has one reaction more than statics can find. A table with four legs is in the same position, one leg beyond the three that determine a plane. What decides then is how the parts deform, and small imperfections count. If the ground under one support settles by a few millimetres, that support is relieved and its neighbours take over.

Is that a reason to avoid such structures? Often the opposite. If one support fails, the others may still hold. A crane with three outriggers would be statically tidy and fall over when one sank into the mud. [Structural Analysis](./structural_analysis.md) shows how to calculate with too many supports.

## Related Scripts

- [Support Reactions and Constraint](../../../scripts/plots/statics_support_reactions/): solves the beam, the crane and the inclined link, and classifies support layouts by the rank of the reaction matrix.

## Exercises

**Exercise 1.** The crane lifts 60 kN. How far out can it go before it tips? What are the outrigger forces at 80% of that outreach?

<details>
<summary>Answer</summary>

$a = 750/60 = 12.5$ m. At 10 m, $R = (750 - 600)/5 = 30$ kN at the rear and $360 - 30 = 330$ kN at the front.

</details>

**Exercise 2.** A beam has a pin at $A$ ($x = 0$), a roller at $B$ ($x = 6$ m) and an overhang to $x = 8$ m. It carries 3 kN/m between $A$ and $B$ and 10 kN at its tip. Find the reactions, and the tip load at which $A$ would have to pull down.

<details>
<summary>Answer</summary>

$6B_y = 18(3) + 10(8)$ gives $B_y = 22.33$ kN and $A_y = 28 - 22.33 = 5.67$ kN.

With a tip load $P$, moments about $B$ give $6A_y = 18(3) - 2P$, so $A_y = 9 - P/3$, which is zero at $P = 27$ kN.

</details>

**Exercise 3.** A horizontal plate that weighs 400 N, acting at $(1, 0.5)$ m, hangs on three vertical cables at $(0, 0)$, $(2, 0)$ and $(1, 1)$ m. Find the tensions. Which equations are of no use, and what does that say about the plate?

<details>
<summary>Answer</summary>

Moments about the $x$ axis: $T_3(1) = 400(0.5)$, so $T_3 = 200$ N. About the $y$ axis: $2T_2 + 200 = 400$, so $T_2 = 100$ N. Then $T_1 = 100$ N.

The two horizontal force equations and the moments about the vertical read $0 = 0$. The plate is free to swing sideways and to twist.

</details>

**Exercise 4.** Find the degree of indeterminacy: (a) a cantilever; (b) a cantilever with a roller at its tip; (c) a beam built in at both ends. Then write the matrix $A$ for a pin at the origin and a roller at $(6, 0)$ m that pushes horizontally, and give its rank.

<details>
<summary>Answer</summary>

(a) 0. (b) 1. (c) 3.

```math
A = \begin{bmatrix} 1 & 0 & 1 \\ 0 & 1 & 0 \\ 0 & 0 & 0 \end{bmatrix}
```

The rank is 2. The last row is empty: no reaction has a moment about the pin.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., and Mazurek, D. F., *Vector Mechanics for Engineers: Statics*, 12th ed., McGraw-Hill Education, 2019.
- Meriam, J. L., Kraige, L. G., and Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Pytel, A., and Kiusalaas, J., *Engineering Mechanics: Statics*, 4th ed., Cengage Learning, 2016.
- Hibbeler, R. C., *Structural Analysis*, 10th ed., Pearson, 2018.
