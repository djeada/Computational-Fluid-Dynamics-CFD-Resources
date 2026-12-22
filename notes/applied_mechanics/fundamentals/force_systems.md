# Force Systems and Resultants

A concrete slab, 4 m by 3 m, carries four columns that press down with 20, 30, 10 and 40 kN at its corners. The soil underneath does not see four columns. It sees a hundred kilonewtons, acting somewhere. Where? And does it matter that the point is not in the middle?

Bodies are seldom loaded by one force, but a rigid body is easy to please: its balance and its motion depend only on the total force and the total moment. Any crowd of loads, however large, can therefore be replaced by something very simple, and every flow solver does exactly this when it boils the pressures on a million small faces down to a drag, a lift and a pitching moment. This note shows how the reduction works, where the result acts, and what it can no longer tell.

## The Slab: Parallel Forces

Measure $x$ along the long side and $y$ along the short one, from the corner with 20 kN. The 30 kN column stands at $(4, 0)$ m, the 10 kN one at $(4, 3)$ m and the 40 kN one at $(0, 3)$ m. The replacement force must have the same total,

$$
R = 20 + 30 + 10 + 40 = 100\ \text{kN}
$$

and the same moment about each edge. Let it act at $(\bar{x}, \bar{y})$. Equal moments mean $R\bar{x} = \sum F_i x_i$ and $R\bar{y} = \sum F_i y_i$, so

$$
\bar{x} = \frac{\sum F_i x_i}{\sum F_i} = \frac{30(4) + 10(4)}{100} = 1.6\ \text{m},
\qquad
\bar{y} = \frac{\sum F_i y_i}{\sum F_i} = \frac{10(3) + 40(3)}{100} = 1.5\ \text{m}
$$

This is a weighted average of positions, the same one that gives the [centre of mass](../statics/center_of_mass.md). The resultant sits 0.4 m to the left of the centre of the slab.

![A slab with four column loads and their resultant, and the soil pressure along the slab with the load off centre](../../../scripts/plots/fundamentals_force_resultant/slab_resultant.png)

Is 0.4 m a lot? Move the force to the centre of the slab. As [Moments and Couples](./moments_couples.md) showed, that costs a couple, here $100 \times 0.4 = 40$ kN·m. If the slab is stiff and the soil gives in proportion to the pressure, the pressure varies along the slab in a straight line. The mean is $100/12 = 8.33$ kPa, and the couple adds and removes

```math
\frac{M}{BL^2/6} = \frac{40}{3 \times 4^2/6} = 5\ \text{kPa}
```

at the two ends, where $L = 4$ m is the length along which the load is off centre and $B = 3$ m the other one. So one end presses with 13.3 kPa and the other with 3.3 kPa. A designer who added up the loads and divided by the area would miss 60% at the left end, and the slab would settle askew.

The blue strip in the figure is the **middle third**. While the resultant stays in it, the whole base is pressed. Beyond it, at an eccentricity above $L/6 = 0.67$ m, the formula would ask the soil to pull at the far end. Soil cannot, so the slab lifts there, and the formula no longer holds.

## Any Loads in a Plane

Now let the forces point in different directions. The plate below, 4 m by 2 m, carries three forces and a couple.

![A plate with three forces and a couple, the equivalent force and couple at a corner, and the single resultant on its line](../../../scripts/plots/fundamentals_force_resultant/fundamentals_force_resultant.png)

The recipe has two steps. First, move every force to one point $O$, here the lower left corner. Each move adds a couple equal to the moment of the force about $O$. Forces at one point simply add, and so do couples:

$$
\mathbf{R} = \sum_i \mathbf{F}_i,
\qquad \mathbf{M}_O = \sum_i \mathbf{r}_i \times \mathbf{F}_i + \sum_j \mathbf{C}_j
$$

In a plane a table does the work, with $M = xF_y - yF_x$ in the last column:

| Load | acts at (m) | $F_x$ (N) | $F_y$ (N) | moment about $O$ (N·m) |
| --- | --- | --- | --- | --- |
| 400 N down | (0.5, 2) | 0 | −400.0 | −200.0 |
| 300 N, $60^\circ$ below $x$ | (2.5, 2) | 150.0 | −259.8 | −949.5 |
| 250 N to the left | (4, 0.5) | −250.0 | 0 | 125.0 |
| couple |  |  |  | 400.0 |
| Sum |  | −100.0 | −659.8 | −624.5 |

The middle panel shows this state: a force of 667 N at the corner and a clockwise couple of 625 N·m.

Second, get rid of the couple. Slide the force sideways until its own moment about $O$ equals the couple. The distance is

$$
d = \frac{|M_O|}{R} = \frac{624.5}{667.3} = 0.936\ \text{m}
$$

and the line consists of all points with $xR_y - yR_x = M_O$. It crosses the bottom edge at $x = -624.5/(-659.8) = 0.947$ m and the top edge at 1.250 m. The side needs a moment's thought: a downward force has to pass to the right of $O$ to turn clockwise about it, and in the right panel it does.

This always works in a plane, with one exception. If the forces add up to zero there is nothing to slide, and the system is a pure couple.

## What Is Kept and What Is Lost

Two loads are **equivalent** if they have the same $\mathbf{R}$ and the same moment about one point. They then agree about every other point $P$, because both moments change by the same amount:

$$
\mathbf{M}_P = \mathbf{M}_O + \mathbf{r}_{PO} \times \mathbf{R}
$$

For the same reason $\mathbf{M}$ on its own says little. A pitching moment without its reference point cannot be used.

Equivalent loads give the same reactions and the same motion of a rigid body. They do not give the same stresses. Four columns at the corners bend the slab quite differently from one load of 100 kN at $(1.6, 1.5)$ m. Reduce a load to find what holds a body up; go back to the real load to find out what goes on inside it.

Some families of forces reduce further than others, and the table also tells how many equations of [equilibrium](../statics/rigid_body_equilibrium.md) they provide.

| Forces | Numbers that describe the resultant | Simplest equivalent |
| --- | --- | --- |
| through one point, in a plane | 2 | a force through that point |
| through one point, in space | 3 | a force through that point |
| in a plane | 3 | a force, or a couple |
| parallel, in space | 3 | a force, or a couple |
| any, in space | 6 | a wrench |

## In Space: the Wrench

In space the couple cannot always be slid away. Sliding a force sideways makes a couple perpendicular to the force. Any part of $\mathbf{M}_O$ that lies along $\mathbf{R}$ must stay.

What is left is a force together with a couple about its own line, a **wrench**. A screwdriver delivers one: push and twist. The ratio of the couple to the force is a length, the pitch

$$
p = \frac{\mathbf{R} \cdot \mathbf{M}_O}{R^2}
$$

and the line passes through the point $`\mathbf{r}_P = \mathbf{R} \times \mathbf{M}_O / R^2`$ measured from $O$.

**Example.** Three forces act on a frame: $(0, 0, -400)$ N at $(1, 0, 0)$ m, $(300, 0, 0)$ N at $(0, 2, 0)$ m and $(0, 200, 0)$ N at $(0, 0, 1.5)$ m. Adding them and their moments gives

$$
\mathbf{R} = (300, 200, - 400)\ \text{N},
\qquad \mathbf{M}_O = (-300, 400, - 600)\ \text{N·m}
$$

Then $`\mathbf{R} \cdot \mathbf{M}_O = -90\,000 + 80\,000 + 240\,000 = 230\,000`$ N²·m and $`R^2 = 290\,000`$ N². The pitch is 0.793 m, and the couple that cannot be removed is $pR = 0.793 \times 538.5 = 427$ N·m. The line of the wrench goes through $(0.138, 1.034, 0.621)$ m.

In a plane, and for parallel forces, $\mathbf{M}_O$ is always perpendicular to $\mathbf{R}$. The pitch is zero, and that is why the plate and the slab could be reduced to a single force.

## Loads Spread Over a Length

Snow on a roof beam is a load per metre, $w(x)$. Cut the beam into short pieces, each with the load $`w\,dx`$, and use the formulas for parallel forces. The sums become integrals:

```math
R = \int_0^L w\,dx, \qquad \bar{x} = \frac{1}{R}\int_0^L x\,w\,dx
```

The first is the area under the load curve; the second is the centre of that area. So most cases can be read off a sketch.

| Load | Resultant | Where it acts |
| --- | --- | --- |
| uniform $w$ over $L$ | $wL$ | in the middle |
| triangle, 0 to $w_1$ | $\tfrac{1}{2}w_1L$ | $\tfrac{2}{3}L$ from the zero end |
| trapezoid, $w_0$ to $w_1$ | $`\tfrac{1}{2}(w_0 + w_1)L`$ | $`\dfrac{L}{3}\,\dfrac{w_0 + 2w_1}{w_0 + w_1}`$ from the $w_0$ end |

As with the slab, the replacement serves for reactions, not for what happens inside the beam. [Free-Body Diagrams](./free_body_diagrams.md) shows what goes wrong otherwise.

## Surface Loads and Fluid Pressure

A gate 2 m wide holds back water 3 m deep. The pressure grows with the depth $y$ as $\rho g y$, from zero at the surface to 29.4 kPa at the bottom. Per metre of depth the load is $\rho g b y$, a triangle, so with $\rho g = 9.81$ kN/m³

```math
F = \int_0^h \rho g\,b\,y\,dy = \frac{\rho g b h^2}{2} = \frac{9.81 \times 2 \times 3^2}{2} = 88.3\ \text{kN}
```

It acts at two thirds of the depth, 1 m above the bottom, and tries to turn the gate about its foot with 88.3 kN·m.

A flow solver has no formula to integrate. It knows one pressure in the middle of each small face, multiplies it by the area of the face, and adds up. By hand, with three faces of 1 m height, the pressures at depths 0.5, 1.5 and 2.5 m give 9.81, 29.43 and 49.05 kN. The sum is 88.29 kN, exactly right, because the pressure varies linearly and its value in the middle is its mean. The moment about the foot is

$$
9.81(2.5) + 29.43(1.5) + 49.05(0.5) = 93.2\ \text{kN·m}
$$

which is 5.6% too large. Within each face the load leans towards the bottom, and lumping it at the centre lifts it slightly.

![A gate with the pressure forces on six faces and their resultant, and the error of the moment against the number of faces](../../../scripts/plots/fundamentals_force_resultant/pressure_resultant.png)

For this load the error is $50/n^2$ percent with $n$ faces. In the right panel it falls as a straight line, a factor of four for every doubling, down to 1.4% with six faces. The top point, a single face, is the classic mistake drawn in red on the left: put the total force at mid-depth and the moment is 50% too large. For a gate hinged at the top the same mistake would err on the unsafe side.

For any surface, let $\mathbf{n}$ be the unit normal pointing out of the body into the fluid. The fluid pushes against it with the pressure $p$ and drags along the wall with the shear stress $\boldsymbol{\tau}_w$. The total force and moment are

```math
\mathbf{F} = \oint_S (-p\,\mathbf{n} + \boldsymbol{\tau}_w)\,dA \approx \sum_f (-p_f\,\mathbf{n}_f + \boldsymbol{\tau}_{w,f})A_f, \qquad \mathbf{M}_O \approx \sum_f \mathbf{r}_f \times (-p_f\,\mathbf{n}_f + \boldsymbol{\tau}_{w,f})A_f
```

where the sums run over the wall faces $f$ with area $A_f$ and centre $\mathbf{r}_f$. Watch the minus sign: pressure pushes into the body. A uniform pressure on a closed surface adds up to nothing, so the atmospheric value may be subtracted first. In a computation it should be, or the small difference between two large sums drowns in round-off.

These sums are the bridge from fluid to structural mechanics. Drag and lift are two components of $\mathbf{F}$, and the forces on single faces can be handed to a finite element model of the body ([Pressure Forces on Structures](../fluid_loading/pressure_forces.md)). Curved walls and buoyancy are treated in [Hydrostatics](../../fluid_mechanics/fluid_statics/hydrostatics.md).

## When Everything Adds Up to Nothing

A body stays at rest when its loads, with the forces from its supports included, are equivalent to zero: $\mathbf{R} = \mathbf{0}$ and $\mathbf{M}_O = \mathbf{0}$. By the transfer rule it is enough to check the moment about one point. The rest of statics is the business of using these equations to find forces that we do not know, and that begins with a clean picture of [which forces act](./free_body_diagrams.md).

## Related Scripts

- [Coplanar Force Resultant](../../../scripts/plots/fundamentals_force_resultant/): reduces the loads on the plate, the slab and the gate of this note to single forces and finds where they act.

## Exercises

**Exercise 1.** Two cables pull on a hook. The first pulls with 500 N in the direction $(4, 6, -3)$, the second with 400 N in the direction $(-2, 3, -6)$. Find the resultant. Why is it less than 900 N?

<details>
<summary>Answer</summary>

$\mathbf{T}_1 = 500(4, 6, -3)/\sqrt{61} = (256.1, 384.1, -192.1)$ N and $\mathbf{T}_2 = 400(-2, 3, -6)/7 = (-114.3, 171.4, -342.9)$ N.

The sum is $(141.8, 555.5, -534.9)$ N, with size 784 N. Only parallel forces add up in full; here the $x$ components partly cancel.

</details>

**Exercise 2.** Where must a fifth column of 20 kN stand on the slab so that the resultant of all five passes through the centre $(2, 1.5)$ m?

<details>
<summary>Answer</summary>

The total is 120 kN, so the moments must be $\sum F_ix_i = 240$ and $\sum F_iy_i = 180$ kN·m. The four columns supply 160 and 150. The rest gives $20x = 80$ and $20y = 30$: the column stands at $(4, 1.5)$ m, in the middle of the right edge.

</details>

**Exercise 3.** A beam of 3 m carries the load $w(x) = 2 + x^2$ kN/m, with $x$ in metres. Find the resultant and its position.

<details>
<summary>Answer</summary>

```math
R = \int_0^3 (2 + x^2)\,dx = 15\ \text{kN}, \qquad \bar{x} = \frac{1}{15}\int_0^3 (2x + x^3)\,dx = \frac{9 + 20.25}{15} = 1.95\ \text{m}
```

</details>

**Exercise 4.** A force $(0, 0, 500)$ N acts at $O$ together with a couple $(300, -200, 400)$ N·m. Reduce them to a wrench.

<details>
<summary>Answer</summary>

$`\mathbf{R} \cdot \mathbf{M}_O = 200\,000`$ and $`R^2 = 250\,000`$, so the pitch is 0.8 m and the remaining couple $0.8 \times 500 = 400$ N·m about the vertical.

The line passes through $`\mathbf{R} \times \mathbf{M}_O/R^2 = (0.4, 0.6, 0)`$ m. Check: a vertical force of 500 N there has the moment $(300, -200, 0)$ N·m about $O$, exactly the part that was missing.

</details>

**Exercise 5.** The gate is hinged at the water surface instead of at its foot, and held by a stop at the bottom. How large is the force on the stop? What would you get with the resultant placed at mid-depth?

<details>
<summary>Answer</summary>

About the hinge the water has the arm 2 m, so $3S = 88.3 \times 2$ and $S = 58.9$ kN.

With the arm 1.5 m the answer would be 44.1 kN, a quarter too small, and the stop would be designed too weak.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., Mazurek, D. F., & Eisenberg, E. R., *Vector Mechanics for Engineers: Statics and Dynamics*, 12th ed., McGraw-Hill, 2019.
- Meriam, J. L., Kraige, L. G., & Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- White, F. M., *Fluid Mechanics*, 8th ed., McGraw-Hill, 2016.
- Anderson, J. D., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill, 2017.
