# Vector Analysis in Mechanics

A horse on the towpath pulls a barge along a canal. The rope makes an angle of $20^\circ$ with the water and is pulled with 500 N. The barge cannot leave the canal, so only part of this pull moves it along; the rest drags it towards the bank, where the rudder has to resist it. How is the pull divided?

![A barge towed at an angle, with the pull split into a forward and a sideways part, and the two parts against the angle of the rope](../../../scripts/plots/fundamentals_coordinate_rotation/barge_tow.png)

A force is an arrow. It has a size and a direction, and both matter. Vectors are the bookkeeping that lets us split such arrows, add them and turn them without redrawing the picture each time. Only four operations are needed for the whole of mechanics: adding, projecting (the dot product), twisting (the cross product) and changing the point of view (a rotation). This note introduces each with a job it does.

## Splitting an Arrow

Draw the rope force $\mathbf{F}$ and drop a perpendicular on the direction of the canal. The right triangle gives the two parts,

$$
F_{\text{forward}} = 500 \cos 20^\circ = 470\ \text{N},
\qquad F_{\text{sideways}} = 500 \sin 20^\circ = 171\ \text{N}
$$

The parts do not add up to 500, and need not: they are the sides of a triangle, not pieces of a length. What adds up is their squares, $470^2 + 171^2 = 500^2$.

The right panel of the figure shows why a horse can walk on the bank at all. The cosine is flat near zero, so at $20^\circ$ only 6% of the pull is lost. The sideways part is not so forgiving: it rises in proportion to the angle from the start.

In space there are three perpendicular directions. Let $\mathbf{i}$, $\mathbf{j}$, $\mathbf{k}$ be arrows of length one along the axes $x$, $y$, $z$. Then

$$
\mathbf{F} = F_x \mathbf{i} + F_y \mathbf{j} + F_z \mathbf{k},
\qquad F = |\mathbf{F}| = \sqrt{F_x^2 + F_y^2 + F_z^2}
$$

and we also write $(F_x, F_y, F_z)$ for short. The axes are **right-handed**: if the fingers of the right hand curl from $x$ to $y$, the thumb points along $z$. Adding forces head to tail means adding components, $\mathbf{A} + \mathbf{B} = (A_x + B_x,\ A_y + B_y,\ A_z + B_z)$, which is the whole reason for using them.

One thing the components do not record is where the force acts. For the balance of forces it does not matter. For turning it does, and then the line along which the force acts has to be stated as well.

## Forces Along a Line

The direction of a cable is hardly ever given as angles. What we know is where its ends are. A cable runs from the top of a mast at $A(1, 0, 3)$ m to an anchor at $B(5, 6, 0)$ m, and pulls with 500 N. What force does the mast feel?

Go from $A$ to $B$ by subtracting coordinates, end minus start:

$$
\mathbf{r}_{AB} = (5 - 1,\ 6 - 0,\ 0 - 3) = (4,\ 6,\ - 3)\ \text{m},
\qquad |\mathbf{r}_{AB}| = \sqrt{16 + 36 + 9} = 7.81\ \text{m}
$$

Divide this arrow by its own length and it becomes a **unit vector** $\hat{\mathbf{u}}$: pure direction, length one, no units. Multiply by the tension and we have the force:

```math
\mathbf{T} = T\,\frac{\mathbf{r}_{AB}}{|\mathbf{r}_{AB}|} = 500\,(0.512,\ 0.768,\ -0.384) = (256,\ 384,\ -192)\ \text{N}
```

![A cable from a mast to an anchor in the ground, with the box of its three length components and the matching force components](../../../scripts/plots/fundamentals_coordinate_rotation/cable_vector.png)

The orange box in the figure makes the rule visible. The three force components are in the same ratio as the three lengths, 4 to 6 to −3, with 64 N for every metre. The cable pulls the mast forward, to the side and down.

Two slips are common. One is to forget the division by the length; the force then comes out 7.81 times too large. The other is to subtract in the wrong order, and get a cable that pushes. A cable force on a body always points from the body towards the other end of the cable.

The three components of a unit vector have a meaning of their own. They are the cosines of the angles $\alpha$, $\beta$, $\gamma$ between the vector and the axes, and because the vector has length one,

$$
\cos^2 \alpha + \cos^2 \beta + \cos^2 \gamma = 1
$$

For the cable the angles are $59.2^\circ$, $39.8^\circ$ and $112.6^\circ$. The last is more than $90^\circ$ because the cable goes down. The identity also says that only two of the angles can be chosen freely.

## The Dot Product: How Much Along?

The horse question can be asked in space. A force $\mathbf{F}$ acts on something that can move only along a rail with direction $\hat{\mathbf{u}}$. How much of the force is along the rail? Multiply corresponding components and add:

$$
\mathbf{A} \cdot \mathbf{B} = A_x B_x + A_y B_y + A_z B_z = AB \cos \theta
$$

Here $\theta$ is the angle between the two. That the easy left side equals the useful right side follows from the law of cosines: work out $|\mathbf{A} - \mathbf{B}|^2$ in components, where it is $A^2 + B^2 - 2(A_xB_x + A_yB_y + A_zB_z)$, and compare with $A^2 + B^2 - 2AB\cos\theta$.

If $\mathbf{B}$ is a unit vector, the result is the part of $\mathbf{A}$ in that direction. The rest is at right angles to it:

```math
F_\parallel = \mathbf{F} \cdot \hat{\mathbf{u}}, \qquad \mathbf{F}_\perp = \mathbf{F} - F_\parallel\,\hat{\mathbf{u}}
```

**Example.** A force of $(30, -40, 20)$ N acts on a slider while it moves by $(5, 2, -3)$ m. The work is

$$
W = \mathbf{F} \cdot \mathbf{d} = 150 - 80 - 60 = 10\ \text{J}
$$

The force is 53.9 N and the path 6.16 m, whose product is 332 J, so 10 J is very little. The angle explains it: $\cos\theta = 10/332$, so $\theta = 88.3^\circ$. The force is almost square to the motion and mostly presses the slider against its guide.

## The Cross Product: Which Way Does It Turn?

Turning needs an axis, so the product that describes it has to produce a direction. The **cross product** of $\mathbf{A}$ and $\mathbf{B}$ is a vector perpendicular to both. Its length is $AB\sin\theta$, the area of the parallelogram they span, and its sense follows from the right hand: fingers from $\mathbf{A}$ to $\mathbf{B}$, thumb along the result. In components,

```math
\mathbf{A} \times \mathbf{B} = \begin{vmatrix} \mathbf{i} & \mathbf{j} & \mathbf{k} \\ A_x & A_y & A_z \\ B_x & B_y & B_z \end{vmatrix} = \begin{bmatrix} A_yB_z - A_zB_y \\ A_zB_x - A_xB_z \\ A_xB_y - A_yB_x \end{bmatrix}
```

The order matters: $\mathbf{B} \times \mathbf{A} = -\mathbf{A} \times \mathbf{B}$. Parallel vectors give zero.

Its main use is the moment of a force, $\mathbf{M}_O = \mathbf{r} \times \mathbf{F}$, where $\mathbf{r}$ leads from the point $O$ to the force. For $\mathbf{F} = (4, -3, 5)$ kN acting at $\mathbf{r} = (2, 1, -1)$ m,

```math
\mathbf{M}_O = \begin{bmatrix} 1 \cdot 5 - (-1)(-3) \\ (-1) \cdot 4 - 2 \cdot 5 \\ 2(-3) - 1 \cdot 4 \end{bmatrix} = \begin{bmatrix} 2 \\ -14 \\ -10 \end{bmatrix}\ \text{kN·m}
```

There is a free check, and it is worth making a habit. The result must be perpendicular to both factors, so its dot product with each is zero: $4 \cdot 2 + (-3)(-14) + 5(-10) = 8 + 42 - 50 = 0$. What the moment means is the subject of [Moments and Couples](./moments_couples.md).

Putting the two products together gives a number:

```math
\mathbf{A} \cdot (\mathbf{B} \times \mathbf{C}) = \begin{vmatrix} A_x & A_y & A_z \\ B_x & B_y & B_z \\ C_x & C_y & C_z \end{vmatrix}
```

This **scalar triple product** is the volume of the box spanned by the three vectors, with a sign. It does not change if the vectors are shifted round in a circle, and it is zero when they lie in one plane. With a unit vector in first place it gives the moment about an axis. The other combination, used in [rotating frames](../dynamics/kinematics_particles.md), obeys $\mathbf{A} \times (\mathbf{B} \times \mathbf{C}) = \mathbf{B}(\mathbf{A} \cdot \mathbf{C}) - \mathbf{C}(\mathbf{A} \cdot \mathbf{B})$.

## One Force, Two Frames

Wind loads are measured relative to the wind, but the walls of a building have their own directions. Someone has to translate. The force itself stays what it is; only the numbers that describe it change.

Let the new axes have unit vectors $\mathbf{e}'_1$, $\mathbf{e}'_2$, $\mathbf{e}'_3$. A component is a projection, so each new component is a dot product with a new unit vector. Stack the three as rows of a matrix:

$$
\mathbf{F}' = Q \mathbf{F},
\qquad Q_{ij} = \mathbf{e}'_i \cdot \mathbf{e}_j
$$

For axes turned by an angle $\theta$ about $z$, counterclockwise when seen from above,

```math
Q_z(\theta) = \begin{bmatrix} \cos\theta & \sin\theta & 0 \\ -\sin\theta & \cos\theta & 0 \\ 0 & 0 & 1 \end{bmatrix}
```

The rows have length one and are perpendicular to each other, so $QQ^{\mathsf{T}} = I$. Going back is therefore as easy as swapping rows and columns: $\mathbf{F} = Q^{\mathsf{T}}\mathbf{F}'$.

**Example.** Take $\mathbf{F} = (300, 400)$ N and turn the frame by $30^\circ$:

$$
F_{x'} = 300(0.866) + 400(0.5) = 459.8\ \text{N},
\qquad F_{y'} = -300(0.5) + 400(0.866) = 196.4\ \text{N}
$$

Its length is $\sqrt{459.8^2 + 196.4^2} = 500$ N, as before.

![A force resolved in two frames, and its components while the frame turns through a full circle](../../../scripts/plots/fundamentals_coordinate_rotation/fundamentals_coordinate_rotation.png)

In the left panel, find the feet of the dashed perpendiculars on the orange axes. On the right the frame turns all the way round. Each component runs through a full wave, the dashed length does not move, and $F_{x'}$ reaches 500 N at $53.1^\circ$, where the new axis lies along the force.

The usual mistake is to use $Q$ where $Q^{\mathsf{T}}$ belongs, which turns the wrong way. Test the matrix on a vector you know: one that lies along the new $x'$ axis must come out with a single non-zero component.

### Turning twice

In space a second trap appears. Take a book, lay it flat, tip it by $90^\circ$ about the $x$ axis and then turn it by $90^\circ$ about the $z$ axis. Start again and do the same two turns in the opposite order.

![A book after two quarter turns taken in both orders, ending in two different positions](../../../scripts/plots/fundamentals_coordinate_rotation/rotation_order.png)

The book ends up in two different positions. In matrix form, $Q_xQ_z \neq Q_zQ_x$. So a statement such as "yaw 30, pitch 10, roll 5" means nothing until the order is agreed on, and mixing up conventions between two programs is a well-known way to send loads in a wrong direction. In [aircraft work](../transportation/airplanes/airplane_stability.md) the agreed order is yaw, then pitch, then roll. For small angles the order hardly matters: the difference is of the size of the product of the angles, so two turns of $1^\circ$ disagree by about $0.02^\circ$.

Stress, which is described by a matrix $\sigma$, changes with two factors, $\sigma' = Q\sigma Q^{\mathsf{T}}$. That is where [Mohr's circle](../strength_materials/stress_strain.md) comes from.

### Axes that turn as you move

For pipes, shafts and turbines it is natural to use the distance $r$ from the axis and the angle $\theta$ around it. The unit vectors are then

```math
\hat{\mathbf{e}}_r = (\cos\theta,\ \sin\theta,\ 0), \qquad \hat{\mathbf{e}}_\theta = (-\sin\theta,\ \cos\theta,\ 0)
```

which are the first two rows of $Q_z(\theta)$. They point in different directions at different places, so they change while a particle moves, and their derivatives turn up in its velocity and acceleration. Exercise 4 works this out.

## Related Scripts

- [Coordinate Rotation of a Force Vector](../../../scripts/plots/fundamentals_coordinate_rotation/): splits the pull on a barge, builds a cable force from two points, and transforms components between rotated frames.
- [Moment of a Force About a Point and an Axis](../../../scripts/algorithms/fundamentals_moment_about_axis/): computes the moment of a 3D force about a point and about an axis with cross and triple products.

## Exercises

**Exercise 1.** Find the length and the direction angles of $\mathbf{A} = (3, -4, 12)$, and check the identity for the cosines.

<details>
<summary>Answer</summary>

$|\mathbf{A}| = \sqrt{9 + 16 + 144} = 13$. The angles are $\cos^{-1}(3/13) = 76.7^\circ$, $\cos^{-1}(-4/13) = 107.9^\circ$ and $\cos^{-1}(12/13) = 22.6^\circ$, and $(9 + 16 + 144)/169 = 1$.

</details>

**Exercise 2.** Split $\mathbf{F} = (30, -40, 20)$ N into parts along and across the direction $(2, -2, 1)$.

<details>
<summary>Answer</summary>

The direction has length 3, so $\hat{\mathbf{u}} = (2, -2, 1)/3$ and $`F_\parallel = (60 + 80 + 20)/3 = 53.3`$ N.

```math
\mathbf{F}_\perp = (30, -40, 20) - 53.3\,(0.667, -0.667, 0.333) = (-5.56, -4.44, 2.22)\ \text{N}
```

Its size is 7.45 N, and $53.3^2 + 7.45^2 = 2900 = |\mathbf{F}|^2$.

</details>

**Exercise 3.** A triangular panel has corners $(1, 0, 0)$, $(0, 2, 0)$ and $(0, 0, 3)$ m. Find its area and a unit normal. What force does a pressure difference of 2 kPa exert on it?

<details>
<summary>Answer</summary>

Two edges are $(-1, 2, 0)$ and $(-1, 0, 3)$ m. Their cross product is $(6, 3, 2)$ m², with length 7. The triangle is half the parallelogram, 3.5 m², and the normal is $(6, 3, 2)/7$.

The force is $2 \times 3.5 = 7$ kN along the normal, so $(6, 3, 2)$ kN, or its opposite if the higher pressure is on the other side.

</details>

**Exercise 4.** Differentiate $`\hat{\mathbf{e}}_r`$ and $`\hat{\mathbf{e}}_\theta`$ with respect to time, and use the result to find the velocity of a point at $`\mathbf{r} = r\hat{\mathbf{e}}_r`$. How fast is a point with $r = 2$ m, $\dot{r} = 1$ m/s and $\dot{\theta} = 3$ rad/s?

<details>
<summary>Answer</summary>

By the chain rule, $`d\hat{\mathbf{e}}_r/dt = \dot{\theta}(-\sin\theta, \cos\theta, 0) = \dot{\theta}\hat{\mathbf{e}}_\theta`$, and in the same way $`d\hat{\mathbf{e}}_\theta/dt = -\dot{\theta}\hat{\mathbf{e}}_r`$. Then

```math
\mathbf{v} = \frac{d}{dt}(r\hat{\mathbf{e}}_r) = \dot{r}\,\hat{\mathbf{e}}_r + r\dot{\theta}\,\hat{\mathbf{e}}_\theta
```

The components are 1 and 6 m/s, so the speed is $\sqrt{37} = 6.08$ m/s.

</details>

**Exercise 5.** Express the cable force $(256, 384, -192)$ N in a frame turned by $30^\circ$ about $z$. What must not change?

<details>
<summary>Answer</summary>

$T_{x'} = 256(0.866) + 384(0.5) = 413.8$ N, $T_{y'} = -256(0.5) + 384(0.866) = 204.6$ N and $T_{z'} = -192$ N.

The length, 500 N, cannot change under any rotation. Here the vertical component stays the same as well, because the turn is about the vertical.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., Mazurek, D. F., & Eisenberg, E. R., *Vector Mechanics for Engineers: Statics and Dynamics*, 12th ed., McGraw-Hill, 2019.
- Meriam, J. L., Kraige, L. G., & Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Spiegel, M. R., Lipschutz, S., & Spellman, D., *Vector Analysis*, 2nd ed., Schaum's Outline Series, McGraw-Hill, 2009.
- Kreyszig, E., *Advanced Engineering Mathematics*, 10th ed., Wiley, 2011.
- Goldstein, H., Poole, C., & Safko, J., *Classical Mechanics*, 3rd ed., Addison-Wesley, 2002.
