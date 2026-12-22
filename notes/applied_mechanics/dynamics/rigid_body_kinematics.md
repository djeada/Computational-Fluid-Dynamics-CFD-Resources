# Rigid Body Kinematics

Photograph a bicycle that rides past. In the picture the spokes near the ground are sharp and those at the top are a blur. Yet it is one wheel, turning at one rate. How can its lower part be slower than its upper part?

![Velocities of the points of a rolling wheel, and the paths of points on the rim, halfway out and at the centre](../../../scripts/plots/dynamics_rolling_and_falling/rolling_wheel.png)

The left panel has the answer. A rolling wheel does two things at the same time: it moves forward and it turns. At the top the two velocities add up, at the bottom they cancel. The point on the ground is, for an instant, at rest.

A body is **rigid** if the distances between its points do not change. This is a severe restriction, and it makes life easy. Its whole motion in a plane is described by the motion of one point and one angle. This note derives the relations between the points of a body, uses them to take apart the mechanism of a piston engine, and then asks how motion looks from a body that turns.

## Turning About an Axis

All points of a body turn through the same angle $\theta$ in the same time. So the body as a whole has an **angular velocity** $\omega = \dot\theta$ and an **angular acceleration** $\alpha = \dot\omega$, positive counterclockwise. A point at distance $r$ from the axis moves on a circle, and from the [kinematics of particles](kinematics_particles.md#along-and-across-the-path)

$$
v = \omega r,
\qquad a_t = \alpha r,
\qquad a_n = \omega^2r
$$

where $a_n$ points to the axis. For constant $\alpha$, the formulas of straight motion hold with $\theta$, $\omega$, $\alpha$ in place of $s$, $v$, $a$.

**Example.** A grinding wheel of 0.5 m radius starts with $\alpha = 4$ rad/s². After 3 s it turns at 12 rad/s. A point of the rim moves at 6 m/s, gains speed at 2 m/s² and is pulled inwards at 72 m/s². In fast machines the inward part nearly always dominates, since it grows with the square of the speed. It is what bursts flywheels.

## Two Points of One Body

Let $A$ and $B$ be two points of a body in plane motion. The vector $`\mathbf{r}_{B/A}`$ from $A$ to $B$ has a fixed length. The only thing it can do is turn, with the body. Therefore

$$
\mathbf{v}_B = \mathbf{v}_A + \boldsymbol{\omega} \times \mathbf{r}_{B/A}
$$

In components, if $`\mathbf{r}_{B/A} = (x, y)`$, the last term is $\omega(-y, x)$. It is always at right angles to the line from $A$ to $B$. Two points of a rigid body cannot have different velocities *along* their connecting line, or the body would stretch.

Differentiate once more. The product rule gives one term for the change of $\boldsymbol{\omega}$ and one for the turning of $`\mathbf{r}_{B/A}`$:

$$
\mathbf{a}_B = \mathbf{a}_A + \boldsymbol{\alpha} \times \mathbf{r}_{B/A} -
\omega^2\mathbf{r}_{B/A}
$$

The last term points from $B$ to $A$ and is there even when $\alpha = 0$. Forgetting it is the most common error in this subject.

### The Point That Stands Still

At any instant in which $\omega \ne 0$ there is one point, in the body or beside it, with zero velocity. It is the **instantaneous centre**. All other points move as if the body were turning about it, at right angles to the connecting line and with $v = \omega d$. To find it, draw the perpendiculars to the velocities of two points. They meet in the centre.

For the rolling wheel it is the point of contact. If the wheel of radius $R = 0.3$ m has the speed $v_G = 3$ m/s, then $\omega = v_G/R = 10$ rad/s. The top, at the distance $2R$, moves at 6 m/s, and the points level with the axle at $\sqrt2 \times 3 = 4.24$ m/s, obliquely.

The word *instantaneous* is to be taken seriously. The rim point touches the ground, stops, and moves off again: the sharp tips in the right panel of the figure are these moments. It has no velocity but does have an acceleration, $\omega^2R = 30$ m/s² straight up. So never use the instantaneous centre as if it were a fixed axle when working out accelerations.

## The Crank and the Piston

A crank $OA$ of $r = 0.1$ m turns at a constant $\omega = 10$ rad/s counterclockwise. A rod $AB$ of $l = 0.3$ m connects it to a piston $B$ that slides along a line through $O$. How fast is the piston when the crank stands at $\theta = 60^\circ$?

**Positions.** $A = (0.0500, 0.0866)$ m. The rod reaches down to the line, so its horizontal extent is $\sqrt{0.3^2 - 0.0866^2} = 0.2872$ m, and $`\mathbf{r}_{B/A} = (0.2872, -0.0866)`$ m.

**Velocities.** $A$ moves on a circle: $`\mathbf{v}_A = 10(-0.0866, 0.0500) = (-0.866, 0.500)`$ m/s. For $`B`$ we know only the direction. With the unknown $`\omega_{AB}`$ of the rod,

```math
\begin{aligned}
  v_B &= -0.866 + 0.0866\,\omega_{AB} \\
  0 &= 0.500 + 0.2872\,\omega_{AB}
\end{aligned}
```

The second line gives $\omega_{AB} = -1.741$ rad/s, clockwise, and the first $v_B = -1.017$ m/s, towards the crank.

![The mechanism at 60 degrees with the instantaneous centre of the rod, and the piston velocity over one turn](../../../scripts/algorithms/dynamics_slider_crank_kinematics/dynamics_slider_crank_kinematics.png)

The picture confirms it. The perpendicular to $\mathbf{v}_A$ is the line of the crank, that to $\mathbf{v}_B$ is vertical, and they meet at a height of 0.584 m above the piston. Hence $v_B = 1.741 \times 0.584 = 1.017$ m/s.

The right panel repeats this for the whole turn. The dots come from an independent route, differences of the exact position $x_B = r\cos\theta + \sqrt{l^2 - r^2\sin^2\theta}$. The dotted curve would be right for an infinitely long rod. The real rod is slanted, and this shifts the greatest speed, 1.055 m/s, to $73^\circ$, before the crank is upright. When it *is* upright, at $90^\circ$, both ends of the rod have the same velocity of 1 m/s and the rod does not turn at all.

**Accelerations.** $`\mathbf{a}_A = -\omega^2\mathbf{r}_A = (-5.00, -8.66)`$ m/s². Again two components, with $\omega_{AB}^2 = 3.030$:

```math
\begin{aligned}
  a_B &= -5.00 + 0.0866\,\alpha_{AB} - 3.030(0.2872) \\
  0 &= -8.66 + 0.2872\,\alpha_{AB} + 3.030(0.0866)
\end{aligned}
```

So $\alpha_{AB} = 29.2$ rad/s² and $a_B = -3.34$ m/s².

![Piston acceleration with its approximations, and the angular velocity of the rod](../../../scripts/algorithms/dynamics_slider_crank_kinematics/slider_acceleration.png)

Over the whole turn the acceleration is far from a sine curve. At the outer end of the stroke it is $-r\omega^2(1 + r/l) = -13.3$ m/s², at the inner end only $+r\omega^2(1 - r/l) = 6.7$ m/s². The dashed curve is the approximation that engine designers use,

$$
a_B \approx - r\omega^2\left(\cos\theta + \frac rl\cos2\theta\right)
$$

It follows from expanding the square root for a small $r/l$, and is hard to tell from the exact curve. The second term oscillates twice per turn. In a four-cylinder engine the first terms of the pistons cancel in pairs, and the second ones add up: this is the hum of such engines.

At 10 rad/s these numbers are harmless. But they grow with $\omega^2$. In a car engine with $r = 45$ mm and $l = 144$ mm (typical sizes) at 3000 revolutions per minute, the piston is reversed with 5800 m/s², six hundred times $g$.

## Rotating Reference Frames

A puck slides without friction across a table, in a straight line. Now the table turns, but the puck does not notice. What does someone see who sits on the table?

![Path of a puck seen from the ground and from a rotating table, with the Coriolis and centrifugal accelerations](../../../scripts/plots/dynamics_path_coordinates/rotating_frame.png)

Both panels show the same motion, with dots at the same times. For the person on the table, the puck comes in, veers off to the right and leaves again. As no one touches it, that person has to invent accelerations to account for the curve. We now find them.

Let axes turn with the angular velocity $\boldsymbol{\Omega}$, with their origin at $A$. A vector $\mathbf{Q}$ changes for two reasons. Its components in the turning axes change, and the axes themselves turn:

$$
\frac{d\mathbf{Q}}{dt} = \left(\frac{d\mathbf{Q}}{dt}\right)_{\text{rel}} +
\boldsymbol{\Omega} \times \mathbf{Q}
$$

Apply this to $\mathbf{r}$, the position of a particle $B$ relative to $A$:

$$
\mathbf{v}_B = \mathbf{v}_A + \boldsymbol{\Omega} \times \mathbf{r} +
\mathbf{v}_{\text{rel}}
$$

and then to this velocity. The term $`\boldsymbol{\Omega} \times \mathbf{v}_{\text{rel}}`$ turns up twice, once because $\mathbf{v}_{\text{rel}}$ is turned round and once because $\mathbf{r}$ in $\boldsymbol{\Omega} \times \mathbf{r}$ changes:

$$
\mathbf{a}_B = \mathbf{a}_A + \dot{\boldsymbol{\Omega}} \times \mathbf{r} +
\boldsymbol{\Omega} \times (\boldsymbol{\Omega} \times \mathbf{r}) +
2\boldsymbol{\Omega} \times \mathbf{v}_{\text{rel}} + \mathbf{a}_{\text{rel}}
$$

The first three terms are the acceleration of the spot on the frame where the particle happens to be. The fourth is the **Coriolis acceleration**. For a collar that slides out at 0.5 m/s on an arm turning at 2 rad/s it is $2(2)(0.5) = 2$ m/s², the term $2\dot{r}\dot\theta$ of [polar coordinates](kinematics_particles.md#polar-and-cylindrical-coordinates). They are the same thing under two names. Take one or the other, not both.

For the puck $\mathbf{a}_B = 0$ and $\Omega$ is constant, so the person on the table sees

$$
\mathbf{a}_{\text{rel}} = -2\boldsymbol{\Omega} \times \mathbf{v}_{\text{rel}} +
\Omega^2\mathbf{r}
$$

These are the violet and the orange arrows. The violet one stands at right angles to the path, always to the right on a table that turns counterclockwise. The orange one, the centrifugal acceleration, points away from the centre. Multiplied by the mass they are called inertial forces. No body exerts them. They are the price for describing the motion from a turning frame.

### On the Earth

The Earth turns counterclockwise, seen from above the north pole, at $\Omega = 7.29\times10^{-5}$ rad/s. At the latitude $\lambda$ the ground turns about the vertical with $\Omega\sin\lambda$. Something that moves horizontally at $v$ is therefore deflected to the right in the northern hemisphere, with $2\Omega v\sin\lambda$.

For a train at 30 m/s at $45^\circ$ this is 0.0031 m/s², so a train of 100 t presses on its right-hand rail with 0.3 kN. That is nothing. But the deflection acts for as long as the motion lasts. Air that moves at 30 m/s for a whole day is turned round completely, which is why the wind circles around a low instead of filling it. In a bathtub other disturbances are far stronger, whatever one may have heard.

Flow solvers use the same terms. The flow through a pump or a turbine is much easier to calculate in a frame that turns with the blades, with both accelerations added to the momentum equation ([Governing Equations for CFD](../../numerical/cfd/governing_equations.md)).

## What Is Assumed

No body is perfectly rigid. A connecting rod stretches a little, and bearings have clearance. For the speeds and accelerations of a mechanism this seldom matters. It does once the frequencies of the motion come near the natural frequencies of the parts, and then the question belongs to [Mechanical Vibrations](vibrations.md).

In space, the same relations between two points hold with the cross products written out. What is new is that $\boldsymbol{\omega}$ may change its direction, so that $\boldsymbol{\alpha}$ need not point along it. A spinning top at constant speed has an angular acceleration, because its axis moves round.

## Related Scripts

- [Slider-Crank Kinematics](../../../scripts/algorithms/dynamics_slider_crank_kinematics/): solves the velocity and acceleration of a slider-crank mechanism with the rigid-body relative-motion equations and checks the results against finite differences of the exact slider position.
- [Path, Polar and Rotating-Frame Coordinates](../../../scripts/plots/dynamics_path_coordinates/): computes the puck on the turntable, along with the paths of other particles.
- [Rolling and Falling Bodies](../../../scripts/plots/dynamics_rolling_and_falling/): draws the velocities and paths in a rolling wheel, among other rigid-body problems.
- [Four-Bar Linkage Kinematics](../../../scripts/algorithms/mechanisms_four_bar_linkage/): solves the position, velocity and acceleration of a four-bar linkage over a full crank revolution by vector loop closure, using the Freudenstein equation for position and two linear 2 × 2 systems for the velocities and accelerations.

## Exercises

**Exercise 1.** A flywheel at 1800 revolutions per minute runs down evenly to rest in 30 s. Find $\alpha$ and the number of turns.

<details>
<summary>Answer</summary>

$\omega_0 = 188.5$ rad/s, so $\alpha = -6.28$ rad/s². The mean speed is half of $\omega_0$: $94.25 \times 30 = 2827$ rad, or 450 turns.

</details>

**Exercise 2.** A ladder of 5 m slides down a wall. When its foot is 3 m from the wall, the foot moves away at 0.6 m/s. Locate the instantaneous centre. How fast does the top come down?

<details>
<summary>Answer</summary>

The foot moves horizontally and the top vertically. The perpendiculars meet at the point 3 m from the wall and 4 m up. The foot is 4 m from it, so $\omega = 0.6/4 = 0.15$ rad/s. The top is 3 m from it and comes down at 0.45 m/s.

</details>

**Exercise 3.** Find $v_B$ and $\omega_{AB}$ of the crank mechanism at $\theta = 0$. Where is the instantaneous centre of the rod?

<details>
<summary>Answer</summary>

$`\mathbf{v}_A = (0, 1)`$ m/s and $`\mathbf{r}_{B/A} = (0.3, 0)`$ m. The vertical component gives $`0 = 1 + 0.3\,\omega_{AB}`$, so $\omega_{AB} = -3.33$ rad/s, and the horizontal one $v_B = 0$. The piston is at its dead centre and is itself the instantaneous centre.

</details>

**Exercise 4.** A wheel of radius 0.4 m rolls with $v_G = 2$ m/s and $a_G = 1.2$ m/s². Find the accelerations of its top and of the point of contact.

<details>
<summary>Answer</summary>

$\omega = 5$ rad/s and $\alpha = 3$ rad/s², both clockwise when it rolls to the right. The top has $1.2 + 3(0.4) = 2.4$ m/s² forwards and $25(0.4) = 10$ m/s² down, together 10.3 m/s². The point of contact has $1.2 - 1.2 = 0$ along the ground and 10 m/s² upwards.

</details>

**Exercise 5.** An airliner flies at 250 m/s at a latitude of $45^\circ$ north. How strong is the Coriolis acceleration? By what angle must it bank to fly straight over the ground?

<details>
<summary>Answer</summary>

$2(7.29\times10^{-5})(250)(0.707) = 0.0258$ m/s² to the right. To balance it, the aircraft leans to the left by $\tan^{-1}(0.0258/9.81) = 0.15^\circ$.

</details>

## References

- R. C. Hibbeler, *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
- J. L. Meriam, L. G. Kraige and J. N. Bolton, *Engineering Mechanics: Dynamics*, 9th ed., Wiley, 2018.
- F. P. Beer, E. R. Johnston, P. J. Cornwell and B. P. Self, *Vector Mechanics for Engineers: Dynamics*, 12th ed., McGraw-Hill, 2019.
- J. J. Uicker, G. R. Pennock and J. E. Shigley, *Theory of Machines and Mechanisms*, 5th ed., Oxford University Press, 2017.
- J. H. Ginsberg, *Engineering Dynamics*, Cambridge University Press, 2008.
