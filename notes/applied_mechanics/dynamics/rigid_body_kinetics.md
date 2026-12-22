# Rigid Body Kinetics

Let a hoop, a solid cylinder and a solid ball roll down a slope side by side. They may be large or small, of wood or of steel. The ball always wins, the cylinder comes second and the hoop last.

Weight cannot be the reason, since it does not matter. Nor is it friction in the usual sense: nothing rubs. What decides is *where* in the body the mass sits. This note finds the law for it, applies it to things that roll, slip and fall, and closes with a box thrown into the air, which has a surprise in store.

## Two Laws for One Body

A rigid body is a great many particles held together. For each of them $\mathbf{F} = m\mathbf{a}$ holds. Add them all up and the internal forces cancel in pairs. What remains are two statements. The first is about the centre of mass $G$:

$$
\sum\mathbf{F} = m\mathbf{a}_G
$$

It moves as if all forces acted there. The second comes from adding up the moments about $G$. The internal forces cancel once more, and

$$
\sum\mathbf{M}_G = \dot{\mathbf{H}}_G
$$

where $\mathbf{H}_G$ is the angular momentum about $G$. In plane motion a particle at the distance $r$ from $G$ moves around $G$ with $\omega r$ and contributes $`r\,(\omega r)\,dm`$. So $H_G = I_G\omega$ with

```math
I_G = \int r^2\,dm
\qquad \text{and} \qquad
\sum M_G = I_G\alpha
```

The plane case requires that the body is symmetric about the plane of motion. Otherwise turning about one axis brings moments about the others, as we shall see at the end.

## Resistance to Turning

The **moment of inertia** $I$ plays the part of the mass in rotation. The distance enters as a square, so mass far from the axis counts most.

| Body | Axis | $I$ |
| --- | --- | --- |
| thin hoop, radius $R$ | its own axis | $mR^2$ |
| solid cylinder or disk | its own axis | $\tfrac12mR^2$ |
| solid ball | any diameter | $\tfrac25mR^2$ |
| thin spherical shell | any diameter | $\tfrac23mR^2$ |
| slender rod, length $L$ | across, through the centre | $\tfrac1{12}mL^2$ |
| slender rod | across, through one end | $\tfrac13mL^2$ |
| box with edges $a$, $b$ | through the centre, at right angles to both | $\tfrac1{12}m(a^2 + b^2)$ |

For an axis that does not run through $G$ but parallel to it at a distance $d$,

$$
I = I_G + md^2
$$

This **parallel-axis theorem** follows by writing the positions relative to $G$; the mixed term vanishes, because $G$ is the average position. The rod shows it: $\tfrac1{12}mL^2 + m(L/2)^2 = \tfrac13mL^2$.

**Example.** A clock pendulum consists of a rod of 2 kg and 1 m, held at its upper end, and a disk of 1 kg and 0.1 m radius centred at the lower end. About the pivot the rod has $\tfrac13(2)(1) = 0.667$ kg·m² and the disk $\tfrac12(1)(0.01) + 1(1)^2 = 1.005$ kg·m². Together they make 1.672 kg·m². The size of the disk contributes only 0.005; for the pendulum it is practically a point.

## The Race on the Slope

A round body with $I_G = \kappa mR^2$ rolls down a slope of angle $\theta$. Friction $F$ acts at the point of contact, up the slope. The two laws read

$$
mg\sin\theta - F = ma_G,
\qquad FR = I_G\alpha
$$

Two equations, three unknowns $a_G$, $\alpha$, $F$. The third equation is the condition of **rolling**, $a_G = \alpha R$. Then $F = \kappa ma_G$, and

$$
a_G = \frac{g\sin\theta}{1 + \kappa}
$$

Mass and radius are gone, and $\kappa$ is left: 0.4 for the ball, 0.5 for the cylinder, 1 for the hoop. On $25^\circ$ the accelerations are 2.96, 2.76 and 2.07 m/s². The more of its mass a body carries at the rim, the more of its energy goes into spin.

We assumed that it rolls, and must check. The friction needed is $`F = mg\sin\theta\,\kappa/(1 + \kappa)`$, and the slope can give at most $\mu_smg\cos\theta$. Rolling therefore requires

$$
\mu_s \ge \frac{\kappa}{1 + \kappa}\tan\theta
$$

or 0.155 for the cylinder on $25^\circ$. A cylinder of 8 kg needs 11.1 N. Note that friction here is *not* $\mu_sN$. It is whatever the rolling demands.

![Acceleration of rolling bodies against the slope, and a bowling ball that first slides and then rolls](../../../scripts/plots/dynamics_rolling_and_falling/rolling_friction.png)

On steeper slopes the condition fails, and the body slips. Then $a_G$ and $\alpha$ are no longer linked. Instead we know the friction, $F = \mu_kN$. The left panel is computed with $\mu_s = \mu_k = 0.3$. The dots mark the start of slipping, at $31^\circ$ for the hoop, $42^\circ$ for the cylinder and $46^\circ$ for the ball. Beyond, all three follow the same line as a sliding block, and the race is a draw.

### From Sliding to Rolling

A bowling ball does the opposite. It is thrown at 8 m/s without spin, so it slides. Friction slows the centre, $v = v_0 - \mu_kgt$, and at the same time spins the ball up, $I_G\dot\omega = \mu_kmgR$, or

$$
\omega R = \frac{\mu_kgt}{\kappa}
$$

When the two meet, the ball rolls and the friction disappears. That happens at $t = v_0\kappa/[(1 + \kappa)\mu_kg]$, with the speed $v_0/(1 + \kappa) = \tfrac57v_0$. With $\mu_k = 0.08$, assumed for an oiled lane, it takes 2.91 s and 20.0 m, more than the 18.3 m of the lane. More friction would end the sliding sooner, but the final speed would be the same 5.71 m/s. The coefficient decides when, not what.

## A Rod That Falls Faster Than $g$

A rod of $m = 3$ kg and $L = 1.2$ m is hinged at one end, held level and released. For a body turning about a fixed axis $O$ it is convenient to take moments about $O$, since the unknown force of the hinge then drops out. This is allowed if the inertia is also taken about $O$: $\sum M_O = I_O\alpha$. (About any other moving point one must include the moment of $m\mathbf{a}_G$.) So

$$
mg \frac L2 = \tfrac13mL^2\alpha \quad \implies \quad
\alpha = \frac{3g}{2L} = 12.3\ \text{rad/s}^2
$$

The tip accelerates with $\alpha L = \tfrac32g$. Half as much again as a falling stone\!

![Acceleration along the rod at release, and the force in the pivot during the swing](../../../scripts/plots/dynamics_rolling_and_falling/falling_rod.png)

Lay a row of coins on the rod. Beyond two thirds of its length the rod drops away from under them. Something must pull those parts down harder than their weight, and it is the rest of the rod, through bending. This is why a tall chimney that topples often breaks in mid-air: its upper part cannot keep up.

And the hinge? The centre of mass accelerates with $\tfrac34g$. Newton's law gives $mg - R = \tfrac34mg$, so the hinge carries just a quarter of the weight, 7.4 N, at the moment of release. As the rod swings down its speed builds up. The energy gives $\omega^2 = 3g\sin\varphi/L$ after it has turned by $\varphi$, and the hinge must supply the centripetal force as well. At the bottom $\omega = 4.95$ rad/s and

```math
R = mg + m\omega^2 \frac L2 = mg + \tfrac32mg = 2.5\, mg = 73.6\ \text{N}
```

The right panel shows what lies between. Whoever designs the hinge for the weight alone will be surprised.

## Pulley with Two Masses

A cord with 6 kg at one end and 4 kg at the other runs over a pulley, a solid disk of 4 kg. In statics the pull is the same on both sides of a pulley. Here it is not. Let $a$ be the downward acceleration of the larger mass. If the cord does not slip, $\alpha = a/R$, and

$$
6g - T_1 = 6a,
\qquad T_2 - 4g = 4a,
\qquad (T_1 - T_2)R = \tfrac12(4)R^2 \frac aR
$$

Divide the last one by $R$ and add all three:

```math
2g = (6 + 4 + 2)\, a \quad \implies \quad a = 1.635\ \text{m/s}^2
```

with $T_1 = 49.05$ N and $T_2 = 45.78$ N. The difference is what turns the pulley, which behaves like an extra mass of 2 kg on the cord. With a light pulley the two would be equal, and $a$ would be 1.962 m/s².

## The Box That Turns Over

Take a box, for example a book held shut with a rubber band. Throw it up spinning about its longest axis, and it spins cleanly. The same goes for its shortest axis. Now try the third, in the middle. The box turns over in the air every time, however carefully you throw it.

![Spin components of a box about its three axes against time](../../../scripts/algorithms/dynamics_torque_free_rigid_body/dynamics_torque_free_rigid_body.png)

The figure computes this for a box of 0.5 kg and $200 \times 100 \times 30$ mm, spun at 10 rad/s with a disturbance of 1% about the other axes. In the left and right panels the disturbance stays small. In the middle the spin reverses, stays reversed for a while, and flips back, about every 1.8 s. Nothing acts on the box. Where does this come from?

### Euler's Equations

In space, the angular momentum need not point along $\boldsymbol{\omega}$. Every body has three axes at right angles to each other, its **principal axes**, about which it can spin with $\mathbf{H}$ and $\boldsymbol{\omega}$ aligned. For a box they are parallel to the edges. Along them $\mathbf{H}_G = (I_1\omega_1, I_2\omega_2, I_3\omega_3)$, so if the moments of inertia differ, the two vectors point in different directions.

These axes turn with the body. With the rule for [rotating frames](rigid_body_kinematics.md#rotating-reference-frames), $`\sum\mathbf{M}_G = (d\mathbf{H}_G/dt)_{\text{rel}} + \boldsymbol{\omega} \times \mathbf{H}_G`$, and in components

```math
\begin{aligned}
M_1 &= I_1\dot\omega_1 - (I_2 - I_3)\,\omega_2\omega_3 \\
M_2 &= I_2\dot\omega_2 - (I_3 - I_1)\,\omega_3\omega_1 \\
M_3 &= I_3\dot\omega_3 - (I_1 - I_2)\,\omega_1\omega_2
\end{aligned}
```

Let the box spin about axis 2 at $\Omega$ with small $\omega_1$ and $\omega_3$, and with no moments. The first and third equations are

```math
\dot\omega_1 = \frac{I_2 - I_3}{I_1}\,\Omega\,\omega_3,
\qquad \dot\omega_3 = \frac{I_1 - I_2}{I_3}\,\Omega\,\omega_1
```

Differentiate the first and insert the second:

```math
\ddot\omega_1 = \Omega^2\,\frac{(I_2 - I_3)(I_1 - I_2)}{I_1I_3}\,\omega_1
```

Everything hangs on the sign. If $I_2$ is the largest or the smallest of the three, the fraction is negative and $\omega_1$ oscillates: a wobble. If $I_2$ lies between the other two, it is positive and $\omega_1$ grows exponentially. For our box, with 0.454, 1.704 and 2.083 g·m², the rate is 7.08 per second. A disturbance grows by a factor of 1000 in a second. Throwing more carefully only delays the flip: with a disturbance of 0.01% the first reversal comes after 1.7 s instead of 1.1 s.

### A Picture of It

With no moments, two quantities are constant: the energy and the magnitude of $\mathbf{H}$. Seen from the box, the tip of $\mathbf{H}$ must therefore stay on a sphere, and on that sphere on a line of constant energy.

![Lines of constant energy on the sphere of angular momentum](../../../scripts/algorithms/dynamics_torque_free_rigid_body/momentum_sphere.png)

This is a map of all possible motions. Around the long and the short axis the lines form closed loops. A box that starts nearby stays nearby. At the middle axis the red lines cross, as contour lines do at a mountain pass. A start close to the pass leads all the way round to the other side of the sphere, and back.

A real body slowly loses energy as it flexes, while $\mathbf{H}$ remains. It creeps on the sphere to where the energy is lowest for the given $H$, the axis with the *largest* moment of inertia. The first American satellite, Explorer 1, was a slim cylinder made to spin about its long axis. Its whip antennas flexed, and within hours it was tumbling end over end.

### Turning a Spinning Wheel

Hold a spinning wheel by its axle and turn the axle. The vector $\mathbf{H} = I_s\omega_s$ keeps its length and changes its direction at the rate $\Omega_p$. This takes a moment

```math
M = I_s\omega_s\Omega_p
```

about the axis at right angles to both the spin and the turning. It feels as if the wheel were escaping sideways. A jet-engine rotor with $I_s = 20$ kg·m² at 1000 rad/s, in an aircraft that pitches up at 0.5 rad/s, loads its mounts with a *yawing* moment of 10 kN·m. (These are round figures for illustration.)

A shaft whose axis is not a principal axis has the same trouble at constant speed. Its $\mathbf{H}$ sweeps round with it, and the bearings must supply a moment that turns with the shaft. Balancing removes it ([Rotating Machinery](../mechanical_systems/rotating_machinery.md)).

## Related Scripts

- [Rolling and Falling Bodies](../../../scripts/plots/dynamics_rolling_and_falling/): computes the race on the slope, the bowling ball and the falling rod of this note.
- [Torque-Free Rigid Body Rotation](../../../scripts/algorithms/dynamics_torque_free_rigid_body/): integrates Euler's equations for a rigid box spinning with no applied moment and shows that rotation about the axis of intermediate moment of inertia is unstable.
- [Slider-Crank Kinematics](../../../scripts/algorithms/dynamics_slider_crank_kinematics/): solves the velocity and acceleration of a slider-crank mechanism with the rigid-body relative-motion equations and checks the results against finite differences of the exact slider position.

## Exercises

**Exercise 1.** A slender rod of 2 kg and 1.5 m turns about an axis across it, 0.25 m from its centre. Find its moment of inertia. At what distance from the axis would a point mass of 2 kg have the same one?

<details>
<summary>Answer</summary>

$I = \tfrac1{12}(2)(2.25) + 2(0.0625) = 0.375 + 0.125 = 0.5$ kg·m². The distance is $\sqrt{0.5/2} = 0.5$ m, called the radius of gyration.

</details>

**Exercise 2.** A bucket of 5 kg hangs from a rope wound round a solid drum of 10 kg. How fast does it accelerate when released, and what is the pull in the rope?

<details>
<summary>Answer</summary>

$mg - T = ma$ and $TR = \tfrac12MR^2(a/R)$, so $T = \tfrac12Ma$. Then $a = mg/(m + M/2) = 49.05/10 = 4.91$ m/s² and $T = 24.5$ N, half the weight of the bucket.

</details>

**Exercise 3.** Find the period of small swings of the clock pendulum in the example.

<details>
<summary>Answer</summary>

The centre of mass lies $(2 \times 0.5 + 1 \times 1)/3 = 0.667$ m below the pivot. For small angles $`I_O\ddot\theta = -m_{\text{tot}}gd\,\theta`$, so $\omega_n = \sqrt{3(9.81)(0.667)/1.672} = 3.43$ rad/s and the period is 1.83 s.

</details>

**Exercise 4.** A crate 2 m tall and 1 m deep stands on a lorry. At what acceleration does it tip over? What friction coefficient does it take to get that far?

<details>
<summary>Answer</summary>

When it is about to tip, the bed pushes at the rear lower edge. The crate does not turn, so the moments about its centre balance: the normal force $mg$ with the arm 0.5 m against the friction $ma$ with the arm 1 m. This gives $a = g/2 = 4.91$ m/s².

The friction is then $0.5mg$. With $\mu_s < 0.5$ the crate slides first.

</details>

**Exercise 5.** A ball is hit horizontally, like a billiard ball by the cue, at the height $h$ above its centre. For which $h$ does it roll at once, without sliding?

<details>
<summary>Answer</summary>

The blow gives the impulse $J$, so $v = J/m$ and $\omega = Jh/I_G$. Rolling requires $v = \omega R$, or $h = I_G/(mR) = \tfrac25R$. Hit lower, the ball slides and friction speeds up its spin. Hit higher, it spins too fast, and friction drives it *forwards*.

</details>

## References

- R. C. Hibbeler, *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
- J. L. Meriam, L. G. Kraige and J. N. Bolton, *Engineering Mechanics: Dynamics*, 9th ed., Wiley, 2018.
- F. P. Beer, E. R. Johnston, P. J. Cornwell and B. P. Self, *Vector Mechanics for Engineers: Dynamics*, 12th ed., McGraw-Hill, 2019.
- D. T. Greenwood, *Principles of Dynamics*, 2nd ed., Prentice Hall, 1988.
- L. D. Landau and E. M. Lifshitz, *Mechanics*, 3rd ed., Butterworth-Heinemann, 1976.
