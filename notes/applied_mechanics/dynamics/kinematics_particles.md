# Kinematics of Particles

A child runs into the road. A car at 50 km/h stops just in time. Beside it, at the same moment, another driver with the same reactions and the same brakes was doing 60 km/h. Where the first car stands still, how fast is the second one going?

Most people guess about ten kilometres per hour. The answer is 41.

![Speed against distance for cars that brake from 50 and 60 km/h](../../../scripts/plots/dynamics_path_coordinates/stopping_distance.png)

No force has to be mentioned to find this. It is a matter of how position, speed and acceleration depend on each other, and that is the subject of **kinematics**. This note works it out first along a line and then along curves, where an acceleration appears even at constant speed. What causes the accelerations is left to [Kinetics of Particles](kinetics_particles.md).

A body counts as a **particle** when its size and rotation do not matter for the question. A car is one on a journey across the country, and is none when it rolls over.

## Along a Line

Let $s$ be the position on the line. The velocity is $v = ds/dt$ and the acceleration $a = dv/dt$. If $a$ is constant, integrating once and twice gives

$$
v = v_0 + at,
\qquad s = s_0 + v_0t + \tfrac{1}{2}at^2
$$

The braking question does not ask for a time, though. It asks for the speed at a *place*. So remove the time. By the chain rule

```math
a = \frac{dv}{dt} = \frac{dv}{ds}\frac{ds}{dt} = v\,\frac{dv}{ds}
\qquad \text{or} \qquad a\,ds = v\,dv
```

For constant $a$ this integrates to

$$
v^2 = v_0^2 + 2a(s - s_0)
$$

Speed enters as its square, and that is the whole story of the two cars. Suppose both drivers take one second to react and then brake with 8 m/s², which is good for a dry road.

|  | 50 km/h = 13.89 m/s | 60 km/h = 16.67 m/s |
| --- | --: | --: |
| covered while reacting | 13.89 m | 16.67 m |
| covered while braking, $v_0^2/(2 \times 8)$ | 12.06 m | 17.36 m |
| total | 25.95 m | 34.03 m |

When the slower car has stopped, the faster one has braked for only $25.95 - 16.67 = 9.28$ m. Its speed is $\sqrt{16.67^2 - 2(8)(9.28)} = 11.4$ m/s, or 41 km/h. In the figure both curves are steep at the end: a braking car sheds most of its speed in the last few metres.

### When the Acceleration Varies

The formulas above hold for constant $a$ and for nothing else. Otherwise one goes back to the definitions and picks the form in which the variables separate:

| Given | Separate | Typical case |
| --- | --- | --- |
| $a(t)$ | $`dv = a\,dt`$ | a motor with a programmed ramp |
| $a(v)$ | $dt = dv/a$ or $`ds = v\,dv/a`$ | drag |
| $a(s)$ | $`v\,dv = a\,ds`$ | a spring, or gravity far from the Earth |

**Example.** A boat glides with its engine off, and the water slows it with $a = -kv$, $k = 0.5$ per second. It starts at 4 m/s. In time, $`dv/v = -k\,dt`$ gives $v = 4e^{-0.5t}$: after 2 s the boat does 1.47 m/s, and strictly speaking it never stops. In space, $`dv = -k\,ds`$ gives $v = 4 - 0.5s$. The speed falls in a straight line and reaches zero after 8 m. Never stopping, and yet getting nowhere beyond 8 m, are both true.

## Along a Curve

In space the position is a vector $\mathbf{r}(t)$, and

$$
\mathbf{v} = \frac{d\mathbf{r}}{dt},
\qquad \mathbf{a} = \frac{d\mathbf{v}}{dt}
$$

The velocity points along the path. The acceleration in general does not, because a vector can change in two ways, in length and in direction.

With fixed axes $x$, $y$, $z$ each component is a line problem of its own. The classical case is a **projectile**, thrown with $v_0$ at an angle $\theta_0$ and left to gravity:

```math
x = v_0\cos\theta_0\,t,
\qquad y = v_0\sin\theta_0\,t - \tfrac{1}{2}gt^2
```

Setting $y = 0$ gives the time of flight, and from it the range on level ground,

$$
t_f = \frac{2v_0\sin\theta_0}{g},
\qquad R = \frac{v_0^2\sin2\theta_0}{g},
\qquad H = \frac{v_0^2\sin^2\theta_0}{2g}
$$

where $H$ is the greatest height. The range is largest at $45^\circ$. A ball thrown at 40 m/s would then fly 163 m. In real air a baseball manages about 97 m and prefers $41^\circ$. [Kinetics of Particles](kinetics_particles.md#a-ball-in-real-air) puts the air back in.

### Along and Across the Path

Often the path is known beforehand: a road, a rail, a roller coaster. Then it is natural to measure along it. Let $\mathbf{e}_t$ be the unit vector in the direction of motion and $\mathbf{e}_n$ the one at right angles to it, on the side towards which the path bends. The velocity is simply $`\mathbf{v} = v\,\mathbf{e}_t`$.

To differentiate this we need to know how fast $\mathbf{e}_t$ turns. Close to any point the path looks like a circle, whose radius $\rho$ is the **radius of curvature**. Moving by $ds$ turns the direction by the angle $ds/\rho$, so per unit time it turns by $v/\rho$, towards $\mathbf{e}_n$. The product rule gives

```math
\mathbf{a} = \dot{v}\,\mathbf{e}_t + \frac{v^2}{\rho}\,\mathbf{e}_n
```

The first part changes the speed and the second the direction. A car at a steady 80 km/h in a bend of 300 m radius does accelerate, by $22.2^2/300 = 1.65$ m/s² towards the inside of the bend.

![A thrown ball with its velocity and acceleration components, and a bead on a rotating rod](../../../scripts/plots/dynamics_path_coordinates/dynamics_path_coordinates.png)

The left panel shows a ball thrown at 30 m/s and $50^\circ$. Its acceleration is $g$ downward everywhere, but look at how it splits. On the way up, part of it (orange) points backwards and slows the ball. At the top that part has vanished, and all of $g$ (green) goes into bending the path. On the way down the orange part points forwards. The dotted circle is the one that fits the path at the first marked point, with $\rho = v^2/a_n = 26.0^2/7.27 = 93$ m.

If the path is given as a curve $y(x)$, its radius of curvature follows from

```math
\rho = \frac{\left[1 + (dy/dx)^2\right]^{3/2}}{\left\lvert d^2y/dx^2\right\rvert}
```

### Why Roads Do Not Turn into Circles at Once

Lay out a bend with a ruler and a compass, a straight line followed by a circle. The road is smooth and has no kink. Nevertheless passengers would lurch, and railway passengers would fall over.

![Two layouts of a bend, and the normal acceleration along them at 80 km/h](../../../scripts/plots/dynamics_path_coordinates/road_curve.png)

The left panel shows that there is little to see on the map. The right panel shows $v^2/\rho$. Along the straight $\rho$ is infinite and the acceleration zero; where the circle begins it jumps to 1.65 m/s² (red). A driver would have to turn the wheel in no time. So roads and railways insert a transition in which the curvature $1/\rho$ grows in proportion to the distance, a **clothoid** (blue). Over 70 m the acceleration then builds up in $70/22.2 = 3.15$ s, at a rate of 0.52 m/s³. Comfort depends on this rate, which is called **jerk**, as much as on the acceleration.

## Polar and Cylindrical Coordinates

A radar measures the distance $r$ to an aircraft and the angle $\theta$ of its antenna. A robot arm turns and extends. For such motions take $`\mathbf{e}_r`$ along the radius and $`\mathbf{e}_\theta`$ at right angles to it. As the radius turns with $\dot\theta$, so do both unit vectors:

```math
\dot{\mathbf{e}}_r = \dot\theta\,\mathbf{e}_\theta,
\qquad \dot{\mathbf{e}}_\theta = -\dot\theta\,\mathbf{e}_r
```

Differentiate $`\mathbf{r} = r\,\mathbf{e}_r`$ once,

```math
\mathbf{v} = \dot{r}\,\mathbf{e}_r + r\dot\theta\,\mathbf{e}_\theta
```

and again. The first term gives $`\ddot{r}\,\mathbf{e}_r + \dot{r}\dot\theta\,\mathbf{e}_\theta`$, the second $`(\dot{r}\dot\theta + r\ddot\theta)\,\mathbf{e}_\theta - r\dot\theta^2\,\mathbf{e}_r`$. Together

```math
\mathbf{a} = (\ddot{r} - r\dot\theta^2)\,\mathbf{e}_r + (r\ddot\theta + 2\dot{r}\dot\theta)\,\mathbf{e}_\theta
```

The derivation shows where the 2 in the **Coriolis** term $2\dot{r}\dot\theta$ comes from. One half arises because the outward velocity is turned round, the other because the point moves out to where the arm is faster. For motion off the plane, cylindrical coordinates add $\ddot{z}$ in the third direction.

**Example.** An arm turns at a constant 2 rad/s. A collar on it is 0.6 m from the axis and slides out at a constant 0.5 m/s. Then $a_r = 0 - 0.6(2^2) = -2.4$ m/s² and $a_\theta = 2(0.5)(2) = 2.0$ m/s², together 3.12 m/s². Neither its sliding speed nor the speed of the arm changes. Yet the arm must push the collar sideways.

In the right panel of the figure above a bead slides freely on a rod that turns at 3 rad/s. With no friction, nothing can push it along the rod, so $a_r = \ddot{r} - r\dot\theta^2$ must be zero. That makes $\ddot{r} = 9r$, and starting from rest at $r_0 = 0.1$ m, $r = r_0\cosh3t$. The red arrows, the total acceleration, are at right angles to the rod everywhere. The bead flies outwards although nothing pushes it outwards and its radial acceleration is zero. Take care here: $\ddot{r}$ is large, but $\ddot{r}$ by itself is not the radial acceleration.

## Motion Seen from Something That Moves

Two particles $A$ and $B$ are seen from the ground. An observer who travels with $A$, without turning, sees $B$ at $`\mathbf{r}_{B/A} = \mathbf{r}_B - \mathbf{r}_A`$. Differentiating,

$$
\mathbf{v}_B = \mathbf{v}_A + \mathbf{v}_{B/A},
\qquad \mathbf{a}_B = \mathbf{a}_A + \mathbf{a}_{B/A}
$$

**Example.** A river 100 m wide flows at 3 m/s. A boat that makes 5 m/s through the water points straight across. The current has no component across the river, so it takes $100/5 = 20$ s, and lands 60 m downstream. To arrive opposite, the boat has to aim upstream by $\theta$ with $5\sin\theta = 3$, or $36.9^\circ$. What remains across is $5\cos\theta = 4$ m/s, and the trip takes 25 s. If the current were faster than the boat, no heading would do.

The simple addition of accelerations fails when the observer *turns*. Then new terms appear, close relatives of $r\dot\theta^2$ and $2\dot{r}\dot\theta$; see [Rotating Reference Frames](rigid_body_kinematics.md#rotating-reference-frames).

## Which Coordinates?

The physics does not care, but the amount of algebra does. Fixed directions suit forces that are fixed in space, such as gravity on a projectile. Tangent and normal suit a known path. Polar coordinates suit a centre: an axle, an antenna, a planet. If a problem fills a page with sines, it is usually worth starting again with another choice.

## Related Scripts

- [Path, Polar and Rotating-Frame Coordinates](../../../scripts/plots/dynamics_path_coordinates/): computes the braking cars, the road bend, the thrown ball and the bead of this note, and a puck seen from a turntable.
- [Projectile with Quadratic Drag](../../../scripts/algorithms/dynamics_projectile_drag/): integrates Newton's second law for a projectile with quadratic air drag and compares it with the drag-free parabola.
- [Charged Particle Dynamics in a Magnetic Field](../../../scripts/simulations/charged_particle_dynamics_in_a_magnetic_field_using_runge_kutta_methods/): integrates the motion of a charged particle in a uniform magnetic field with the classical fourth-order Runge–Kutta (RK4) method and animates the resulting helical trajectory in 3D.
- [Curves and Orbits](../../../scripts/plots/dynamics_curves_and_orbits/): applies Newton's second law to two motions on curved paths: a car in a banked bend and a body launched horizontally from an altitude of 400 km.

## Exercises

**Exercise 1.** On a wet road the two cars at the beginning can only brake with 4 m/s². How far does the car at 50 km/h go before it stops, and how fast is the other one there?

<details>
<summary>Answer</summary>

$13.89 + 13.89^2/8 = 38.0$ m. The faster car has then braked for $38.0 - 16.67 = 21.3$ m, and $v = \sqrt{277.8 - 8(21.3)} = 10.3$ m/s, or 37 km/h.

</details>

**Exercise 2.** A stone is thrown horizontally at 15 m/s from a cliff 45 m high. Where, when and at what speed does it land?

<details>
<summary>Answer</summary>

$t = \sqrt{2(45)/9.81} = 3.03$ s and $x = 15(3.03) = 45.4$ m. The vertical speed is $9.81(3.03) = 29.7$ m/s, so $v = \sqrt{15^2 + 29.7^2} = 33.3$ m/s, directed $63.2^\circ$ below the horizontal.

</details>

**Exercise 3.** Show that launch angles of $\theta_0$ and $90^\circ - \theta_0$ give the same range. Compare range and height for 50 m/s at $30^\circ$ and $60^\circ$.

<details>
<summary>Answer</summary>

$\sin(180^\circ - 2\theta_0) = \sin2\theta_0$. For both angles $R = 2500(0.866)/9.81 = 220.7$ m. The heights are $25^2/19.62 = 31.9$ m and $43.3^2/19.62 = 95.6$ m.

</details>

**Exercise 4.** A car drives through a dip with the shape $y = x^2/200$ (in metres). At the lowest point it does 20 m/s and gains 2 m/s every second. Find its acceleration.

<details>
<summary>Answer</summary>

At $x = 0$ the slope is zero and $d^2y/dx^2 = 0.01$ m⁻¹, so $\rho = 100$ m and $a_n = 400/100 = 4$ m/s², upwards. With $a_t = 2$ m/s² the total is $\sqrt{4^2 + 2^2} = 4.47$ m/s².

</details>

**Exercise 5.** An aircraft flies level at a height of 1000 m and 200 m/s straight over a radar station. What are $\dot\theta$, $\dot{r}$ and $\ddot{r}$ at the moment it is overhead? Why is $\ddot{r}$ not zero, although the aircraft does not accelerate?

<details>
<summary>Answer</summary>

Overhead, the velocity is at right angles to the radius, so $\dot{r} = 0$ and $\dot\theta = 200/1000 = 0.2$ rad/s. The acceleration is zero, so $\ddot{r} = r\dot\theta^2 = 1000(0.04) = 40$ m/s².

The distance has a minimum there: it was falling and is about to rise. The value $\ddot{r}$ describes the length of a turning line, not the acceleration of the aircraft.

</details>

## References

- R. C. Hibbeler, *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
- J. L. Meriam, L. G. Kraige and J. N. Bolton, *Engineering Mechanics: Dynamics*, 9th ed., Wiley, 2018.
- F. P. Beer, E. R. Johnston, P. J. Cornwell and B. P. Self, *Vector Mechanics for Engineers: Dynamics*, 12th ed., McGraw-Hill, 2019.
- J. H. Ginsberg, *Engineering Dynamics*, Cambridge University Press, 2008.
