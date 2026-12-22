# Work and Energy Methods

A toy car rolls down a ramp and through a vertical loop. From what height must it be released so that it does not fall off at the top?

One could write $\mathbf{F} = m\mathbf{a}$ for every point of the ramp and the loop. The push of the track changes all the time, and so does the direction of motion, and the solution would be a lengthy integration. Yet the speed at the top can be found in one line. It depends only on how far the top lies below the starting point. This note explains why, how far the shortcut carries, and what it leaves out.

## From Force to Energy

Take Newton's law along the path, $F_t = m\dot{v}$, and use $`\dot{v} = v\,dv/ds`$ from [kinematics](kinematics_particles.md#along-a-line). Then

```math
F_t\,ds = mv\,dv \quad \implies \quad \int_1^2F_t\,ds = \tfrac12mv_2^2 - \tfrac12mv_1^2
```

The integral on the left is the **work** $`U_{1\to2} = \int\mathbf{F}\cdot d\mathbf{r}`$ of the forces, and $T = \tfrac12mv^2$ is the **kinetic energy**. In words: the work done on a body is the change of its kinetic energy,

$$
T_1 + U_{1\to2} = T_2
$$

Nothing new has been assumed. It is Newton's law, integrated once and for all. We gain two things. Time and acceleration have disappeared. And forces at right angles to the motion do no work, so they never enter. The push of the track, the most troublesome force in the loop, is one of them.

Some forces do work that can be written down once for every path:

| Force | Work from 1 to 2 |
| --- | --- |
| weight | $-mg(y_2 - y_1)$, with $y$ upwards |
| spring, stretched by $\delta$ | $-\tfrac12k(\delta_2^2 - \delta_1^2)$ |
| kinetic friction | $-\mu_kN$ times the distance slid |
| couple $M$ on a turning body | $`\int M\,d\theta`$ |

**Example.** A block of 3 kg slides over the floor at 6 m/s with $\mu_k = 0.25$. It stops when friction has used up its energy, $\tfrac12mv^2 = \mu_kmgs$, after $s = 36/(2 \times 0.25 \times 9.81) = 7.34$ m. The mass drops out. Note also the square: at twice the speed it would slide four times as far.

## Potential Energy

The work of the weight depends only on the two heights and not on the path between them. The same is true of a spring and of gravity in space. Such forces are called **conservative**. Their work can be charged in advance, as the decrease of a **potential energy** $V$:

$$
V = mgy,
\qquad V = \tfrac12k\delta^2,
\qquad V = -\frac{GMm}{r}
$$

Friction is different. Push a box across the room and back, and you have done work both ways. If the work of all such other forces is $U^{nc}$,

$$
T_1 + V_1 + U^{nc}_{1\to2} = T_2 + V_2
$$

and if there are none, the sum $T + V$ keeps its value. A force must be counted either in $V$ or in $U$, never in both.

## The Loop

Now the toy car, small and with light wheels, so that it slides practically without friction. Release it at height $h$ above the bottom of a loop of radius $R$. At the angle $\varphi$ from the bottom it has risen by $R(1 - \cos\varphi)$, so

$$
\tfrac12mv^2 = mg\left[h - R(1 - \cos\varphi)\right]
$$

Energy cannot tell whether the car stays on the track, because the push $N$ of the track does no work. For $N$ we need Newton's law, once, in the direction of the centre: $N - mg\cos\varphi = mv^2/R$. With $v^2$ from above,

$$
\frac{N}{mg} = \frac{2h}{R} - 2 + 3\cos\varphi
$$

![Paths of a body released at different heights, and the push of the track around the loop](../../../scripts/plots/dynamics_rolling_and_falling/loop.png)

At the top $\cos\varphi = -1$, and $N \ge 0$ requires

$$
h \ge \tfrac52R
$$

Releasing at the height of the top, $h = 2R$, is not enough. The body must still have speed when it gets there. The dashed paths in the left panel show what happens otherwise. From $2.2R$ the track lets go at $143^\circ$, before the top, and the body flies on along a parabola and hits the other side. The right panel shows the push falling to zero there. A formula that is allowed to run on would predict a negative push, but a track cannot pull. (Below $h = R$ nothing dramatic happens: the body swings back.)

Look also at the left end of the curves. Released from the safe limit, the body presses on the track with six times its weight at the bottom. This is too much for people. Loops on roller coasters are therefore not circles. They are tight at the top and wide at the bottom, where the speed is high.

## Bodies That Turn

A real wheel has more energy than $\tfrac12mv^2$, since it also spins. Write the velocity of each piece of a rigid body as that of the centre of mass $G$ plus that of the rotation about $G$. On squaring and adding up, the mixed term vanishes, because $G$ is the average position of the mass. In a plane

$$
T = \tfrac12mv_G^2 + \tfrac12I_G\omega^2
$$

with the moment of inertia $I_G$ ([Rigid Body Kinetics](rigid_body_kinetics.md#resistance-to-turning)). For a body that turns about a fixed axis $O$ the two terms combine to $\tfrac12I_O\omega^2$.

**Example.** A solid cylinder rolls 4 m down a slope of $30^\circ$, a drop of 2 m. As it rolls, $\omega = v/R$, and $I_G = \tfrac12mR^2$ makes the energy of rotation half of the other part:

$$
mgh = \tfrac12mv^2 + \tfrac14mv^2 = \tfrac34mv^2 \quad \implies \quad
v = \sqrt{\tfrac43gh} = 5.11\ \text{m/s}
$$

A block without friction would reach $\sqrt{2gh} = 6.26$ m/s. There *is* friction under the cylinder, or it would not turn. But it does no work, since the point of contact is at rest at the moment when the force acts on it. It only shifts energy from one form to the other.

The same argument disposes of most forces inside a machine. Pins without friction, rigid links and ropes that do not stretch take from one part what they give to the other. For a whole mechanism one adds up the kinetic energies, and only weights, springs, motors and rubbing surfaces do work.

**Example.** A rod of 2 kg and 0.8 m hangs from a rusty pivot that resists with 0.5 N·m. It is released when horizontal. Down to the vertical, gravity does $2(9.81)(0.4) = 7.85$ J and the pivot takes $0.5 \times \pi/2 = 0.79$ J. With $I_O = \tfrac13mL^2 = 0.427$ kg·m² the rod arrives with $\omega = \sqrt{2(7.06)/0.427} = 5.75$ rad/s, instead of 6.07 rad/s without rust.

## Power

How fast work is done is the **power**

$$
P = \frac{dU}{dt} = \mathbf{F}\cdot\mathbf{v},
\qquad P = M\omega \text{ for a couple}
$$

A car of 1500 kg climbs a 5% grade at 90 km/h, against 600 N of air and rolling resistance. The weight contributes $0.05mg = 736$ N along the road. The wheels must supply $1336 \times 25 = 33.4$ kW. On the level 15 kW would do.

At a given power, the force falls off as one over the speed. An engine of 33.4 kW can push with 1336 N at 90 km/h and with 2672 N at 45 km/h. This is why steep hills are climbed slowly. (In practice the tyres and the gears limit the force at low speed, or it would have to be infinite at the start.)

A machine delivers less than it takes in. Its **efficiency** is $\eta = P_{\text{out}}/P_{\text{in}}$, and for machines in a row the efficiencies multiply: a motor of 90% on a gearbox of 95% on a pump of 75% leaves 64%.

## Where Does It Go?

Friction and drag make mechanical energy disappear, and an account of it can still be kept. Below is the baseball of [Kinetics of Particles](kinetics_particles.md#a-ball-in-real-air), thrown at 40 m/s and $45^\circ$. The computation adds up the work done against the air step by step.

![Kinetic energy, potential energy and the work done against the air during the flight of a ball](../../../scripts/algorithms/dynamics_projectile_drag/energy_budget.png)

The ball starts with 116 J. At the highest point it still moves, so the kinetic energy never reaches zero. When it lands, 68.4 J have gone into the air, first as eddies and finally as heat. The red line only ever rises, steeply at the start, where the ball is fast. The dashed sum stays level to within $2\times10^{-7}$ J.

## Energy as a Watchdog

That last observation is useful beyond baseball. A computer that integrates equations of motion makes an error in every step, and the exact solution is usually unknown. But the energy balance *is* known, and it must close.

![Energy error of three integration schemes for a pendulum over 60 seconds](../../../scripts/algorithms/dynamics_double_pendulum_lagrange/integrator_energy.png)

The figure shows a frictionless pendulum of 1 m, released at $90^\circ$ and computed in three ways with the same step of 0.05 s. Euler's method, the most obvious one, produces energy out of nothing: after a minute the pendulum has 15 times what it started with and whirls round and round. The fourth-order Runge–Kutta method is accurate to $1.4\times10^{-4}$, but its error grows steadily, and in this case the energy falls. The leapfrog method has the larger error for now, 0.5%, but it comes back to zero in every swing and does not grow. Schemes of this kind are called **symplectic**, and they are the choice for planets and molecules, which have to be followed over millions of steps (Hairer, Lubich and Wanner, 2006).

Closing the balance is necessary and not sufficient. A calculation can keep its energy and still get the time wrong, as [Mechanical Vibrations](vibrations.md#a-word-about-time-steps) shows.

## What Energy Cannot Tell

The energy balance is one equation with one number in it. It gives a speed at a place. It does not give the time it takes, the direction of motion, or forces that do no work, such as the push of the track. For the time there is a sister method that integrates Newton's law over time instead of distance, [Impulse and Momentum](impulse_momentum.md). And in a collision, mechanical energy is lost to an extent that no formula of this note predicts.

## Related Scripts

- [Rolling and Falling Bodies](../../../scripts/plots/dynamics_rolling_and_falling/): computes the loop of this note, rolling and slipping bodies, and a rod that swings down.
- [Projectile with Quadratic Drag](../../../scripts/algorithms/dynamics_projectile_drag/): integrates Newton's second law for a projectile with quadratic air drag and compares it with the drag-free parabola.
- [Double Pendulum from Lagrange's Equations](../../../scripts/algorithms/dynamics_double_pendulum_lagrange/): integrates the equations of a double pendulum with an energy check, and compares the energy errors of three schemes for a simple pendulum.

## Exercises

**Exercise 1.** A ball of 0.2 kg lies on a vertical spring of 500 N/m, compressed by 0.1 m. How high does it rise above its release point?

<details>
<summary>Answer</summary>

$\tfrac12k\delta^2 = 2.5$ J becomes $mgh$, so $h = 2.5/1.962 = 1.27$ m.

</details>

**Exercise 2.** The toy car is replaced by a small solid ball that rolls without slipping. From what height must it start to get round the loop?

<details>
<summary>Answer</summary>

The ball spins too: $T = \tfrac12mv^2(1 + \tfrac25) = 0.7mv^2$. At the top $v^2 = gR$ is needed, so $mgh = 2mgR + 0.7mgR$ and $h = 2.7R$. Some of the drop has gone into spin that is of no help at the top.

</details>

**Exercise 3.** A pump lifts 50 litres of water per second by 30 m with an efficiency of 70%. What power does it take?

<details>
<summary>Answer</summary>

$P_{\text{out}} = 50(9.81)(30) = 14.7$ kW, so $P_{\text{in}} = 14.7/0.7 = 21.0$ kW.

</details>

**Exercise 4.** A flywheel, a solid disk of 50 kg and 0.4 m radius, spins at 3000 revolutions per minute. A brake applies 20 N·m. How many turns does it make before it stops? How long does this take?

<details>
<summary>Answer</summary>

$I = \tfrac12(50)(0.16) = 4$ kg·m², $\omega = 314.2$ rad/s and $T = 197.4$ kJ. The angle is $`197\,400/20 = 9870`$ rad, or 1571 turns.

The energy does not give the time. The equation $I\dot\omega = -M$ does: $t = 4(314.2)/20 = 62.8$ s.

</details>

**Exercise 5.** With what speed must a body leave the surface of the Earth to get away for good, if there were no air? Use $GM = 3.986\times10^{14}$ m³/s² and $R = 6371$ km.

<details>
<summary>Answer</summary>

It must arrive far away, where $V = 0$, with nothing to spare: $\tfrac12v^2 - GM/R = 0$. So $`v = \sqrt{2GM/R} = 11\,190`$ m/s, whatever the direction, as long as the path does not run through the Earth.

</details>

## References

- R. C. Hibbeler, *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
- J. L. Meriam, L. G. Kraige and J. N. Bolton, *Engineering Mechanics: Dynamics*, 9th ed., Wiley, 2018.
- F. P. Beer, E. R. Johnston, P. J. Cornwell and B. P. Self, *Vector Mechanics for Engineers: Dynamics*, 12th ed., McGraw-Hill, 2019.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*, 2nd ed., Springer, 2006.
