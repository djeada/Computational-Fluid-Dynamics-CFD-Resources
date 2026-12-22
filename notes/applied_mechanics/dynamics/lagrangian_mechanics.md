# Lagrangian Mechanics

A bead sits at the bottom of a circular wire hoop. Someone begins to spin the hoop about its vertical diameter, slowly at first. The bead stays where it is. The hoop turns faster, still nothing. Then, at a certain speed, the bead leaves the bottom and climbs up the wire, to the left or to the right.

To find that speed with Newton's law one would draw the bead in space, split the push of the wire into two components, neither of them known, and get rid of them again by combining equations. All that work goes into forces nobody asked about. Lagrange (1788) found a way never to introduce them. One writes down two energies, and differentiation does the rest.

## Coordinates That Fit

The position of the bead takes three numbers in space. But it cannot leave the wire, and the wire turns in a known way. One number is enough, the angle $\theta$ from the bottom.

In general, a **generalized coordinate** $q_j$ is any quantity that helps to fix the configuration: an angle, a length, a combination of both. One needs as many as the system has **degrees of freedom**, which is the number of independent ways in which it can move. A crane trolley with a swinging load has two, the position of the trolley and the angle of the rope. A crank with a piston has only one, however many parts it contains.

## Where the Equations Come From

The first step is known from statics. In the principle of [virtual work](../statics/virtual_work.md), one imagines a small movement $\delta\mathbf{r}_i$ that the constraints permit. A smooth wire pushes at right angles to it, and a rigid rod pulls equally at both ends. In total such forces do no work. For a body in motion, move $m\mathbf{a}$ to the side of the forces (d'Alembert's idea) and say the same:

$$
\sum_i\left(\mathbf{F}_i - m_i\ddot{\mathbf{r}}_i\right)\cdot\delta\mathbf{r}_i = 0
$$

where only the forces $\mathbf{F}_i$ remain that do work, such as weights, springs and motors. The unwanted forces have gone already.

The second step is to express this by the coordinates. If only $q_j$ is changed, $`\delta\mathbf{r}_i = (\partial\mathbf{r}_i/\partial q_j)\,\delta q_j`$. The forces give the **generalized force** $`Q_j = \sum_i\mathbf{F}_i\cdot\partial\mathbf{r}_i/\partial q_j`$. In practice one finds it from the work: $`Q_j\,\delta q_j`$ is what the forces do when $q_j$ grows a little. It is a force if $q_j$ is a length and a moment if $q_j$ is an angle.

For the inertia term use the product rule backwards:

$$
\ddot{\mathbf{r}}_i\cdot
\frac{\partial\mathbf{r}_i}{\partial q_j} = \frac{d}{dt}\left(\dot{\mathbf{r}}_i\cdot
\frac{\partial\mathbf{r}_i}{\partial q_j}\right) - \dot{\mathbf{r}}_i\cdot \frac{d}{dt}
\frac{\partial\mathbf{r}_i}{\partial q_j}
$$

Two small facts make this useful. The velocity is $`\dot{\mathbf{r}}_i = \sum_j(\partial\mathbf{r}_i/\partial q_j)\,\dot{q}_j`$, plus a term without $\dot{q}_j$ if the constraint itself moves. So $\partial\mathbf{r}_i/\partial q_j$ equals $\partial\dot{\mathbf{r}}_i/\partial\dot{q}_j$. And the order of differentiation can be exchanged, so $\frac{d}{dt}(\partial\mathbf{r}_i/\partial q_j) = \partial\dot{\mathbf{r}}_i/\partial q_j$. Both terms on the right then are derivatives of $\tfrac12\dot{\mathbf{r}}_i\cdot\dot{\mathbf{r}}_i$. Multiply by the masses, add up, and the kinetic energy $T$ appears:

$$
\frac{d}{dt}\left(\frac{\partial T}{\partial\dot{q}_j}\right) -
\frac{\partial T}{\partial q_j} = Q_j
$$

Forces with a potential energy $V$ contribute $-\partial V/\partial q_j$ to $Q_j$. Take them to the left and define the **Lagrangian** $L = T - V$. As $V$ does not depend on the velocities,

$$
\frac{d}{dt}\left(\frac{\partial L}{\partial\dot{q}_j}\right) -
\frac{\partial L}{\partial q_j} = Q_j
$$

where $Q_j$ now stands for what is left, motors and friction for instance. Linear dampers can be included through $`D = \tfrac12\sum c\,\dot\delta^2`$, with $\dot\delta$ the speed at which each damper is stretched; they add $\partial D/\partial\dot{q}_j$ on the left.

There is one equation for each degree of freedom, and it is scalar. It is still Newton's law, for any coordinates we care to choose.

**A first try.** For a mass on a spring $L = \tfrac12m\dot{x}^2 - \tfrac12kx^2$. Then $\partial L/\partial\dot{x} = m\dot{x}$ and $\partial L/\partial x = -kx$, and the equation is $m\ddot{x} + kx = Q$. Good.

## The Bead on the Hoop

The bead of mass $m$ moves along the hoop of radius $R$ with $R\dot\theta$, and with the hoop round the axis with $\Omega R\sin\theta$. These are at right angles, so

$$
L = \tfrac12mR^2\left(\dot\theta^2 + \Omega^2\sin^2\theta\right) + mgR\cos\theta
$$

Differentiate, and divide by $mR^2$:

$$
\ddot\theta = \sin\theta\left(\Omega^2\cos\theta - \frac gR\right)
$$

The bead can rest where the right side vanishes. That is at the bottom, $\theta = 0$, or (if the bracket can be zero at all) at

$$
\cos\theta_0 = \frac g{R\Omega^2}
\qquad \text{for} \quad \Omega > \sqrt{\frac gR}
$$

![Effective potential of the bead at three speeds, and its rest angle against the speed of the hoop](../../../scripts/algorithms/dynamics_double_pendulum_lagrange/hoop.png)

For $R = 0.2$ m the critical speed is $\sqrt{9.81/0.2} = 7.00$ rad/s. The left panel shows why the bead leaves. The terms of $L$ without $\dot\theta$ act like a potential energy, $-mgR\cos\theta - \tfrac12mR^2\Omega^2\sin^2\theta$. While the hoop is slow, this has a valley at the bottom. At 7 rad/s the valley has become flat, and beyond, the bottom is a hill between two new valleys. The slightest disturbance decides which one the bead rolls into. At 10 rad/s it settles at $60.6^\circ$. In the right panel the rest position forks, like that of the pushed strut in [Virtual Work](../statics/virtual_work.md).

The mass has dropped out, and the push of the wire was never mentioned.

One warning. The sum $T + V$ is *not* constant here. The motor that keeps the hoop turning does work on the bead. The kinetic energy with $\Omega$ in it is not part of a closed account.

## The Crane

A trolley of mass $M$ runs along the beam of a crane. A load $m$ hangs from it on a rope of length $l$. With the position $x$ of the trolley and the angle $\theta$ of the rope, the load is at $(x + l\sin\theta, -l\cos\theta)$. Its velocity is $(\dot{x} + l\dot\theta\cos\theta, l\dot\theta\sin\theta)$. Square it and add the trolley:

```math
T = \tfrac12(M + m)\dot{x}^2 + ml\,\dot{x}\dot\theta\cos\theta +
\tfrac12ml^2\dot\theta^2,
\qquad V = -mgl\cos\theta
```

The middle term couples the two motions, and it is easily forgotten. Always start from the position, differentiate, and then square. A force $F$ of the motor does the work $`F\,\delta x`$, so $Q_x = F$ and $Q_\theta = 0$. The two equations are

```math
\begin{aligned}
(M + m)\ddot{x} + ml\left(\ddot\theta\cos\theta - \dot\theta^2\sin\theta\right) &= F \\
ml\,\ddot{x}\cos\theta + ml^2\ddot\theta + mgl\sin\theta &= 0
\end{aligned}
```

The pull of the rope does not appear.

### What Stays Constant

Suppose the motor is off, $F = 0$. The coordinate $x$ does not occur in $L$, only $\dot{x}$ does. (It does not matter where along the beam the crane stands.) Then the first equation says that

```math
\frac{\partial L}{\partial\dot{x}} = (M + m)\dot{x} + ml\,\dot\theta\cos\theta
```

is constant. This is the horizontal momentum. It is always so: a coordinate missing from $L$ brings a conserved quantity with it. If an angle is missing, it is angular momentum. If the time is missing, it is an energy.

### Small Swings

Loads should swing little, and for small angles much can be simplified. Near a position of rest, keep in $T$ and $V$ only what is quadratic in the small quantities:

$$
T \approx \tfrac12\dot{\mathbf{q}}^T\mathbf{M}\dot{\mathbf{q}},
\qquad V \approx V_0 + \tfrac12\mathbf{q}^T\mathbf{K}\mathbf{q}
$$

The equations of motion are then $\mathbf{M}\ddot{\mathbf{q}} + \mathbf{K}\mathbf{q} = \mathbf{0}$, the [vibration problem](vibrations.md#two-masses-and-more) with several masses. If every small displacement raises $V$, the position is stable. For the crane $\cos\theta \approx 1 - \theta^2/2$ gives

```math
\mathbf{M} = \begin{bmatrix} M + m & ml \\ ml & ml^2 \end{bmatrix},
\qquad
\mathbf{K} = \begin{bmatrix} 0 & 0 \\ 0 & mgl \end{bmatrix}
```

One natural frequency is zero: the crane can roll away as a whole. The other is

```math
\omega = \sqrt{\frac gl\,\frac{M + m}M}
```

**Example.** A container of 20 t hangs 10 m below a trolley of 5 t. With the trolley braked, it swings with $\sqrt{g/l} = 0.990$ rad/s, once in 6.3 s. If the trolley can roll freely, the frequency is $\sqrt5$ times higher, 2.215 rad/s, and the period 2.8 s. Why so much? With the total momentum zero, $(M + m)x + ml\theta = 0$, the trolley moves 8 m for each radian and the load only $10 - 8 = 2$ m the other way. The heavy container stays almost in place, and it is the light trolley that swings to and fro above it.

With $\theta$ measured from the *upright* position the same equations describe a broomstick balanced on a cart. There $V$ has a maximum and the position is unstable, and it takes a controller to hold it ([System Modeling](../control_systems/system_modeling.md)).

## The Double Pendulum

Hang a second pendulum from the first. With $\theta_1$ and $\theta_2$ both measured from the vertical, and $\Delta = \theta_1 - \theta_2$,

```math
\begin{aligned}
  T &= \tfrac12(m_1 + m_2)l_1^2\dot\theta_1^2 + \tfrac12m_2l_2^2\dot\theta_2^2 + m_2l_1l_2\,\dot\theta_1\dot\theta_2\cos\Delta \\
  V &= -(m_1 + m_2)gl_1\cos\theta_1 - m_2gl_2\cos\theta_2
\end{aligned}
```

Lagrange's two equations, divided by $l_1$ and by $m_2l_2$, are

```math
\begin{aligned}
(m_1 + m_2)l_1\ddot\theta_1 + m_2l_2\cos\Delta\,\ddot\theta_2 &= -m_2l_2\sin\Delta\,\dot\theta_2^2 - (m_1 + m_2)g\sin\theta_1 \\
l_1\cos\Delta\,\ddot\theta_1 + l_2\ddot\theta_2 &= l_1\sin\Delta\,\dot\theta_1^2 - g\sin\theta_2
\end{aligned}
```

They are linear in the two accelerations. At every moment a system of two equations yields them, and a standard integrator does the rest.

### Tame When Small

For small angles, equal masses and equal lengths

```math
\mathbf{M} = ml^2\begin{bmatrix} 2 & 1 \\ 1 & 1 \end{bmatrix},
\qquad
\mathbf{K} = mgl\begin{bmatrix} 2 & 0 \\ 0 & 1 \end{bmatrix}
```

With $\lambda = \omega^2l/g$ the determinant is $(2 - 2\lambda)(1 - \lambda) - \lambda^2 = \lambda^2 - 4\lambda + 2$, so

$$
\omega^2 = \frac gl\left(2 \mp \sqrt2\right),
\qquad \frac{\theta_2}{\theta_1} = \pm \sqrt2
$$

![The two modes of the double pendulum, the angles after a release in each mode, and the spectrum of a mixed start](../../../scripts/algorithms/dynamics_double_pendulum_lagrange/dynamics_double_pendulum_lagrange.png)

For rods of 1 m that is 2.397 and 5.787 rad/s, or 0.38 and 0.92 Hz. In the slow mode both rods lean the same way, in the fast one opposite ways. The curves are integrated from the full equations. Released with the angles in the right proportion, 0.02 rad at most, the pendulum keeps to a single mode and the computed frequencies agree with the formula to 0.04%. Released in any other way it does something that looks irregular, but the spectrum on the right shows just the two known frequencies.

### Wild When Large

Now let go at $\theta_1 = 120^\circ$ and $\theta_2 = -10^\circ$.

![Path of the lower bob, and the difference between two almost equal releases](../../../scripts/algorithms/dynamics_double_pendulum_lagrange/chaos.png)

The left panel is not the point; many complicated curves are harmless. The right panel is. The calculation was repeated with the first angle changed by one millionth of a radian. The difference between the two runs grows, on the whole, exponentially. After about 8.6 s it has reached a thousandth of a radian, after 14.4 s a whole radian, and from then on the two pendulums have nothing in common.

This is **chaos**. The equations contain no chance at all. But a prediction for a time twice as long needs the starting position not twice as accurately, but with twice as many digits.

Is it the computer that goes wrong? The energy says no. It ought to be constant, and over 20 s it changes by a few parts in $10^9$. Even so, the computed path towards the end is *a* path of the double pendulum and not necessarily *the* one that belongs to the given start. The exponential growth applies to rounding errors as well.

## What the Method Asks For

The constraints must be expressible by the coordinates, and their forces must do no work. A wheel that rolls along a line qualifies. A wheel that can also steer, like that of a shopping trolley, does not: its rolling condition links velocities and cannot be integrated to one between positions. There are extensions for such cases. Friction in the joints has to be put in by hand through $Q_j$, and it often depends on the very constraint forces that the method eliminates.

If those forces are wanted, as in the design of a bearing, solve the motion first and find the force from Newton's law afterwards. For computer programs that simulate vehicles and robots, both routes are in use.

## Related Scripts

- [Double Pendulum from Lagrange's Equations](../../../scripts/algorithms/dynamics_double_pendulum_lagrange/): integrates the double pendulum, checks its modes and its energy, shows the growth of a small difference, and computes the bead on the hoop.
- [Two-DOF Normal Modes and Tuned Mass Damper](../../../scripts/algorithms/dynamics_two_dof_modes/): solves the generalized eigenproblem of a two-degree-of-freedom spring–mass chain and uses it to explain the tuned mass damper.
- [SDOF Vibration Response](../../../scripts/algorithms/dynamics_sdof_response/): computes the free and forced response of a single-degree-of-freedom mass–spring–damper and checks the Newmark-β integrator against the closed-form free response.

## Exercises

**Exercise 1.** Masses of 6 and 4 kg hang on a cord over a disk pulley of 0.045 kg·m² and 0.15 m radius. Find the acceleration with Lagrange's equation.

<details>
<summary>Answer</summary>

One coordinate, the drop $x$ of the larger mass. The pulley turns at $\dot{x}/R$:

```math
T = \tfrac12\left(6 + 4 + \frac{0.045}{0.15^2}\right)\dot{x}^2 = \tfrac12(12)\dot{x}^2,
\qquad V = -6gx + 4gx
```

So $12\ddot{x} = 2g$ and $\ddot{x} = 1.635$ m/s², as in [Rigid Body Kinetics](rigid_body_kinetics.md#pulley-with-two-masses), without the two pulls of the cord.

</details>

**Exercise 2.** A small model crane has $M = 2$ kg, $m = 0.5$ kg and $l = 0.4$ m. The load is released at rest at $30^\circ$, with the trolley free. How fast are the trolley and the load when the rope is vertical?

<details>
<summary>Answer</summary>

The momentum is zero throughout, so at the bottom $\dot{x} = -ml\dot\theta/(M + m) = -0.08\dot\theta$. The energy gives

```math
\tfrac12ml^2\dot\theta^2\,\frac M{M + m} = mgl(1 - \cos30^\circ) = 0.263\ \text{J}
```

and $\dot\theta = 2.87$ rad/s. The trolley moves at 0.229 m/s one way and the load at $2.87(0.4 - 0.08) = 0.917$ m/s the other way.

</details>

**Exercise 3.** The bead is on the hoop of the note, which turns at 10 rad/s. With what frequency does it oscillate about its rest position?

<details>
<summary>Answer</summary>

Put $\theta = \theta_0 + \eta$ into $\ddot\theta = \sin\theta(\Omega^2\cos\theta - g/R)$. The bracket vanishes at $\theta_0$, so only its change counts: $`\ddot\eta = -\Omega^2\sin^2\theta_0\,\eta`$. The frequency is $\Omega\sin60.6^\circ = 8.71$ rad/s.

</details>

**Exercise 4.** A block $m = 1$ kg slides without friction on a wedge $M = 3$ kg with a slope of $30^\circ$, which can itself slide on a smooth floor. Find both accelerations.

<details>
<summary>Answer</summary>

Let $X$ be the position of the wedge and $s$ the distance slid down the slope, whose horizontal direction we call positive. Then

```math
T = \tfrac12(M + m)\dot{X}^2 + m\dot{X}\dot{s}\cos\alpha + \tfrac12m\dot{s}^2,
\qquad V = -mgs\sin\alpha
```

The equations are $(M + m)\ddot{X} + m\ddot{s}\cos\alpha = 0$ and $\ddot{X}\cos\alpha + \ddot{s} = g\sin\alpha$. They give

```math
\ddot{s} = \frac{(M + m)g\sin\alpha}{M + m\sin^2\alpha} = 6.04\ \text{m/s}^2,
\qquad \ddot{X} = -\frac{m\cos\alpha}{M + m}\,\ddot{s} = -1.31\ \text{m/s}^2
```

On a fixed wedge $\ddot{s}$ would be 4.91 m/s².

</details>

**Exercise 5.** The trolley of Exercise 2 is tied to a wall by a spring of 200 N/m. Find the two natural frequencies and the shapes of the modes.

<details>
<summary>Answer</summary>

The spring adds $\tfrac12kx^2$ to $V$:

```math
\mathbf{M} = \begin{bmatrix} 2.5 & 0.2 \\ 0.2 & 0.08 \end{bmatrix},
\qquad
\mathbf{K} = \begin{bmatrix} 200 & 0 \\ 0 & 1.962 \end{bmatrix},
\qquad
0.16\,\omega^4 - 20.905\,\omega^2 + 392.4 = 0
```

So $\omega_1 = 4.77$ and $\omega_2 = 10.39$ rad/s. In the first mode $\theta/x = 31.5$ rad/m: the load swings and the trolley follows a little. In the second it is $-3.24$ rad/m: they move against each other.

Taken alone, the pendulum would have 4.95 rad/s and the trolley with a locked load 8.94 rad/s. Coupling pushes the two frequencies apart.

</details>

## References

- D. T. Greenwood, *Principles of Dynamics*, 2nd ed., Prentice Hall, 1988.
- L. Meirovitch, *Methods of Analytical Dynamics*, McGraw-Hill, 1970.
- H. Goldstein, C. P. Poole and J. L. Safko, *Classical Mechanics*, 3rd ed., Addison-Wesley, 2002.
- J. H. Ginsberg, *Advanced Engineering Dynamics*, 2nd ed., Cambridge University Press, 1998.
- S. S. Rao, *Mechanical Vibrations*, 6th ed., Pearson, 2017.
- T. R. Kane and D. A. Levinson, *Dynamics: Theory and Applications*, McGraw-Hill, 1985.
