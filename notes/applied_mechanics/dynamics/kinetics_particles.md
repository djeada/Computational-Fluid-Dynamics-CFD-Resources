# Kinetics of Particles

In a fast bend you feel pushed towards the outside of the car. Look for the thing that pushes, and there is none. The seat, the belt and the door all push *inwards*. Without them you would carry on in a straight line while the car turned away underneath you.

This is Newton's discovery in a nutshell. Motion in a straight line at constant speed needs no force. Every change of it does, and the force and the change are tied together by

$$
\sum\mathbf{F} = m\mathbf{a}
$$

This note puts the law to work on curved paths: a car in a banked bend, a satellite that falls and never lands, a ball in real air. The left side comes from the [free-body diagram](../fundamentals/free_body_diagrams.md), the right side from [Kinematics of Particles](kinematics_particles.md).

## What the Law Says, and Where

Three statements belong together. A particle on which no net force acts keeps its velocity. A net force changes the velocity as above. And forces come in pairs: if $A$ pushes $B$, then $B$ pushes $A$ equally hard in the opposite direction.

The law holds in frames that do not themselves accelerate, called **inertial**. The passenger's frame in the bend is not one of them, which is why it seems to need an outward force. The ground is not perfectly inertial either, since the Earth turns, at $7.29\times10^{-5}$ rad/s. At a latitude of $45^\circ$ a car at 30 m/s feels that as a sideways acceleration of about 0.003 m/s². For machines it can be forgotten. For the weather it cannot ([Rotating Reference Frames](rigid_body_kinematics.md#rotating-reference-frames)).

Read the equation as cause and effect. On the left stand real forces, each exerted by some other body that can be named. On the right stands the result. The product $m\mathbf{a}$ is not one more force to be drawn in the diagram.

**Example.** A 10 kg block slides down a slope of $30^\circ$ with a friction coefficient of 0.2. It does not accelerate at right angles to the slope, so $N = mg\cos30^\circ = 84.96$ N. Along the slope

$$
mg\sin30^\circ - 0.2N = 49.05 - 16.99 = 32.06\ \text{N} \quad \implies \quad
a = 3.21\ \text{m/s}^2
$$

Two unknowns, two directions, and one law of force for the friction. Every problem has this structure: as many equations as directions, supplemented by what the contacts do and by what the constraints forbid.

## The Banked Bend

A car of 1500 kg drives through a bend of $R = 150$ m. Its acceleration is $v^2/R$ towards the centre of the bend, horizontally. On a flat road only friction can supply it. With a friction coefficient $\mu = 0.3$, a slippery road, $\mu g = v^2/R$ allows at most

$$
v = \sqrt{0.3(9.81)(150)} = 21.0\ \text{m/s} = 76\ \text{km/h}
$$

Now tilt the road by an angle $\beta$. The normal force leans inwards and does part of the work. At one speed it does all of it. Vertically $N\cos\beta = mg$ and horizontally $N\sin\beta = mv^2/R$. Dividing the two removes both $N$ and $m$:

$$
v = \sqrt{Rg\tan\beta}
$$

which is 23.1 m/s, or 83 km/h, for $\beta = 20^\circ$.

![Forces on a car in a banked bend, and the range of safe speeds against the bank angle](../../../scripts/plots/dynamics_curves_and_orbits/banked_bend.png)

What if the car is faster? Then friction has to help, pointing down the bank. The [angle of friction](../statics/friction.md#the-angle-of-friction) saves us the algebra. When sliding is about to begin, the total force of the road leans away from its normal by $\phi = \tan^{-1}\mu = 16.7^\circ$. That is as if the bank were steeper by $\phi$:

$$
v_{\max} = \sqrt{Rg\tan(\beta + \phi)},
\qquad v_{\min} = \sqrt{Rg\tan(\beta - \phi)}
$$

For our bend $v_{\max} = 33.1$ m/s, or 119 km/h. The left panel is drawn to scale for this case. The weight of 14.7 kN, the normal force of 17.6 kN and the friction of 5.3 kN add up to a horizontal force of 11.0 kN, and $11.0/1.5 = 7.3$ m/s² is $33.1^2/150$. Note that $N$ exceeds the weight. Writing $N = mg\cos\beta$, as on the slope, would be wrong here. The block did not accelerate at right angles to its slope; the car does.

There is a lower limit too. A car that crawls through a steep bend on ice slides *down* the bank. At $20^\circ$ it needs at least 9.2 m/s (33 km/h). In the right panel the green line starts at $\beta = \phi$. This is why ordinary roads are tilted only gently. The bends must also be safe for someone stuck in a winter traffic jam.

The mass has cancelled. A lorry has the same limits, as long as it slides before it tips over.

## Falling Around the Earth

Newton imagined a cannon on a very high mountain. A slow shot falls to the ground nearby, a faster one farther away. The ground, however, curves away beneath it. Is there a speed at which the ball falls just as fast as the ground recedes?

The only force is gravity, $GMm/r^2$, towards the centre, with $GM = 3.986\times10^{14}$ m³/s² for the Earth. On a circle the acceleration is $v^2/r$, so

$$
\frac{GMm}{r^2} = m \frac{v^2}{r} \quad \implies \quad v = \sqrt{\frac{GM}{r}}
$$

At an altitude of 400 km, $r = 6771$ km and $v = 7673$ m/s. One round takes $2\pi r/v = 5545$ s, or 92 minutes. Gravity up there is still 8.7 m/s², 89% of its value on the ground. Astronauts float because they and their station fall together, not because gravity has gone.

![Paths of a body launched horizontally at 400 km altitude at four speeds](../../../scripts/plots/dynamics_curves_and_orbits/orbits.png)

The figure integrates $\mathbf{F} = m\mathbf{a}$ for four launch speeds. At 6000 m/s the body is back on the ground after 8 minutes. At 9000 m/s it follows an ellipse that takes it out to 14 900 km from the centre and back again. At $\sqrt2$ times the circular speed, 10 851 m/s, it does not return.

### Why Ellipses

Gravity always points to the centre. So in polar coordinates its transverse component is zero:

$$
m(r\ddot\theta + 2\dot{r}\dot\theta) = \frac{m}{r}
\frac{d}{dt}\left(r^2\dot\theta\right) = 0
$$

The quantity $h = r^2\dot\theta$ stays constant. Close to the Earth the body is fast and far away it is slow: at 14 929 km the ellipse is left with $`9000 \times 6771/14\,929 = 4082`$ m/s. As $\tfrac12h$ is the area swept by the radius per second, this is Kepler's second law, and it holds for *any* force towards a centre.

The radial equation is $\ddot{r} - r\dot\theta^2 = -GM/r^2$. It looks forbidding, but the substitution $u = 1/r$, with $\theta$ in place of $t$ as the variable, turns it into an oscillator. Since $\dot\theta = hu^2$, we get $`\dot{r} = -h\,du/d\theta`$ and $`\ddot{r} = -h^2u^2\,d^2u/d\theta^2`$, and after division by $-h^2u^2$

$$
\frac{d^2u}{d\theta^2} + u = \frac{GM}{h^2} \quad \implies \quad
\frac1r = \frac{GM}{h^2}\left(1 + e\cos\theta\right)
$$

This is a conic section with the eccentricity $e$: a circle for $e = 0$, an ellipse for $e < 1$, a parabola for $e = 1$ and a hyperbola beyond. Our launch at 9000 m/s has $e = 0.376$. For an ellipse with semi-major axis $a$ the period is $2\pi\sqrt{a^3/GM}$, Kepler's third law. With $`a = 10\,850`$ km, that is 11 247 s, just over three hours.

The treatment assumes one attracting body, perfectly spherical, and no air. At 400 km the thin remains of the atmosphere still count, and space stations have to be pushed up again regularly.

## A Ball in Real Air

A ball thrown at 40 m/s and $45^\circ$ should fly 163 m. A baseball does not get beyond 100 m. The air pushes against its motion with

```math
D = \tfrac12\rho C_dAv^2
```

where $\rho$ is the density of the air, $A$ the cross-section of the ball and $C_d$ its [drag coefficient](../../fluid_mechanics/viscous_flow/drag.md). With $m = 0.145$ kg, a diameter of 73 mm, $C_d = 0.35$ and $\rho = 1.2$ kg/m³, this is 1.41 N at 40 m/s. The ball weighs 1.42 N. So at the start the air pulls about as hard as gravity, and there is no hope that the parabola will do.

Divide the equation of motion by $m$ and collect the constants in $k = \rho C_dA/(2m) = 0.00606$ m⁻¹:

```math
\ddot{x} = -kv\,\dot{x},
\qquad \ddot{y} = -g - kv\,\dot{y},
\qquad v = \sqrt{\dot{x}^2 + \dot{y}^2}
```

The common factor $v$ couples the two directions. The horizontal motion can no longer be solved without the vertical one, and there is no closed formula. A computer takes small steps instead: from the velocity the force, from the force the acceleration, from the acceleration the velocity a moment later.

![Trajectories with and without drag, and range against launch angle](../../../scripts/algorithms/dynamics_projectile_drag/dynamics_projectile_drag.png)

The trajectories are lopsided. The ball loses its horizontal speed on the way and comes down more steeply than it went up. At $45^\circ$ it lands after 96.5 m. The best angle moves down to $41.0^\circ$, with 97.2 m, since a flatter throw spends less time in the air that slows it.

One special case can be solved. In a vertical fall the speed grows until drag balances weight, at the **terminal speed**

$$
v_t = \sqrt{\frac gk} = \sqrt{\frac{9.81}{0.00606}} = 40.2\ \text{m/s}
$$

It gives a rule of thumb. Drag matters when a body moves at a fair fraction of its terminal speed. For a steel ball dropped from a table it does not. For the baseball at 40 m/s it is decisive.

The model still has limits. We treated $C_d$ as constant, while near these speeds the drag coefficient of a ball changes with the speed, the seams and the roughness of its surface. A spinning ball also feels a force sideways, which every pitcher uses.

## Many Particles at Once

Let the particles of a system push and pull each other in any way they like. Add up $\mathbf{F} = m\mathbf{a}$ for all of them. The internal forces come in opposite pairs and cancel, and what is left is

```math
\sum\mathbf{F}_{\text{external}} = \sum_im_i\mathbf{a}_i = m\,\mathbf{a}_G
```

where $m$ is the total mass and $G$ the [centre of mass](../statics/center_of_mass.md). The centre of mass moves like a single particle under the external forces. This is what entitled us to call a car a particle.

**Example.** A shell is fired at 100 m/s and $45^\circ$. At the top of its path, 510 m away and 255 m up, it bursts into two equal pieces, and one of them drops straight down. Where does the other land? Without air, the centre of mass does not notice the burst and lands where the shell would have, at 1019 m. Both pieces start to fall with no vertical speed and land together, so the other must land at $2(1019) - 510 = 1529$ m.

## A Way to Work

The steps are always the same. Choose the body and draw every force on it. Choose axes along which the acceleration is simple, for a known path the tangent and the normal. Write one equation for each direction. Add what is known of the contacts, and count equations and unknowns before solving.

Then question the answer. A normal force that comes out negative means that contact has been lost. A friction force larger than $\mu_sN$ means that the body slides, and the calculation starts again with $\mu_kN$. For a car over a crest of radius 50 m, $N = m(g - v^2/R)$, which vanishes at 22 m/s. Beyond that speed, 80 km/h, the wheels are in the air.

## Related Scripts

- [Curves and Orbits](../../../scripts/plots/dynamics_curves_and_orbits/): computes the forces and safe speeds in a banked bend and integrates four orbits from the same launch point.
- [Projectile with Quadratic Drag](../../../scripts/algorithms/dynamics_projectile_drag/): integrates Newton's second law for a projectile with quadratic air drag and compares it with the drag-free parabola.
- [Path, Polar and Rotating-Frame Coordinates](../../../scripts/plots/dynamics_path_coordinates/): draws the accelerations of particles in the coordinates that suit them.
- [Variable-Mass Rocket](../../../scripts/algorithms/dynamics_variable_mass_rocket/): integrates the momentum balance of a vertically launched rocket and splits its burnout speed into the ideal rocket-equation increment, the gravity loss and the drag loss.
- [Charged Particle Dynamics in a Magnetic Field](../../../scripts/simulations/charged_particle_dynamics_in_a_magnetic_field_using_runge_kutta_methods/): integrates the motion of a charged particle in a uniform magnetic field with the classical fourth-order Runge–Kutta (RK4) method and animates the resulting helical trajectory in 3D.

## Exercises

**Exercise 1.** A person of 70 kg stands on a scale in a lift that accelerates upwards at 1.5 m/s². What does the scale show, in kilograms?

<details>
<summary>Answer</summary>

$N - mg = ma$ gives $N = 70(9.81 + 1.5) = 792$ N. A scale divides by 9.81 and shows 80.7 kg.

</details>

**Exercise 2.** A crate of 20 kg is pulled up a slope of $25^\circ$ by a force of 200 N along the slope, with $\mu_k = 0.3$. Find its acceleration.

<details>
<summary>Answer</summary>

$N = 196.2\cos25^\circ = 177.8$ N and the friction is 53.3 N, down the slope because the crate moves up. The weight contributes $196.2\sin25^\circ = 82.9$ N. So $a = (200 - 82.9 - 53.3)/20 = 3.19$ m/s².

</details>

**Exercise 3.** A geostationary satellite goes round once per sidereal day, 86 164 s. Find its distance from the centre of the Earth, its altitude and its speed.

<details>
<summary>Answer</summary>

```math
r = \left(\frac{GM\,T^2}{4\pi^2}\right)^{1/3} = 4.216\times10^7\ \text{m}
```

This is about 42 160 km, an altitude of 35 790 km, and $v = 2\pi r/T = 3.07$ km/s. Higher satellites are slower.

</details>

**Exercise 4.** The bead of 0.2 kg on the rod that turns at 3 rad/s starts at rest at $r_0 = 0.1$ m, so $r = r_0\cosh3t$. How hard does the rod push it after 0.5 s?

<details>
<summary>Answer</summary>

$\dot{r} = 0.3\sinh1.5 = 0.639$ m/s. As $\ddot\theta = 0$, the transverse force is $m(2\dot{r}\dot\theta) = 0.2(2)(0.639)(3) = 0.767$ N, at right angles to the rod.

</details>

**Exercise 5.** The baseball is dropped from a tall tower. Show that $v = v_t\tanh(gt/v_t)$ satisfies the equation of motion. How long does it take to reach 90% of its terminal speed, and how fast would it be then without air?

<details>
<summary>Answer</summary>

The equation is $dv/dt = g - kv^2 = g(1 - v^2/v_t^2)$. The derivative of the given $v$ is $g(1 - \tanh^2(gt/v_t))$, the same.

$\tanh^{-1}0.9 = 1.472$, so $t = 1.472(40.23)/9.81 = 6.04$ s. Without air it would do 59.2 m/s instead of 36.2 m/s.

</details>

## References

- R. C. Hibbeler, *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
- J. L. Meriam, L. G. Kraige and J. N. Bolton, *Engineering Mechanics: Dynamics*, 9th ed., Wiley, 2018.
- F. P. Beer, E. R. Johnston, P. J. Cornwell and B. P. Self, *Vector Mechanics for Engineers: Dynamics*, 12th ed., McGraw-Hill, 2019.
- H. D. Curtis, *Orbital Mechanics for Engineering Students*, 3rd ed., Butterworth-Heinemann, 2014.
- J. D. Anderson, *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill, 2017.
