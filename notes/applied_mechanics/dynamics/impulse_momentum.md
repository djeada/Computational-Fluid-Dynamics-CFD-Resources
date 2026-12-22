# Impulse and Momentum

A car hits a wall at 50 km/h. The driver has to come to rest from 13.9 m/s, one way or another. Nothing can change that. The belt and the airbag cannot make the change of velocity smaller. What they can do is make it take longer.

This note follows that idea. It integrates Newton's law over time, applies the result to collisions, whose forces nobody can write down, and ends with a machine that moves forward by throwing itself away piece by piece: the rocket.

## Force Times Time

Newton's law for constant mass is $\mathbf{F} = d(m\mathbf{v})/dt$. Integrate from $t_1$ to $t_2$:

```math
\int_{t_1}^{t_2}\mathbf{F}\,dt = m\mathbf{v}_2 - m\mathbf{v}_1
```

The product $m\mathbf{v}$ is the **momentum** and the integral is the **impulse**, the area below the curve of force against time. The driver of 75 kg must receive an impulse of $75 \times 13.89 = 1042$ N·s. If it is spread over a time $\Delta t$, the average force is $1042/\Delta t$.

![Two force pulses with the same area, one long and low, the other short and high](../../../scripts/plots/dynamics_impacts/force_pulses.png)

The two pulses have the same area. Held by the belt while the front of the car folds up, the driver stops in 100 ms or so. The average force is 10.4 kN and the peak of this half-sine pulse 16.4 kN, some 22 times the driver's weight. Without a belt the body flies on until the dashboard stops it in 30 ms, and the peak is 54.5 kN. (The shape and the durations are illustrative; real pulses are irregular.)

Time costs distance. For a pulse of this shape the driver travels $\tfrac12v\Delta t$ while stopping, 0.69 m in the first case and 0.21 m in the second. The crumple zone is there to provide this distance.

## Momentum That Stays

Take two bodies that push each other. The push on one is opposite to the push on the other, at every instant, so the two impulses cancel. If no force acts from outside, the total momentum

$$
m_A\mathbf{v}_A + m_B\mathbf{v}_B
$$

keeps its value, however violent and complicated the push may be. That is the great use of momentum. During a collision the forces between the bodies are so large, and the time so short, that weight and friction contribute practically nothing. In our crash the weight supplies $736 \times 0.1 = 74$ N·s in the vertical direction, against 1042.

Momentum is a vector and energy is not. In a direction with no external force, momentum is conserved even if in another it is not. And it is conserved even when mechanical energy is lost.

## Collisions

Two bodies $A$ and $B$ collide head-on. Conservation of momentum is one equation for two unknown velocities. The second must describe the material: do the bodies spring apart or stick together? Newton found from experiments with pendulums that the speed of separation is a fixed fraction of the speed of approach,

```math
v_{B2} - v_{A2} = e\,(v_{A1} - v_{B1})
```

where $e$ is the **coefficient of restitution**. For $e = 1$ the collision is elastic, for $e = 0$ the bodies stay together. To solve the two equations, look at the collision from the centre of mass, which moves on undisturbed with

$$
v_G = \frac{m_Av_{A1} + m_Bv_{B1}}{m_A + m_B}
$$

Both bodies approach it and then recede from it, slower by the factor $e$. So

```math
v_{A2} = v_G - \frac{m_B}{m_A + m_B}\, e\,(v_{A1} - v_{B1}),
\qquad v_{B2} = v_G + \frac{m_A}{m_A + m_B}\, e\,(v_{A1} - v_{B1})
```

The motion of the centre of mass keeps its energy, and the relative motion keeps the fraction $e^2$. The loss is therefore

```math
\Delta T = \frac12\, \frac{m_Am_B}{m_A + m_B}\,(1 - e^2)\,(v_{A1} - v_{B1})^2
```

**Example.** A ball of 2 kg at 6 m/s hits one of 3 kg at rest, with $e = 0.7$. The centre of mass moves at $12/5 = 2.4$ m/s. Then $v_{A2} = 2.4 - 0.6(4.2) = -0.12$ m/s and $v_{B2} = 2.4 + 0.4(4.2) = 4.08$ m/s. The first ball just about rebounds. Check the momentum: $2(-0.12) + 3(4.08) = 12.0$ kg·m/s. The loss is $\tfrac12(1.2)(0.51)(36) = 11.0$ J out of 36 J.

![Velocities after a collision with a body at rest, and the energy lost, against the mass ratio](../../../scripts/plots/dynamics_impacts/collision_outcomes.png)

The figure shows the outcome for all mass ratios when $B$ is at rest. On the left side of each panel $A$ is much heavier. It ploughs on, and an elastic $B$ is flung away at twice the speed of $A$, like a golf ball from the club. With equal masses an elastic $A$ stops dead and $B$ takes over all its motion, the trick of Newton's cradle. On the right $B$ is a wall.

The right panel explains two tools. A hammer should be much heavier than the nail, so that little energy is lost and the nail is driven. An anvil should be much heavier than the hammer, so that nearly all of the energy goes into deforming the workpiece between them.

Treat $e$ with caution. It depends on both materials, on the shapes, and on the speed: it falls as the impact becomes faster and more of the material yields. Values from tables are good for estimates.

### Impacts at an Angle

If the surfaces are smooth, they can only push along their common normal. So the equations above apply to the normal components, and the tangential velocity of each body stays as it was.

**Example.** A ball hits a smooth wall at 10 m/s, at $40^\circ$ to the surface, with $e = 0.8$. Along the wall it keeps $10\cos40^\circ = 7.66$ m/s. Away from it, it leaves with $0.8 \times 10\sin40^\circ = 5.14$ m/s. It rebounds at 9.23 m/s and at $33.9^\circ$, flatter than it came. Friction would change the tangential part and make the ball spin.

### Two Laws, Each in Its Place

The speed of a bullet was once measured with a **ballistic pendulum**. A bullet of 10 g is caught by a wooden block of 2 kg, which hangs on strings and swings up by 0.15 m. How fast was the bullet?

It is tempting to equate the energy of the bullet to $mgh$ of the block. That gives 24 m/s, the speed of a decent throw. The mistake is that almost all of the energy is lost in the wood. The process has two stages, and each has its own law. While the bullet is caught, momentum is conserved and energy is not. While the block swings, energy is conserved and momentum is not. So work backwards:

$$
v' = \sqrt{2gh} = 1.716\ \text{m/s},
\qquad v_0 = \frac{2.01 \times 1.716}{0.01} = 345\ \text{m/s}
$$

The bullet had 595 J, and 3.0 J are left after the impact.

## Momentum of Turning

For rotation the momentum acquires an arm. The **angular momentum** of a particle about a point $O$ is $\mathbf{H}_O = \mathbf{r} \times m\mathbf{v}$, and it changes only through moments:

```math
\int_{t_1}^{t_2}\sum\mathbf{M}_O\,dt = \mathbf{H}_{O2} - \mathbf{H}_{O1}
```

Here $O$ is a fixed point or the centre of mass; about any other moving point extra terms appear. For a rigid body turning about a fixed axis $H_O = I_O\omega$. Without an external moment, $I\omega$ keeps its value. A skater who pulls in her arms and reduces $I$ from 3.5 to 1.2 kg·m² speeds up from 2 to $2(3.5/1.2) = 5.83$ turns per second. Her energy $\tfrac12I\omega^2$ rises from 276 to 806 J. Where does it come from? From her muscles, which have to pull the arms inwards while they strain outwards.

## Streams

A jet of water of cross-section 0.002 m² at 20 m/s hits a fixed curved vane, which turns it by $120^\circ$. Every second $\dot{m} = 1000 \times 0.002 \times 20 = 40$ kg arrive with one velocity and leave with another. The force on the water is the change of momentum per second:

```math
\sum\mathbf{F} = \dot{m}\,(\mathbf{v}_{\text{out}} - \mathbf{v}_{\text{in}})
```

Along the jet this is $40 \times 20(\cos120^\circ - 1) = -1200$ N, across it $40 \times 20\sin120^\circ = 693$ N, together 1386 N. The vane feels the opposite force. For a flow in a pipe the pressure at both ends belongs to $\sum\mathbf{F}$ as well. This balance, written for every cell of a grid, is what a CFD program solves for momentum ([Navier-Stokes Equations](../../fluid_mechanics/governing_equations/navier_stokes.md)).

## The Rocket

A rocket has nothing to push against except its own exhaust. In a short time $dt$ it throws out the mass $`\dot{m}\,dt`$ backwards, with the speed $v_e$ relative to itself. Before, the momentum was $mv$. Afterwards the rocket has $`(m - \dot{m}\,dt)(v + dv)`$ and the exhaust $`\dot{m}\,dt\,(v - v_e)`$. The change is due to outside forces $F$, gravity and drag. Leaving out products of two small quantities,

```math
m\,dv - \dot{m}v_e\,dt = F\,dt
\quad \implies \quad
m\,\frac{dv}{dt} = \dot{m}v_e + F
```

The term $\dot{m}v_e$ is the **thrust**. (If the pressure in the nozzle exit is not that of the surroundings, a pressure force is added.) Note that differentiating $mv$ and setting $d(mv)/dt = F$ would give a different and wrong equation. Newton's law speaks of a fixed set of particles, and the rocket alone is not one. That is why we kept account of the exhaust.

In free space $F = 0$. With $`\dot{m}\,dt = -dm`$ we get $`dv = -v_e\,dm/m`$, and

$$
\Delta v = v_e\ln \frac{m_0}{m_f}
$$

This is the **rocket equation** of Tsiolkovsky. How quickly the propellant burns does not matter, only what fraction of the rocket it was. And the logarithm is merciless: to double $\Delta v$, the mass ratio has to be squared.

Take a rocket of 1000 kg, of which 700 kg are propellant, with $v_e = 2500$ m/s. Then $\Delta v = 2500\ln(1000/300) = 3010$ m/s. This would have to be 9000 m/s or more to reach an orbit, and the mass ratio $e^{3.6} = 37$. No structure can be built that light, which is why rockets have stages.

![Speed of a vertically launched rocket and its losses to gravity and air](../../../scripts/algorithms/dynamics_variable_mass_rocket/dynamics_variable_mass_rocket.png)

The figure follows this rocket straight up from the ground, burning 10 kg/s for 70 s. The thrust of 25 kN is 2.55 times its weight. All the curves become steeper with time, since the same thrust pushes less and less mass. While the engine burns, gravity takes $gt = 9.81 \times 70 = 687$ m/s. The air takes another 341 m/s, computed with a drag coefficient of 0.4 and a density that falls off with height. What is left is 1983 m/s at an altitude of 50 km.

The rate of burning *does* matter near the ground.

![Speed lost to gravity and to the air against the thrust-to-weight ratio at lift-off](../../../scripts/algorithms/dynamics_variable_mass_rocket/burn_rate.png)

With a thrust of 1.2 times the weight the rocket hangs in the air for a long time, and gravity takes 1458 m/s. More thrust shortens the burn, but the rocket is then faster in the dense air below. For this rocket the sum hardly changes beyond a ratio of 4. The calculation leaves out that bigger engines weigh more, and it uses the same drag coefficient at all speeds, although it rises near the speed of sound. Large launchers begin with much less than 4, and they turn sideways early: gravity only takes its toll along the direction of flight.

## Which Law When?

Use energy when the question is about places and speeds, and momentum when it is about times or about collisions. When something breaks, sticks or crushes, never trust energy across it. Many problems need both, one after the other, like the bullet.

## Related Scripts

- [Impulse and Impact](../../../scripts/plots/dynamics_impacts/): draws the force pulses and the outcome of collisions against the mass ratio.
- [Variable-Mass Rocket](../../../scripts/algorithms/dynamics_variable_mass_rocket/): integrates the momentum balance of a vertically launched rocket and splits its burnout speed into the ideal rocket-equation increment, the gravity loss and the drag loss.
- [Torque-Free Rigid Body Rotation](../../../scripts/algorithms/dynamics_torque_free_rigid_body/): integrates Euler's equations for a rigid box spinning with no applied moment and shows that rotation about the axis of intermediate moment of inertia is unstable.

## Exercises

**Exercise 1.** A ball of 0.15 kg arrives at a bat at 30 m/s and leaves in the opposite direction at 40 m/s after 10 ms. What is the average force?

<details>
<summary>Answer</summary>

The velocity changes by 70 m/s, not by 10. The impulse is $0.15(70) = 10.5$ N·s and the average force 1050 N.

</details>

**Exercise 2.** A ball dropped from 1.00 m bounces back to 0.64 m. Find $e$, and the height after the fifth bounce.

<details>
<summary>Answer</summary>

The speeds go with the square root of the heights, so $e = \sqrt{0.64} = 0.8$. Each bounce multiplies the height by 0.64, and $0.64^5 = 0.107$ m.

</details>

**Exercise 3.** Two cars of 1200 kg and 1800 kg collide at a crossing at right angles and stay hooked together. The first came from the west at 15 m/s, the second from the south at 10 m/s. Find their common velocity and the energy lost.

<details>
<summary>Answer</summary>

Both components of momentum are 18 000 kg·m/s, so with 3000 kg the wreck moves at $6\sqrt2 = 8.49$ m/s towards the north-east. Before, the energy was $135 + 90 = 225$ kJ, afterwards $\tfrac12(3000)(72) = 108$ kJ. The bodywork took 117 kJ.

</details>

**Exercise 4.** A smooth billiard ball $A$ at 4 m/s hits an identical ball $B$ at rest. At the moment of contact the line of centres makes $30^\circ$ with the velocity of $A$; $e = 0.9$. Find both velocities.

<details>
<summary>Answer</summary>

Along the line of centres $A$ brings $4\cos30^\circ = 3.464$ m/s, across it 2.0 m/s, which it keeps. With equal masses $v_{An} = 3.464(1 - 0.9)/2 = 0.173$ m/s and $v_{Bn} = 3.464(1.9)/2 = 3.291$ m/s.

$B$ leaves along the line of centres at 3.29 m/s. $A$ leaves at 2.01 m/s, almost at right angles to it ($85.1^\circ$).

</details>

**Exercise 5.** The rocket of 1000 kg is replaced by two stages. The first has 550 kg of propellant and 90 kg of structure. The second, 360 kg in all, has 230 kg of propellant and a final mass of 130 kg. Both have $v_e = 2500$ m/s. Find the total $\Delta v$ in free space. What would a single stage with the same propellant and structure reach?

<details>
<summary>Answer</summary>

First stage: $2500\ln(1000/450) = 1996$ m/s. After it is dropped, $2500\ln(360/130) = 2546$ m/s. Together 4543 m/s.

A single stage with 780 kg of propellant ends with 220 kg and reaches $2500\ln(1000/220) = 3785$ m/s. Dropping 90 kg of empty structure is worth 757 m/s.

</details>

## References

- R. C. Hibbeler, *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
- J. L. Meriam, L. G. Kraige and J. N. Bolton, *Engineering Mechanics: Dynamics*, 9th ed., Wiley, 2018.
- F. P. Beer, E. R. Johnston, P. J. Cornwell and B. P. Self, *Vector Mechanics for Engineers: Dynamics*, 12th ed., McGraw-Hill, 2019.
- W. Goldsmith, *Impact: The Theory and Physical Behaviour of Colliding Solids*, Edward Arnold, 1960.
- G. P. Sutton and O. Biblarz, *Rocket Propulsion Elements*, 9th ed., Wiley, 2017.
