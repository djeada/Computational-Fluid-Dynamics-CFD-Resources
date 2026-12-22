# Introduction to Control Systems

You drive at 90 km/h with your foot resting on the pedal, and the road begins to climb. The slope is gentle, two metres in a hundred, hardly visible. Hold the pedal perfectly still and the car slows down, and goes on slowing for minutes. What you really do is glance at the speedometer and press a little harder.

That glance is the whole subject. Something is measured, compared with what is wanted, and the difference decides what to do next. This note builds a cruise control for the car, first a simple one and then a better one, and finds the trouble that every such device brings with it: a correction that arrives late can do harm.

## The Car Without a Controller

The car has a mass $m = 1200$ kg and drives at $v_0 = 25$ m/s. Its air drag is $\tfrac{1}{2}\rho C_d A v^2$ with the air density $\rho = 1.2$ kg/m³ and a drag area $C_d A = 0.66$ m², which makes 247.5 N. The engine supplies exactly that. (Rolling resistance hardly depends on speed and is left out.)

A slope of 2% adds the pull $mg \times 0.02 = 235$ N, nearly as much as the drag. With the pedal fixed, the car slows until the drag has fallen by those 235 N, and only 12 N are left. That happens at 5.5 m/s, the speed of a cyclist.

For small changes $v$ of the speed we can replace the drag curve by its tangent, whose slope is $b = \rho C_d A v_0 = 19.8$ N per m/s. With $F$ the change of the engine force and $d$ the disturbing force, here $-235$ N, Newton's law becomes

$$
m\dot{v} + b v = F + d
$$

This linear model is what we will work with. Note where it fails already: for the fixed pedal it predicts a loss of $235/19.8 = 11.9$ m/s, not 19.5. The tangent is a good stand-in for the curve near 25 m/s, not at 5. A controller that does its work keeps the car where the model is right.

## Closing the Loop

Let the engine force depend on the error of the speed:

$$
F = -K_p v
$$

The gain $K_p$ says how many newtons are added for each metre per second that is missing. Put this into the equation of motion and the controller appears as extra damping, $m\dot{v} + (b + K_p)v = d$. With $K_p = 600$ N per m/s the car settles at a loss of $235/619.8 = 0.38$ m/s instead of 11.9. The time constant $m/(b + K_p)$ shrinks as well, from 61 s to 1.9 s. Both are 31 times smaller.

![Speed of a car on a hill with a fixed pedal, with proportional control and with proportional-integral control](../../../scripts/plots/control_block_diagram/cruise_control_hill.png)

The left panel has the fixed pedal in it, the right one only the two controllers. Look at where the orange curve ends. It is flat, but it is not at zero. A controller of this kind needs an error in order to push: no error, no extra force, and the hill needs 228 N for ever.

The blue curve comes from a controller that also adds up the error over time and pushes in proportion to the sum. The sum goes on growing as long as any error is left, so the only place where the car can come to rest is at the right speed. That is integral action. The loss never exceeds 0.17 m/s here and then vanishes. [PID Controllers](./pid_controllers.md) are built on this.

## Names for the Parts

Every loop has the same parts, whatever it controls.

![The parts of a control loop, with the names of the matching parts of a cruise control](../../../scripts/plots/control_block_diagram/control_block_diagram.png)

Follow the arrows once around. The **reference** $r$ is the wanted value. The **controller** turns the error $e$ into a command, the **actuator** turns the command into a force or a flow, and the **plant** is the machine itself, on which **disturbances** $d$ also act. The **sensor** measures the output $y$ and adds its own noise $n$.

|  | Cruise control | Water tank | Pitch of an aircraft |
| --- | --- | --- | --- |
| Reference | set speed | set level | commanded angle |
| Actuator | throttle and engine | pump | elevator |
| Plant | mass and drag of the car | tank and outlet | [airframe in flight](../transportation/airplanes/airplane_stability.md) |
| Disturbance | hill, wind | a tap is opened | gust |
| Sensor | wheel-speed sensor | pressure or float gauge | gyroscope |

A microwave oven has no sensor. It runs for the time you set, whether the soup is hot or not. That is **open-loop** control, and it is fine when the plant is well known and nothing disturbs it. It is also always calm, because nothing travels around a loop.

## When the Correction Comes Late

If a gain of 600 is good, why not a larger one? To keep the loss on the hill below 0.1 m/s takes $235/K$ with $K = b + K_p = 2354$, so $K_p = 2335$ N per m/s. In the linear model that is no problem. The larger the gain, the faster and the more exact the car becomes.

Real engines do not answer at once. Air has to fill the intake, a turbine has to spin up. Suppose the force arrives one second after it was asked for, and try again.

![Speed of the car with an engine that answers one second late, for three gains](../../../scripts/plots/control_block_diagram/cruise_control_delay.png)

At 600 the delay hardly matters. At 1500 the speed swings several times before it calms down. At 2100 each swing is larger than the one before. The controller sees the speed of a second ago, pushes when the car has already recovered, and lets go when it is already too slow. The limit lies at $K_p = 1898$, where the swings neither grow nor shrink and last 4.0 s each. The wanted gain of 2335 cannot be used.

This is the bargain of feedback. It divides disturbances by a large number, and in exchange it can become unstable, which the car without a controller never does. Most of this section is about how far one can go. The integral term changes the terms of the bargain: the PI controller removes the error completely at a gain of 940, half of the limit.

## What to Ask of a Controller

"Fast and calm" has to become numbers before anyone can design for it. The usual test is a sudden step in the reference, because it is easy to do on a real machine and hides nothing.

![A step response with its rise time, overshoot and settling time, and the settling time against the damping ratio](../../../scripts/algorithms/control_second_order_response/step_specifications.png)

The left panel names what is read off the curve. The **rise time** $t_r$ runs from 10% to 90% of the final value. The **overshoot** $M_p$ is how far the first peak exceeds the final value, in percent. The **settling time** $t_s$ is when the response enters a band of 2% around the final value and stays there. What remains after that is the steady-state error.

Very many loops respond almost like a mass on a spring with a damper, with a natural frequency $\omega_n$ and a damping ratio $\zeta$. For those there are formulas, derived in [System Modeling](./system_modeling.md):

$$
M_p = e^{-\pi\zeta/\sqrt{1 - \zeta^2}},
\qquad t_p = \frac{\pi}{\omega_n\sqrt{1 - \zeta^2}},
\qquad t_s \approx \frac{4}{\zeta\omega_n}
$$

with $t_p$ the time of the first peak. The right panel shows that the last one is a rough rule. The true settling time jumps whenever one more swing slips inside the band, and it is shortest at $\zeta = 0.78$, not at $\zeta = 1$. A little overshoot makes a loop quicker.

A loop also needs a margin against what we do not know. If the engine of tomorrow is 20% stronger than that of today, or a tenth of a second slower, the loop must still be calm. [Frequency Response](./frequency_response.md) measures this with the gain and phase margins. Typical demands are a factor of 2 in the gain and $45^\circ$ in the phase.

## The Model Behind the Methods

The methods of this section (transfer functions, poles, root locus, Bode and Nyquist plots) all assume a plant that is linear and does not change with time. Linear means that twice the cause has twice the effect and that causes can be studied one by one. No machine is quite like that, so it pays to know the usual ways out of the model:

1. The physics is curved. Drag grows with $v^2$, the outflow of a tank with the root of the level. The tangent changes with the working point, and a car tuned at 25 m/s has another $b$ at 40. Autopilots carry tables of gains for speed and altitude.
2. Actuators have limits. The loss of 1 m/s at the gain of 2335 would demand 2.3 kN at once. An engine that has only half of it left gives half, and the linear loop no longer exists. With integral action this leads to windup, shown in [PID Controllers](./pid_controllers.md).
3. Digital controllers look at the plant only now and then. This is harmless when they look some twenty times faster than the loop acts. Otherwise the sampling is one more delay.

A pure delay, on the other hand, is linear. It has no simple transfer function, but the frequency methods handle it exactly.

## Related Scripts

- [Control Loop Block Diagram](../../../scripts/plots/control_block_diagram/): draws the loop and simulates the car on the hill, with the fixed pedal, the two controllers and the late engine.
- [Second-Order Step Response](../../../scripts/algorithms/control_second_order_response/): simulates step responses for many damping ratios and compares their specifications with the formulas.

## Exercises

**Exercise 1.** A plant multiplies its input by 10 in the steady state. It is used once directly and once in a loop with its output subtracted from the reference. Find the steady gain of both, and how much each changes when the plant weakens from 10 to 8.

<details>
<summary>Answer</summary>

Directly: from 10 to 8, a loss of 20%. In the loop $y = 10(r - y)$ gives $y/r = 10/11 = 0.909$, which falls to $8/9 = 0.889$, a loss of 2.2%. The loop is about nine to eleven times less sensitive. In exchange it misses the reference by 9%.

</details>

**Exercise 2.** The car of this note descends a slope of 3% with the gain $K_p = 600$ N per m/s. How much too fast does it go, and what does the controller ask of the engine? Can the engine do it by itself?

<details>
<summary>Answer</summary>

The slope pushes with $`1200 \times 9.81 \times 0.03 = 353`$ N. The excess is $353/619.8 = 0.57$ m/s, and the controller asks for $-342$ N. At 25 m/s the engine was giving 247.5 N against the drag, so it would have to pull backwards with 94 N: engine braking, or a touch of the brakes. If the cruise control can only close the throttle, it runs into its limit and the car goes faster than calculated.

</details>

**Exercise 3.** A loop may overshoot by at most 10% and must settle within 2 s. Which damping ratio and natural frequency does a second-order loop need at least?

<details>
<summary>Answer</summary>

Solving the formula for the overshoot for the damping ratio gives

```math
\zeta = \frac{-\ln 0.1}{\sqrt{\pi^2 + \ln^2 0.1}} = \frac{2.303}{\sqrt{9.870 + 5.302}} = 0.591
```

and $4/(\zeta\omega_n) = 2$ s gives $\omega_n = 2/0.591 = 3.38$ rad/s.

</details>

**Exercise 4.** The engine answers one second late. The gain of 1898 N per m/s was the limit. Check it with this argument: at the limit the speed swings as $\sin\omega t$ and the delayed force has to keep the swing going exactly.

<details>
<summary>Answer</summary>

With $v = \sin\omega t$ the equation $`m\dot{v} + bv = -K_p v(t - T)`$ splits into its sine and cosine parts:

```math
b = -K_p\cos\omega T, \qquad m\omega = K_p\sin\omega T
```

Dividing them gives $\tan\omega T = -m\omega/b$. For $T = 1$ s the solution is $\omega = 1.581$ rad/s, a little above $\pi/2$ (check: $`\tan 1.581 = -96`$ and $`1200 \times 1.581/19.8 = 96`$). Then $K_p = m\omega/\sin\omega T = 1898$ N per m/s, and one swing lasts $2\pi/1.581 = 4.0$ s, four times the delay.

</details>

## References

- K. Ogata, *Modern Control Engineering*, 5th ed., Prentice Hall, 2010.
- N. S. Nise, *Control Systems Engineering*, 8th ed., Wiley, 2019.
- G. F. Franklin, J. D. Powell, A. Emami-Naeini, *Feedback Control of Dynamic Systems*, 8th ed., Pearson, 2019.
- K. J. Åström, R. M. Murray, *Feedback Systems: An Introduction for Scientists and Engineers*, Princeton University Press, 2008.
- T. D. Gillespie, *Fundamentals of Vehicle Dynamics*, SAE International, 1992.
