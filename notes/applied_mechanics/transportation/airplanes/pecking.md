# Static and Dynamic Stability of Oscillating Systems

On 26 October 1977 the Space Shuttle *Enterprise* came in to land after its last free flight in the test programme. It was a little too fast. The commander corrected, the big glider overreacted, he corrected again, and it bounced along the runway before it could be brought to a halt. The airframe was sound, and so was the man who flew it. Together, for a few seconds, they were unstable.

Most people know the feeling from a shower with a long pipe. The water is too cold, you turn the tap, nothing happens, you turn further, and then it is scalding. This note is about such motions. It starts with a single oscillator, sorts out what can happen after a push, and ends with two ways in which a control loop can shake an airplane that would fly well if left alone.

(The file name comes from "pecking", a word sometimes used for the repeated nodding of an aircraft. It is not a technical term. The literature speaks of short-period and phugoid modes, of porpoising in seaplanes and fast boats, and of pilot-induced oscillations.)

## Which Way Does It Start?

Put a ball in a bowl, on top of a hill, and on a flat table, and push it a little.

![A ball in a bowl, on a hill and on a flat surface with the force after a small displacement](../../../../scripts/plots/airplane_stability_classification/airplane_static_stability.png)

In the bowl a force drives it back. On the hill the force drives it further away. On the table there is none. For any system with a potential energy $V(x)$, the force after a small displacement $x$ from equilibrium is $-kx$, where $k = d^2V/dx^2$ is the curvature of the energy at that point. If $k > 0$ we call the equilibrium **statically stable**.

Note how little this says. It gives the direction of the first reaction. Whether the ball comes to rest, or rolls to and fro for ever, or somehow climbs higher each time, is a question about motion.

## What Happens Then?

Add mass $m$ and a force $-c\dot x$ proportional to the speed:

$$
m\ddot x + c\dot x + kx = 0
$$

Exponentials $x = e^{\lambda t}$ solve this equation if $m\lambda^2 + c\lambda + k = 0$, so

$$
\lambda_{1,2} = -\frac{c}{2m} \pm \sqrt{\left(\frac{c}{2m}\right)^2 - \frac{k}{m}}
$$

It is customary to write this with the natural frequency $\omega_n = \sqrt{k/m}$ and the **damping ratio** $\zeta = c/(2\sqrt{mk})$. When the root is imaginary, the two values are $\sigma \pm i\omega_d$, and the motion is an oscillation of frequency $\omega_d = \omega_n\sqrt{1 - \zeta^2}$ inside an envelope $e^{\sigma t}$, with $\sigma = -\zeta\omega_n$. The system is **dynamically stable** when all its $\lambda$ have negative real parts.

![Five motions after the same push, and the eigenvalues that belong to them](../../../../scripts/plots/airplane_stability_classification/airplane_dynamic_stability.png)

All five systems start from rest at $x = 1$ with $m = 1$, and every kind of motion is there. With strong damping the system creeps back. With weak damping it oscillates and settles. Without damping it goes on for ever. The fourth is the surprising one. Its spring pulls back just as in the second and third, but the damping is negative, and each swing is larger than the last. The fifth has a negative spring and simply runs away.

Compare the crosses in the last panel with the curves. Left of the vertical line motions die out, right of it they grow. Off the horizontal axis they oscillate.

Two rules can be read from the quadratic equation. The product of the two $\lambda$ is $k/m$ and their sum $-c/m$. If $k$ is negative, the product is negative and one $\lambda$ is positive, whatever the damping. So friction alone never saves a ball on a hill; at best it rolls down slowly. And for $k > 0$ both real parts are negative exactly if $c > 0$. A restoring force is necessary, but it is not enough.

Where could negative damping come from? Multiply the equation by $\dot x$, and it becomes an energy balance:

$$
\frac{d}{dt}\left(\tfrac12m\dot x^2 + \tfrac12kx^2\right) = -c\dot x^2
$$

A positive $c$ takes energy out. A negative one puts it in, and there must be a source. For an iced cable that gallops in the wind, or a wing in flutter, it is the [moving air](../../fluid_loading/flow_induced_vibrations.md). For the *Enterprise* it was the control system.

## Measuring Stability

A record of a free oscillation is enough to find its damping. Successive peaks have the ratio $e^{\delta}$, with the **logarithmic decrement**

$$
\delta = \ln \frac{x_n}{x_{n+1}} = \frac{2\pi\zeta}{\sqrt{1 - \zeta^2}}
$$

Suppose the peaks are 10, 5.3 and 2.8 mm. Then $\delta = \ln(10/5.3) = 0.635$, and $\zeta \approx 0.635/2\pi = 0.10$. If they are 2.0 s apart, then $\sigma = -0.635/2.0 = -0.32$ s⁻¹, and the amplitude is halved every

$$
t_{1/2} = \frac{\ln2}{|\sigma|} = 2.2\ \text{s}
$$

For growing motions the same formula gives the time to double. It is the most useful number for a pilot, who has to know whether there is time to react.

## An Airplane as an Oscillator

When the nose of an airplane is disturbed, it swings back like a weathervane. [Airplane Stability and Control](airplane_stability.md#the-short-period) finds for a light aircraft at 55 m/s

```math
\ddot\alpha + 8.14\,\dot\alpha + 31.3\,\alpha = 0
```

for the angle of attack. Here $\omega_n = 5.59$ rad/s and $\zeta = 0.73$, a damped oscillation of the second kind, but one so well damped that hardly a swing can be seen. The spring depends on how far the centre of gravity lies in front of the neutral point. Moved behind it, the airplane becomes the fifth case. With the centre of gravity 2.2% of the chord too far back, one eigenvalue is $+0.11$ s⁻¹ and disturbances double in 6 s.

So much for the airplane alone. Now somebody takes the stick.

## The Late Pilot

Let the pilot watch the pitch angle $\theta$ and want a value $\theta_c$. The simplest pilot moves the elevator in proportion to the error. But seeing, deciding and moving take time, about 0.3 s:

$$
\delta_e(t) = K\left[\theta(t - 0.3\ \text{s}) - \theta_c\right]
$$

With this sign a nose that is too high brings the elevator down.

![Pitch angle and elevator for a pilot with a delay of 0.3 seconds and three gains](../../../../scripts/algorithms/airplane_longitudinal_modes/airplane_pilot_induced_oscillation.png)

The calm pilot, with $K = 0.57$, reaches the wanted $2^\circ$ in about a second. The nervous one uses twice that and gets an oscillation that never ends. Add another 10% and it grows, with peaks of $4^\circ$ at first and $11^\circ$ after ten seconds. Look at the elevator on the right. It works harder and harder, and does harm.

The reason lies in the timing. At a frequency $\omega$ a delay $\tau$ is a phase angle $\omega\tau$. The aircraft itself needs time to follow the elevator, so its pitch lags behind. When both lags together reach half a cycle, $180^\circ$, the pilot pushes exactly when he should pull. Here that happens at 4.62 rad/s, a period of 1.36 s. The delay alone contributes $4.62 \times 0.3 = 1.39$ rad, or $79^\circ$. If at this frequency a correction comes back as large as it was sent out, the oscillation sustains itself. This defines the critical gain, $K = 1.14$ here. The method is that of [frequency response](../../control_systems/frequency_response.md) and works for any loop.

A longer delay makes everything worse. At $\tau = 0.5$ s the critical gain falls to 0.90, at a frequency of 3.28 rad/s. In the *Enterprise* part of the delay was in the flight-control system, between stick and surface. The time lag was later reduced in its effect by a filter in the software, before the first flight to orbit.

The cure is to do less. A pilot who lets go of the stick opens the loop, and what remains is a well-damped airplane. This is hard to do close to the ground, which is where people try hardest and where such **pilot-induced oscillations** occur. Computers in control of other machines, from thermostats to power grids, meet the same limit (see [Stability Analysis](../../control_systems/stability_analysis.md)).

## When the Elevator Is Too Slow

There is a second, nastier variant. Up to now all equations were linear: a disturbance twice as large gives a motion twice as large, and a loop is either stable or not. A real elevator is moved by a hydraulic cylinder, and this has a top speed.

Take our aircraft with its centre of gravity 20% of the chord *behind* the neutral point. Left alone, it doubles any disturbance in 0.50 s. A computer measures the angle of attack and moves the elevator in proportion, so that the airplane behaves as the stable one did. But the elevator cannot move faster than $10^\circ$ per second.

![Angle of attack and elevator of an unstable airframe under computer control after a small and a large gust](../../../../scripts/algorithms/airplane_longitudinal_modes/airplane_rate_limit.png)

A gust of $4^\circ$ is mastered in a second. The dotted lines show how it would go with an infinitely fast elevator, and there is little difference. Then comes a gust of $9^\circ$. The computer wants $12.6^\circ$ of elevator at once, and would need 1.3 s to get them. Meanwhile the airplane tries to diverge. When it finally turns back, the elevator stands far on the wrong side and must first be brought home. Look at the sawtooth on the right: the elevator is always moving at full speed and always too late. The angle of attack swings to $-13^\circ$ and then past $25^\circ$, where a real wing would long have stalled.

Nothing in the linear analysis warned of this. The eigenvalues are those of the good airplane. Stability has become a question of size: small disturbances die out, large ones do not. Rate limiting played a part in the crash of the first JAS 39 Gripen prototype in 1989 and that of a YF-22 in 1992. A useful habit follows for any control system. Test it with the largest disturbance it must survive, not only with a small one.

A report of the US National Research Council (1997) sorts such events into three groups: linear ones like that of the late pilot, those in which a rate or position limit is reached, and those in which the control system itself switches its behaviour in the middle.

## Related Scripts

- [Static and Dynamic Stability Classification](../../../../scripts/plots/airplane_stability_classification/): the ball pictures, and the five motions with their eigenvalues.
- [Longitudinal Modes of a Light Aircraft](../../../../scripts/algorithms/airplane_longitudinal_modes/): the airplane with a late pilot, and the one with a slow elevator.

## Exercises

**Exercise 1.** A system has $m = 2$ kg, $k = 800$ N/m and $c = 8$ N s/m. Find $\omega_n$, $\zeta$ and $\omega_d$. After how many swings is the amplitude halved?

<details>
<summary>Answer</summary>

$\omega_n = \sqrt{400} = 20$ rad/s, $\zeta = 8/(2\sqrt{1600}) = 0.10$ and $\omega_d = 19.9$ rad/s. The decrement is $\delta = 0.2\pi/\sqrt{0.99} = 0.631$, and $\ln2/0.631 = 1.1$ swings.

</details>

**Exercise 2.** Which damping makes the system of Exercise 1 return as fast as possible without overshooting? What happens if the damping is doubled beyond that?

<details>
<summary>Answer</summary>

The root vanishes for $c = 2\sqrt{mk} = 80$ N s/m, with $\lambda = -20$ s⁻¹ twice. With 160 N s/m, $\lambda = -20(2 \pm \sqrt3) = -5.4$ and $-74.6$ s⁻¹. The slow one decides, and the return takes almost four times as long. More damping is not always faster.

</details>

**Exercise 3.** Wind gives the same system an effective damping of $c = -1$ N s/m. How long does the amplitude take to double? What will stop the growth in reality?

<details>
<summary>Answer</summary>

$\sigma = -c/(2m) = 0.25$ s⁻¹, so $\ln2/0.25 = 2.8$ s, about nine swings. In reality the forces of the wind do not grow in proportion for ever, or the damping of the structure increases with the amplitude. The motion then settles at some amplitude, a **limit cycle**. Or something breaks.

</details>

**Exercise 4.** A ball on top of a hill moves with $m = 1$ kg, $k = -4$ N/m. Find the time in which a small displacement doubles for $c = 0$ and for $c = 10$ N s/m. (Use only the growing root.)

<details>
<summary>Answer</summary>

For $c = 0$, $\lambda = 2$ s⁻¹ and the time is 0.35 s. For $c = 10$, $\lambda = -5 + \sqrt{25 + 4} = 0.385$ s⁻¹ and it is 1.8 s. The damping slows the fall and cannot prevent it.

</details>

**Exercise 5.** In a video conference the loudspeaker of one participant feeds into the microphone, and a howl at 400 Hz builds up. Describe this in the terms of this note. Why does turning down the volume help immediately?

<details>
<summary>Answer</summary>

Loudspeaker, air and microphone form a loop with a delay, just like pilot and airplane. At certain frequencies the sound returns in step with itself. If it also returns at least as strong as it was sent, the oscillation grows, until the amplifier reaches its limit and holds it at a constant loudness, a limit cycle. The volume is the gain. Below the critical gain each round is weaker than the last, and the howl dies out.

</details>

## References

- Rao, S. S., *Mechanical Vibrations*, 6th ed., Pearson, 2017.
- Den Hartog, J. P., *Mechanical Vibrations*, 4th ed., McGraw-Hill, 1956.
- Etkin, B., and Reid, L. D., *Dynamics of Flight: Stability and Control*, 3rd ed., Wiley, 1996.
- Nelson, R. C., *Flight Stability and Automatic Control*, 2nd ed., McGraw-Hill, 1998.
- National Research Council, *Aviation Safety and Pilot Control: Understanding and Preventing Unfavorable Pilot-Vehicle Interactions*, National Academy Press, 1997.
- McRuer, D. T., *Pilot-Induced Oscillations and Human Dynamic Behavior*, NASA CR-4683, 1995.
- Ogata, K., *Modern Control Engineering*, 5th ed., Prentice Hall, 2010.
