# Frequency Response

Hold a microphone too close to its loudspeaker and it howls. Nobody has made that sound. Some tiny noise at one particular pitch leaves the loudspeaker, enters the microphone, and is amplified back to exactly the size it had, just in time to join its own next wave. So it goes round for ever. Lower the volume a little and there is silence.

This gives a way to test any loop. Cut it open, send a wave in at one side of the cut, and look at what comes back at the other. If, at some frequency, the wave returns with the same size and in step, the closed loop can keep it going by itself. How close a loop comes to that is the best measure of its safety that control engineering has. The test needs no roots, works on measured data, and treats a delay as easily as anything else.

## Cutting the Tank Loop

A pump fills a tank of $A = 1$ m² while a machine draws off a steady flow. A sensor reports the level, and a controller speeds the pump up by $K_c = 10$ V for each metre that is missing. The pump gives 0.05 m³/s per volt after a lag of 2 s, and the sensor has a lag of 0.5 s. Going once around the loop multiplies a wave by

$$
L(s) = \frac{K}{s(2s + 1)(0.5s + 1)},
\qquad K = \frac{10 \times 0.05}{1} = 0.5\ \text{s}^{-1}
$$

In a second version of the plant the water needs one second to travel through a long pipe from the pump to the tank. A signal that arrives $T$ later keeps its size, so $L$ is only multiplied by $e^{-sT}$.

When a sine of the frequency $\omega$ has passed through a linear system for a while, a sine comes out. The factor between them is the transfer function at $s = j\omega$. Its magnitude is the ratio of the sizes, its angle is the shift.

![A slow and a fast sine sent through the opened tank loop with the delay](../../../scripts/algorithms/control_bode_nyquist/frequency_response_sines.png)

On the left, at 0.2 rad/s, the wave comes back 2.3 times larger and shifted by $129^\circ$. On the right, at 0.8 rad/s, it comes back at 0.31 of its size, shifted by $216^\circ$.

The loop subtracts the measured level from the reference, which turns every wave upside down once more. So the dangerous case is a shift of $180^\circ$ in $L$. If the wave has size 1 at that frequency, then $L = -1$, and the loop howls.

## Bode Plots

Two curves show everything: the magnitude of $L$ against frequency, and its angle. A product becomes a sum when we take logarithms, so the magnitude is drawn in decibels, $20\log_{10}|L|$. A factor of 10 is 20 dB and a factor of 2 is 6 dB. The parts of $L$ can then be added by eye:

| Factor | Magnitude | Angle |
| --- | --- | --- |
| gain $K$ | constant | $0^\circ$ |
| integrator $1/s$ | falls by 20 dB per decade, 0 dB at 1 rad/s | $-90^\circ$ |
| lag $1/(\tau s + 1)$ | flat up to $1/\tau$, then falls by 20 dB per decade | from 0 to $-90^\circ$, half-way at $1/\tau$ |
| second order | flat up to $\omega_n$, then falls by 40 dB per decade, with a peak at small $\zeta$ | from 0 to $-180^\circ$, half-way at $\omega_n$ |
| delay $e^{-sT}$ | flat | $-\omega T$ in radians, without end |

The straight lines of a lag are wrong by at most 3 dB, at the corner.

![Bode plot and Nyquist plot of the tank loop with and without the delay](../../../scripts/algorithms/control_bode_nyquist/control_bode_nyquist.png)

Look at the two curves on the left. Both loops have the same magnitude. Someone who measures only the sizes of the waves cannot see the pipe at all. The angle shows it, and the higher the frequency, the more. At 0.388 rad/s one second costs $22^\circ$; ten times faster it would cost $222^\circ$.

Without a delay, and with all poles and zeros on the left, the two curves are not independent. Where the magnitude falls steadily by 20 dB per decade, the angle is near $-90^\circ$, and near $-180^\circ$ where it falls by 40. Bode worked out this relation. It explains an old rule for a good loop: pass through 0 dB with a slope of 20 dB per decade.

## Two Margins

Two places on the plot show how far the loop is from $-1$.

Where the magnitude is 1, at the **gain crossover** $\omega_c$, the angle still has some way to go to $-180^\circ$. That distance is the **phase margin**. Where the angle is $-180^\circ$, the magnitude is still below 1. The factor by which it could grow is the **gain margin**.

For the tank without the delay the second point can be found by hand. The angle is $-90^\circ - \arctan 2\omega - \arctan 0.5\omega$. The two arctangents add up to $90^\circ$ when the product of their arguments is 1, so at $\omega = 1$ rad/s. There

$$
|L| = \frac{0.5}{1 \times \sqrt{5} \times \sqrt{1.25}} = 0.2
$$

The gain could be five times larger. The other margin needs a few trials for $|L| = 1$, which end at $\omega_c = 0.388$ rad/s.

|  | no delay | 1 s delay |
| --- | --- | --- |
| gain crossover (rad/s) | 0.388 | 0.388 |
| phase margin | $41^\circ$ | $19^\circ$ |
| gain margin | 5.0 (14 dB) | 1.53 (3.7 dB) |
| delay it could still bear (s) | 1.86 | 0.86 |

The last line follows from the phase margin: an extra delay turns the angle at the crossover by $\omega_c T$, so the loop can bear $T = 0.720/0.388 = 1.86$ s, with the margin in radians. After spending one second on the pipe, 0.86 s remain.

Usual demands are a gain margin of at least 2 and a phase margin of $45^\circ$ to $60^\circ$. The tank with the pipe meets neither.

## The Nyquist Plot

The right half of the last figure draws the same data in another way: each frequency gives one complex number $L(j\omega)$, a point in the plane, and the points form a curve. The red cross is $-1$. The margins are visible at once. The squares show where each curve enters the circle of radius 1, and their angle to the negative axis is the phase margin. The dots on the axis are at $-0.20$ and $-0.65$, the inverse of the gain margins.

Raising the gain blows the curve up like a balloon. When it touches the cross, the closed loop swings. When the cross has been swallowed, the loop is unstable. Nyquist made this exact in 1932. Follow the curve for all frequencies from $-\infty$ to $\infty$, and close it at zero, where an integrator makes it jump, with a large clockwise arc. Count how many times it goes clockwise around $-1$ and call this $N$. If $L$ itself has $P$ poles on the right, then the closed loop has

$$
Z = N + P
$$

poles on the right. It is stable when $Z = 0$.

The reason is a fact about complex functions. When $s$ walks once around the right half-plane, the angle of $1 + L(s)$ gains one full turn for every zero of that function inside and loses one for every pole. The zeros of $1 + L$ are the closed-loop poles, and its poles are those of $L$. Counting turns of $1 + L$ around 0 is the same as counting turns of $L$ around $-1$.

For the tank, $P = 0$ and neither curve goes round the cross, so both loops are stable. With the gain raised to 1.2 times the gain margin, the count gives $N = 2$, a pair of growing swings.

A warning is hidden in the formula. If the plant is unstable by itself, $P = 1$, then a curve that does not go around $-1$ means an *unstable* loop. It must go round once, counter-clockwise. Such a loop can also have a smallest gain, below which it falls over.

## What the Margins Feel Like

![How much feedback reduces or amplifies a disturbance at each frequency, and the level after a step of the set-point](../../../scripts/algorithms/control_bode_nyquist/control_sensitivity.png)

The left panel shows $|S| = 1/|1 + L|$, the factor by which the feedback changes a disturbance. (Its other meanings are in [Feedback Control](./feedback_control.md).) Slow disturbances are reduced to a few percent. Very fast ones pass as if there were no controller. In between, near the crossover, the curve rises above 1: there the feedback comes at the wrong moment and makes matters worse. The pipe raises the peak from 1.85 to 4.13.

This peak, called $M_s$, has a simple meaning on the Nyquist plot. The distance of the curve from the cross is $|1 + L|$, so the closest approach is $1/M_s$: 0.54 without the pipe and 0.24 with it. One number covers both margins, and values between 1.4 and 2 are thought good.

On the right is the result in the tank. After a step of 1 m, the short loop overshoots by 29%, the one with the pipe by 65% and swings for a minute.

There is a rule for this. For a loop whose closed form is of second order, the phase margin depends only on the damping ratio, and up to about $65^\circ$

$$
\zeta \approx \frac{\text{phase margin in degrees}}{100}
$$

For the tank, $41^\circ$ gives $\zeta = 0.41$ and an overshoot of 24%, against the true 29%. For $19^\circ$ it predicts 54% against 65%. It is a guide, not a proof. The crossover sets the speed: with $\zeta$ between 0.3 and 0.7 the rise time is 1.2 to $1.4/\omega_c$.

## Shaping a Loop

Good loops look alike on the Bode plot. At low frequencies $|L|$ is large, so slow disturbances are suppressed; an integrator makes it infinite at zero. At high frequencies $|L|$ is small, so that noise and everything we did not model stay out. In between it crosses 0 dB once, gently, over about a decade. All methods of the next two notes push the curve towards this shape.

There are limits that no controller can lift. A delay costs $\omega_c T$ of phase. To keep $45^\circ$ in a loop that has already used $90^\circ$ for its slope, $\omega_c T$ must stay below $\pi/4$, so the crossover cannot be higher than about $0.8/T$. With one second of pipe the tank will never react faster than in a second or two.

And there is a law of conservation, found by Bode. For a stable $L$ that falls off with at least two more poles than zeros,

```math
\int_0^\infty \ln|S(j\omega)|\, d\omega = 0
```

Every bit of suppression at low frequencies is paid for with amplification somewhere else. Push the curve of $|S|$ down on the left and it bulges on the right, like a waterbed. A good design makes the bulge wide and flat.

All this holds for a linear loop. A pump that has reached its full speed gives waves that are no longer sines, and the plot no longer describes them.

## Related Scripts

- [Bode and Nyquist Margins](../../../scripts/algorithms/control_bode_nyquist/): computes the plots, margins, encirclements, sensitivities and step responses of the tank loop with and without the delay.
- [Second-Order Step Response](../../../scripts/algorithms/control_second_order_response/): step responses against the damping ratio.

## Exercises

**Exercise 1.** Find the crossover and both margins of $L = 10/[s(s + 1)]$. What overshoot do you expect?

<details>
<summary>Answer</summary>

$\omega\sqrt{\omega^2 + 1} = 10$ gives $\omega^2 = 9.51$ and $\omega_c = 3.08$ rad/s. The phase margin is $90^\circ - \arctan 3.08 = 18.0^\circ$. The angle reaches $-180^\circ$ only at infinity, so the gain margin is infinite. This loop is never unstable, but at $\zeta \approx 0.18$ it overshoots by some 56% (exactly 60%).

</details>

**Exercise 2.** The amplifier of Exercise 1 has a further lag of 0.1 s. Find the gain margin, and the delay that would make the loop swing.

<details>
<summary>Answer</summary>

$\arctan\omega + \arctan 0.1\omega = 90^\circ$ at $\omega = \sqrt{10} = 3.16$ rad/s, where $|L| = 10/(3.162 \times \sqrt{11} \times \sqrt{1.1}) = 0.909$. The gain margin is 1.10. The crossover is at 3.01 rad/s with the phase margin $90^\circ - 71.6^\circ - 16.8^\circ = 1.6^\circ$, so $0.028/3.01 = 0.009$ s of delay is enough. A harmless-looking lag has used up all the reserve.

</details>

**Exercise 3.** A plant has one unstable pole. Is the closed loop stable if the Nyquist curve goes around $-1$ (a) once counter-clockwise, (b) not at all, (c) once clockwise?

<details>
<summary>Answer</summary>

$Z = N + 1$. (a) $N = -1$, $Z = 0$, stable. (b) $Z = 1$, unstable. (c) $Z = 2$, unstable.

</details>

**Exercise 4.** Which controller gain gives the tank with the pipe a phase margin of $45^\circ$? What does it cost?

<details>
<summary>Answer</summary>

The gain does not change the angle. First find where the angle is $-135^\circ$:

```math
\arctan 2\omega + \arctan 0.5\omega + \omega = \frac{\pi}{4} \quad \implies \quad \omega = 0.233\ \text{rad/s}
```

This has to become the crossover, so $K = 0.233\sqrt{1 + 4 \times 0.233^2}\sqrt{1 + 0.25 \times 0.233^2} = 0.259$ s⁻¹, or $K_c = 5.2$ V/m. The gain margin grows from 1.53 to 2.96. The loop is slower by the factor $0.388/0.233 = 1.7$.

</details>

**Exercise 5.** The microphone howls at 850 Hz when it is 2 m from the loudspeaker. Take the electronics as instantaneous and the speed of sound as 340 m/s. Which other pitches could howl instead? Why is one chosen?

<details>
<summary>Answer</summary>

The sound needs $2/340 = 5.88$ ms. It returns in step when this is a whole number of periods, so at multiples of 170 Hz. 850 Hz is the fifth. Among all these, the howl comes at the one where microphone, loudspeaker and room together give the largest amplification, because it is the first to reach the size 1 when the volume is turned up.

</details>

## References

- G. F. Franklin, J. D. Powell, A. Emami-Naeini, *Feedback Control of Dynamic Systems*, 8th ed., Pearson, 2019.
- K. Ogata, *Modern Control Engineering*, 5th ed., Prentice Hall, 2010.
- N. S. Nise, *Control Systems Engineering*, 8th ed., Wiley, 2019.
- K. J. Åström, R. M. Murray, *Feedback Systems: An Introduction for Scientists and Engineers*, Princeton University Press, 2008.
- S. Skogestad, I. Postlethwaite, *Multivariable Feedback Control: Analysis and Design*, 2nd ed., Wiley, 2005.
- H. W. Bode, *Network Analysis and Feedback Amplifier Design*, Van Nostrand, 1945.
- H. Nyquist, "Regeneration theory", *Bell System Technical Journal*, 11(1), 126–147, 1932.
