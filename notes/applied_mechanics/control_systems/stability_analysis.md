# Stability Analysis

A small motor turns an antenna. A sensor reports the angle, the difference to the wanted angle is amplified, and the amplified difference drives the motor. The antenna turns to where it should point, but it takes its time. So you turn up the amplifier. It gets quicker. You turn it up further, and now it shoots past the mark, comes back, shoots past again. A little further still, and it no longer stops at all.

Nothing is broken. Every part does what it did before. The instability belongs to the loop, and the question of this note is how to know, before switching on, at which setting it begins.

## The Servo and Its Poles

From the amplifier input to the angle, the servo multiplies by

$$
L(s) = \frac{K}{s(s + 2)(s + 5)}
$$

The factor $1/s$ turns speed into angle, the motor needs about half a second to change its speed (the pole at $-2$ s⁻¹), and the amplifier 0.2 s (the pole at $-5$). $K$ collects all the gains, including the knob.

Closing the loop gives $Y/R = L/(1 + L)$. Its poles are where $1 + L = 0$, or

$$
s^3 + 7s^2 + 10s + K = 0
$$

Each root $s = \sigma + j\omega$ stands for a motion $e^{\sigma t}$ that swings at the rate $\omega$ and that the loop can make without any input. If every $\sigma$ is negative, all of them die out, and a bounded input can only cause a bounded output. If a single one is positive, the smallest disturbance starts a motion that grows. **A loop is stable when all roots of its characteristic equation lie to the left of the imaginary axis.** On the axis itself the swing neither grows nor dies, and an input with the same rhythm would pump it up.

## Watching the Poles Move

With $K = 0$ the roots are the poles of the parts: 0, $-2$ and $-5$. Turn the knob slowly, solve the cubic at every step, and draw a line behind each root. The picture is called the **root locus**.

![Paths of the three poles as the gain rises, and the largest real part against the gain](../../../scripts/algorithms/control_root_locus/control_root_locus.png)

In the left panel the roots from 0 and $-2$ run towards each other. They meet at $-0.88$ when $K = 4.06$, and from there on they are a complex pair: the servo has begun to swing. The pair bends to the right and crosses the axis at $\pm 3.16j$ when $K = 70$. The third root leaves to the left and is no trouble.

The right panel plots what matters most, the real part of the slowest root. Too small a gain is slow. The quickest decay comes just where the two roots meet. Then every increase costs stability.

![Step responses of the servo at four gains](../../../scripts/algorithms/control_root_locus/servo_step_responses.png)

These are the matching movements of the antenna. At $K = 4.06$ it arrives without a swing and settles in 6.8 s. At $K = 11.4$, where the pair has the damping ratio 0.5, it rises three times faster and overshoots by 15.7%. It settles in 5.8 s, close to the $4/0.714 = 5.6$ s expected from the real part of the pair, because the third root at $-5.57$ is nearly eight times farther left. At $K = 35$ it rings for 11 s. At $K = 70$ it swings for ever with a period of 2.0 s.

### Sketching It by Hand

A point $s$ lies on the locus if $L(s) = -1$ for some positive $K$. The angle of $L$ must then be $180^\circ$, and that alone decides where the lines can run:

1. Each branch starts at a pole of $L$ and ends at a zero of $L$, or at infinity.
2. A point on the real axis belongs to the locus if the number of real poles and zeros to its right is odd. For the servo that is between $-2$ and 0, and left of $-5$.
3. With $n$ poles and $m$ zeros, $n - m$ branches go to infinity, in directions that divide the full circle evenly: $\pm 60^\circ$ and $180^\circ$ for three. The directions start from the point $(\sum p_i - \sum z_i)/(n - m)$, here $-7/3$.
4. Branches meet on the real axis where $dK/ds = 0$. With $K = -(s^3 + 7s^2 + 10s)$ this gives $3s^2 + 14s + 10 = 0$, so $s = -0.880$ or $-3.786$. Only the first lies on the locus.

Rule 3 carries a lesson. If $L$ has three or more poles than zeros, some branches must end up on the right. Such a loop always becomes unstable at a high enough gain, and that includes nearly every real one, because every sensor and every amplifier adds a pole somewhere.

## Finding the Limit Without the Roots

Before computers, solving a cubic for many gains was a day's work. Routh found a way in 1877 to count the roots on the right without finding any. It is still the quickest way to a formula for the limit.

Write the coefficients of the polynomial alternately into two rows. Each further entry is computed from the two rows above it, by multiplying crosswise with the first column and dividing by the entry just above:

```math
\begin{array}{c|cc}
s^3 & 1 & 10 \\
s^2 & 7 & K \\
s^1 & (7 \times 10 - 1 \times K)/7 & 0 \\
s^0 & K &
\end{array}
```

The number of sign changes down the first column is the number of roots on the right. For $0 < K < 70$ all entries are positive and the servo is stable. At $K = 70$ the third row vanishes. Then the row above it holds the pair on the axis: $7s^2 + 70 = 0$, so $s = \pm j\sqrt{10}$, a swing at 3.16 rad/s. This is where the pair crossed in the figure.

For any cubic $s^3 + a_2 s^2 + a_1 s + a_0$ the test comes down to positive coefficients and

$$
a_2 a_1 > a_0
$$

Positive coefficients alone are enough only up to the second order. The polynomial $s^4 + 2s^3 + 3s^2 + 4s + 5$ looks harmless and has two roots on the right (Exercise 1).

Two special cases occur. If a first-column entry is zero but its row is not, put a small positive number $\varepsilon$ there and look at the signs as it shrinks. If a whole row is zero, some roots lie in mirror image about the origin, most often a pair on the axis. Replace the row by the derivative of the polynomial that the row above stands for, and go on.

The test can also ask for more than bare stability. To require that every motion dies at least as fast as $e^{-\sigma_0 t}$, shift the axis: put $s = \hat{s} - \sigma_0$ and test the polynomial in $\hat{s}$. For the servo and $\sigma_0 = 0.5$ s⁻¹ this gives

$$
\hat{s}^3 + 5.5\hat{s}^2 + 3.75\hat{s} + (K - 3.375)
$$

and so $3.375 < K < 24.0$. In the right panel of the first figure, that is the part of the curve below $-0.5$.

## The Pole That Was Cancelled

Suppose the plant itself is unstable, $P = 1/(s - 1)$, and someone has a clever idea. Give the controller a zero at the same place, $C = (s - 1)/(s + 1)$. The product is $1/(s + 1)$, the unstable pole has gone, and the closed loop is

$$
\frac{Y}{R} = \frac{PC}{1 + PC} = \frac{1}{s + 2}
$$

which could not look better.

![Response of a loop with a cancelled unstable pole, with and without a small disturbance](../../../scripts/algorithms/control_root_locus/cancelled_pole.png)

The dashed line is what this formula promises. The red line is the same loop with a disturbance of one thousandth of the reference at the input of the plant. For three seconds nothing can be seen. Then the output leaves, never to return: the deviation is 0.27 after 6 s and 5.4 after 9 s, twenty times larger every three seconds, as $e^t$ must be.

The pole has not gone. It has gone out of sight of the reference. For a disturbance $d$ at the plant input,

$$
\frac{Y}{D} = \frac{P}{1 + PC} = \frac{s + 1}{(s - 1)(s + 2)}
$$

and there it is. The controller cannot react to the growing motion, because its zero makes it blind to exactly that motion. In practice the zero would not even match the pole exactly.

A loop is **internally stable** if every signal in it stays bounded whatever enters at any place. To check it, look at the four functions $1/(1 + PC)$, $P/(1 + PC)$, $C/(1 + PC)$ and $PC/(1 + PC)$, before cancelling anything. An unstable plant must be stabilized by feedback that moves its pole. The controller $C = 3$ does it here: $s - 1 + 3 = 0$ puts the pole at $-2$.

## What the Test Does Not Say

The roots belong to a model. If the servo has a gain limit of 70 on paper, a forgotten sensor lag of 0.05 s lowers it to 53 (Exercise 4). So a stable loop needs room to spare. A usual demand is that the gain could be doubled, which allows $K = 35$ at most for our servo. The step response has already told us that 35 is not a pleasant setting.

A pure delay makes the characteristic equation $1 + L_0(s)e^{-sT} = 0$, which has infinitely many roots. Neither the root locus nor Routh's array can treat it exactly. [Frequency Response](./frequency_response.md) can.

And a real loop that turns unstable does not swing to infinity. The amplifier reaches its limit, and the swing stays at some finite size. This may look like stability on a screen, while it is wearing out the gears.

## Related Scripts

- [Root Locus and Routh–Hurwitz](../../../scripts/algorithms/control_root_locus/): follows the poles of the servo, finds the limit in two ways, and simulates the four gains and the cancelled pole.
- [Second-Order Step Response](../../../scripts/algorithms/control_second_order_response/): simulates the step response of the standard second-order system for a range of damping ratios, measures rise time, peak time, overshoot and settling time, and compares them with the closed-form formulas.

## Exercises

**Exercise 1.** How many roots of $s^4 + 2s^3 + 3s^2 + 4s + 5$ lie on the right?

<details>
<summary>Answer</summary>

```math
\begin{array}{c|ccc}
s^4 & 1 & 3 & 5 \\
s^3 & 2 & 4 & \\
s^2 & (6 - 4)/2 = 1 & 5 & \\
s^1 & (4 - 10)/1 = -6 & & \\
s^0 & 5 & &
\end{array}
```

The first column 1, 2, 1, $-6$, 5 changes sign twice, so two roots. They are $0.29 \pm 1.42j$.

</details>

**Exercise 2.** A loop has $L = K/[(s + 1)(s + 2)(s + 3)]$. Find the largest stable gain and the period of the swing there.

<details>
<summary>Answer</summary>

The characteristic equation is $s^3 + 6s^2 + 11s + 6 + K = 0$. The condition $6 \times 11 > 6 + K$ gives $K < 60$. At the limit $6s^2 + 66 = 0$, so $\omega = \sqrt{11} = 3.32$ rad/s and the period is 1.89 s.

</details>

**Exercise 3.** Sketch the root locus of $L = K(s + 4)/[s(s + 1)(s + 2)(s + 6)]$: which parts of the real axis belong to it, and where do the branches go for large $K$?

<details>
<summary>Answer</summary>

An odd number of poles and zeros lies to the right between $-1$ and 0, between $-4$ and $-2$, and left of $-6$. There are $4 - 1 = 3$ branches to infinity, at $\pm 60^\circ$ and $180^\circ$ from $(-9 + 4)/3 = -1.67$. The fourth ends at the zero, $-4$. Two branches go to the right, so the loop is unstable at high gain.

</details>

**Exercise 4.** The angle sensor of the servo of this note is slower than assumed and adds a factor $1/(0.05s + 1)$. Find the new critical gain.

<details>
<summary>Answer</summary>

The characteristic equation becomes $(0.05s + 1)(s^3 + 7s^2 + 10s) + K = 0$, or

```math
0.05s^4 + 1.35s^3 + 7.5s^2 + 10s + K = 0
```

The third row of the array starts with $(1.35 \times 7.5 - 0.05 \times 10)/1.35 = 7.130$, the fourth with $(7.130 \times 10 - 1.35K)/7.130$. It vanishes at $K = 52.8$. A lag of a twentieth of a second takes away a quarter of the usable gain.

</details>

**Exercise 5.** The plant $1/[s(s - 2)]$ is to be controlled with $C = K(s + z)$. For which $K$ and $z$ is the loop stable? Why does $C = K(s - 2)/(s + 5)$ not work?

<details>
<summary>Answer</summary>

The characteristic equation $s^2 - 2s + Ks + Kz = 0$ has two roots on the left when both coefficients are positive: $K > 2$ and $z > 0$. The rate term $Ks$ must be strong enough to beat the instability.

The second controller cancels the pole at 2. The reference sees $K/(s^2 + 5s + K)$, stable for all $K > 0$, but the response to a disturbance at the plant input is $(s + 5)/[(s - 2)(s^2 + 5s + K)]$, which grows as $e^{2t}$.

</details>

## References

- K. Ogata, *Modern Control Engineering*, 5th ed., Prentice Hall, 2010.
- N. S. Nise, *Control Systems Engineering*, 8th ed., Wiley, 2019.
- G. F. Franklin, J. D. Powell, A. Emami-Naeini, *Feedback Control of Dynamic Systems*, 8th ed., Pearson, 2019.
- K. J. Åström, R. M. Murray, *Feedback Systems: An Introduction for Scientists and Engineers*, Princeton University Press, 2008.
- E. J. Routh, *A Treatise on the Stability of a Given State of Motion*, Macmillan, 1877.
