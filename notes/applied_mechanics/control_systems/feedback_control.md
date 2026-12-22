# Feedback Control

In the 1920s a telephone call across the United States had to pass through many amplifiers in a row, and each of them drifted. A valve aged, a battery sagged, and its gain changed by a few percent. After dozens of stages the voices were either too faint or distorted beyond use. Harold Black, at Bell Laboratories, had tried for years to build a better amplifier. In 1927 he tried something odd: he made one with a hundred times more gain than he needed, and threw the surplus away by feeding part of the output back to the input, with the sign reversed.

The result hardly drifted at all. This note explains why, and then what the same idea does for tanks and motors. It finds out which errors feedback removes and which it cannot, and ends with two networks that repair a loop when turning the gain is not enough.

## Black's Bargain

An amplifier multiplies its input by $A$. A fraction $H$ of the output is subtracted from the incoming signal, so $y = A(r - Hy)$, and

$$
\frac{y}{r} = \frac{A}{1 + AH}
$$

If $AH$ is much larger than 1, this is nearly $1/H$, and $A$ has dropped out. The gain is then set by the fraction $H$, two resistors that do not age.

Take $`A = 10\,000`$ and $H = 0.01$. The gain is 99.0. Now let the valves lose half of their strength, $A = 5000$. The gain becomes 98.0. The amplifier has changed by 50% and its user sees 1%.

![Gain with feedback against the gain of the amplifier inside](../../../scripts/algorithms/control_bode_nyquist/amplifier_feedback.png)

Follow the blue curve from the right. As long as the amplifier has gain to spare, the curve is flat. When the amplifier falls below a few hundred, the curve bends down and joins the dashed line: nothing is left to trade. The aqua line, with a tenth of the output fed back, stays flat longer and lies lower.

The bargain can be put into one formula. For a small change,

$$
\frac{\text{relative change of the whole}}{\text{relative change of } A} = \frac{1}{1 + AH} = S
$$

This $S$ is called the **sensitivity**, and $L = AH$, the gain once around the loop, decides it. Note what does not get better: an error in $H$ passes to the output in full. Feedback can only be as good as its measurement.

## Three Things Enter a Loop

A controller $C$ drives a plant $G$. Besides the reference $r$ there is a disturbance $d$, added at the input of the plant, and noise $n$, added to the measurement. With $L = CG$, going around the loop once gives the output

```math
Y = \underbrace{\frac{L}{1 + L}}_{T} R + \frac{G}{1 + L}\, D - \frac{L}{1 + L}\, N
```

Where $L$ is large the output follows the reference and the disturbance is divided by about $L$. But look at the last term. The noise has the same factor $T$ as the reference. The loop cannot tell a true change of the level from a lie of the sensor, and it follows both.

This is not a flaw of a particular controller, because

$$
S + T = 1
$$

at every frequency. The way out is that references and disturbances are mostly slow and noise is mostly fast. So one makes $L$ large at low frequencies and small at high ones, and the art lies in the passage between them. [Frequency Response](./frequency_response.md) shows what can go wrong there.

## What Is Left in the End

A tank of 1 m² is filled by a pump under proportional control, $K_c = 10$ V/m, with a pump gain of 0.05 m³/s per volt. Someone opens a tap and draws 5 L/s more. For the level to come to rest, the pump has to deliver these 5 L/s as well. A proportional controller only runs the pump faster if there is an error, so an error must stay:

$$
e = \frac{0.005}{10 \times 0.05} = 0.010\ \text{m}
$$

![Level and pump flow after a tap is opened, with proportional and proportional-integral control](../../../scripts/algorithms/control_bode_nyquist/tank_draw_off.png)

The right panel shows that both controllers end at the same pump flow. They must. The left panel shows what it costs. The proportional one pays with a lasting 10 mm. The other also adds up the error over time, with an integral time of 20 s, and after a minute or two the level is back. Its integral has become the command that the pump needs, and it can hold this command with no error at all.

It is tempting to say that the tank itself is an integrator, so there should be no error. For a new *reference* that is true: a level that rests at the new value needs no extra flow. For a disturbance at the input of the plant it is false. The integrator has to sit before the place where the disturbance enters, in the controller.

Following a moving reference works by the same count. Let $L$ have $N$ integrators. For slow signals $L$ is then $K_N/s^N$, and $E = R/(1 + L)$ gives in the long run:

| Reference | no integrator | one | two |
| --- | --- | --- | --- |
| step of 1 | $1/(1 + K_0)$ | 0 | 0 |
| ramp, 1 per second | grows | $1/K_1$ | 0 |
| parabola, $t^2/2$ | grows | grows | $1/K_2$ |

An antenna driven by $L = 50/[s(s + 5)]$ has $K_1 = 10$ s⁻¹. If it follows a satellite at 3 degrees per second, it points 0.3 degrees behind, always. A second integrator would close the gap. But each integrator turns the angle of $L$ by another $-90^\circ$, and so brings the loop closer to instability. All these results assume that the loop is stable; for an unstable one the formulas give the same neat numbers, and they mean nothing.

## When the Gain Is Not Enough

A positioning motor has $G = 4/[s(s + 2)]$. It is to follow a ramp of one degree per second with an error of at most 0.05 degrees, so $K_1 = 20$ s⁻¹ is needed. $K_1 = 2K_c$, hence $K_c = 10$.

With this gain the loop crosses $|L| = 1$ at 6.17 rad/s, where the phase margin is only $90^\circ - \arctan(6.17/2) = 18^\circ$. The step response overshoots by 60%. A smaller gain would calm it, and lose the accuracy. We need a controller that treats slow and fast signals differently.

### Lead

The first way is to repair the angle where the loop crosses. The network

$$
C = K_c \frac{T s + 1}{\alpha T s + 1},
\qquad \alpha < 1
$$

does nothing to slow signals and turns the angle forward in a band between $1/T$ and $1/(\alpha T)$. It is largest in the middle, at $1/(T\sqrt{\alpha})$, and there it is $\phi$ with

$$
\sin\phi = \frac{1 - \alpha}{1 + \alpha}
$$

We want $45^\circ$ and have $18^\circ$. The network also raises the gain, by $1/\sqrt{\alpha}$ in the middle, which moves the crossover to a frequency where the motor is worse. So we ask for $12^\circ$ more than what is missing:

1. $\phi = 45^\circ - 18^\circ + 12^\circ = 39^\circ$, which gives $\alpha = (1 - \sin 39^\circ)/(1 + \sin 39^\circ) = 0.227$.
2. The new crossover is where the old loop has the gain $\sqrt{\alpha} = 0.477$: $\omega = 9.05$ rad/s.
3. The middle of the band goes there: $T = 1/(9.05 \times 0.477) = 0.232$ s.

The new phase margin is $51^\circ$.

### Lag

The second way is to lower the gain for fast signals only, so that the loop crosses earlier, where the motor alone has enough margin:

$$
C = K_c \frac{T s + 1}{\beta T s + 1},
\qquad \beta > 1
$$

The motor's angle leaves $50^\circ$ (the wanted $45^\circ$ and $5^\circ$ for the network) at $\omega = 2\tan 40^\circ = 1.68$ rad/s. There the loop gain is 9.1, so $\beta = 9.1$ brings it down to 1. The network itself turns the angle backwards in its own band, so that band is placed well below, with $1/T$ a tenth of the crossover: $T = 6.0$ s.

![Phase of the three loops with their margins, and their step responses](../../../scripts/algorithms/control_bode_nyquist/lead_lag_design.png)

All three loops have the same accuracy on a ramp. The dots in the left panel sit at the three crossovers. The lead has moved its dot to the right and lifted the curve under it. The lag has moved its dot to the left along the old curve.

|  | gain only | lead | lag |
| --- | --- | --- | --- |
| crossover (rad/s) | 6.17 | 9.05 | 1.68 |
| phase margin | $18^\circ$ | $51^\circ$ | $45^\circ$ |
| overshoot of a step | 60% | 21% | 27% |
| settling time (s) | 3.7 | 0.62 | 7.1 |

The lead seems the clear winner. Its price is not in the table. For fast signals it multiplies by $K_c/\alpha = 44$ instead of 10, so the motor receives more than four times the sensor noise, and larger jumps than it may be able to follow. That is why $\alpha$ is rarely chosen below 0.05 to 0.1. The lag is quiet and slow, with a long tail: the integral part of a PI controller behaves the same way. A PID controller is a lag and a lead in one box, and [PID Controllers](./pid_controllers.md) are the usual way to buy both.

## What Feedback Cannot Do

It cannot act before an error exists. If a disturbance can be measured, it is better to act on it directly, as the cook does who turns up the flame before putting in the cold potatoes. This is called feedforward. It needs a model, and feedback then has only the model's error to clean up.

It cannot correct what it does not measure, as we saw with $H$. It cannot work with an actuator that is at its limit. And it cannot be made faster without end, because every real plant has a delay somewhere or a lag nobody modelled, and the margins of the note before vanish one after the other. Black's first amplifiers, too, had the habit of bursting into song. Nyquist's criterion was found at the same laboratory a few years later to explain when they would.

## Related Scripts

- [Bode and Nyquist Margins](../../../scripts/algorithms/control_bode_nyquist/): computes the amplifier, the draw-off from the tank, and the lead and lag designs of this note.
- [PID Tuning and Windup](../../../scripts/algorithms/control_pid_tuning/): the controller that combines both networks.
- [Root Locus and Routh–Hurwitz](../../../scripts/algorithms/control_root_locus/): computes the root locus of a third-order position servo by sweeping the gain, marks the asymptotes, breakaway point and damping-ratio design point, and checks that the gain where the locus crosses the imaginary axis equals the Routh–Hurwitz critical gain.

## Exercises

**Exercise 1.** An amplifier may drift between 2000 and 8000. Which feedback fraction gives a gain near 50, and how much does it still vary?

<details>
<summary>Answer</summary>

$H = 1/50 = 0.02$. The gain is $2000/41 = 48.8$ at the low end and $8000/161 = 49.7$ at the high end. A change by a factor of 4 has become 1.9%.

</details>

**Exercise 2.** The output of a loop is measured by a sensor that reads 2% too much. The loop gain is 200. Where does the output settle for a reference of 100?

<details>
<summary>Answer</summary>

$H = 1.02$, and with $CG = 200$ the output is $200 \times 100/(1 + 204) = 97.56$. The sensor error costs 2% and the finite gain 0.5%. More gain can remove only the second.

</details>

**Exercise 3.** The loop $L = 20/[(s + 2)(s + 5)]$ gets a reference step. What error remains? An integrator is added, $C = 1/s$. Is the result what you hoped for?

<details>
<summary>Answer</summary>

$L(0) = 2$, so the error is $1/3$. With the integrator the error would be zero, but the characteristic equation is $s^3 + 7s^2 + 10s + 20 = 0$. It is stable, since $7 \times 10 > 20$, with a gain margin of 3.5. The slow pair of roots is at $-0.56 \pm 1.76j$, a damping ratio of 0.30: accurate now, and rather lively.

</details>

**Exercise 4.** A lead network has $\alpha = 0.1$ and $T = 0.5$ s. Find its largest phase lead, where it occurs, and its gain there and at high frequency.

<details>
<summary>Answer</summary>

$\sin\phi = 0.9/1.1$ gives $\phi = 54.9^\circ$ at $1/(0.5\sqrt{0.1}) = 6.32$ rad/s. The gain there is $\sqrt{10} = 3.16$, or 10 dB, and 10 at high frequency.

</details>

**Exercise 5.** How much phase does the lag network of the servo cost at the crossover? Was the allowance of $5^\circ$ right?

<details>
<summary>Answer</summary>

At the crossover $\omega T = 10$ and $\omega\beta T = 91$. The angle is $\arctan 10 - \arctan 91 = 84.3^\circ - 89.4^\circ = -5.1^\circ$. So the margin is $50^\circ - 5.1^\circ = 44.9^\circ$. A zero a decade below the crossover always costs a little under $6^\circ$.

</details>

## References

- H. S. Black, "Stabilized feedback amplifiers", *Bell System Technical Journal*, 13(1), 1–18, 1934.
- K. Ogata, *Modern Control Engineering*, 5th ed., Prentice Hall, 2010.
- G. F. Franklin, J. D. Powell, A. Emami-Naeini, *Feedback Control of Dynamic Systems*, 8th ed., Pearson, 2019.
- N. S. Nise, *Control Systems Engineering*, 8th ed., Wiley, 2019.
- K. J. Åström, R. M. Murray, *Feedback Systems: An Introduction for Scientists and Engineers*, Princeton University Press, 2008.
- S. Skogestad, I. Postlethwaite, *Multivariable Feedback Control: Analysis and Design*, 2nd ed., Wiley, 2005.
