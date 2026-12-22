# PID Controllers

You stand under a shower that is too cold and turn the tap towards hot. Nothing happens, because the warm water still has to come up the pipe. You turn further. Then it arrives, and it scalds you, and you turn back too far.

After a few such mornings you have learned what a PID controller does. You turn in proportion to how wrong the water feels. If it stays a little too cool for a long time, you add a bit more. And if it is warming up quickly, you stop turning before it is right. These are the present, the past and the future of the error, and three numbers say how much weight each of them gets. Most of the controllers in the world consist of nothing else, and many use only the first two.

This note tries the three terms one by one on a heated stream of water, finds good values for the numbers, and then looks at two things the formula does not mention: the heater has a limit, and the sensor has noise.

## The Stream and the Formula

Water flows through an electric heater. For each kilowatt more it gets $K = 2$ degrees warmer, with a time constant of $\tau = 10$ s, as derived in [System Modeling](./system_modeling.md). The thermometer sits further down the pipe, so everything is seen $\theta = 3$ s late:

$$
G(s) = \frac{K e^{-\theta s}}{\tau s + 1}
$$

Very many plants respond to a step roughly like this, which is why the model is so common. The controller sets the heater power $u$ from the error $e = r - y$:

```math
u = K_c\left(e + \frac{1}{T_i}\int_0^t e\,dt' + T_d \frac{de}{dt}\right)
```

The **gain** $K_c$ is in kilowatts per degree. The **integral time** $T_i$ and the **derivative time** $T_d$ are in seconds. After a sudden constant error, $T_i$ is the time the integral needs to repeat what the proportional term did at once.

## One Term at a Time

We ask for one degree more.

![Temperature after a step of the set-point: proportional control at three gains, and P, PI and PID control](../../../scripts/algorithms/control_pid_tuning/pid_actions.png)

The left panel shows proportional control alone. With $K_c = 0.5$ the temperature creeps up to half a degree and stops. In the end $y = K K_c e$, so the error left over is

$$
e = \frac{1}{1 + K K_c}
$$

which is 50% here. A gain of 1.5 leaves 25%. A gain of 2.8 would leave 15%, but there the loop hardly stops swinging. The limit is at the **ultimate gain** $K_u = 2.95$ kW/K, where the loop swings for ever with the **ultimate period** $T_u = 10.8$ s. (Both come from the condition that the total phase is $180^\circ$, $\arctan\omega\tau + \omega\theta = \pi$; see [Frequency Response](./frequency_response.md).) So P alone is either inexact or nervous.

The right panel keeps $K_c = 1.5$ and adds the other two. The integral term lets no error rest: as long as one is left, its sum goes on changing. The orange curve ends at exactly one degree. But the sum was collected during the approach and takes time to come down again, and the overshoot is now 40%. The derivative term sees the temperature rushing up and takes power away before it has arrived. This is the violet curve, with 14%.

| More of | speed | overshoot | error left | margin |
| --- | --- | --- | --- | --- |
| $K_c$ | faster | more | smaller | less |
| integral ($1/T_i$) | a little faster | more | none | less |
| derivative ($T_d$), up to a point | hardly changes | less | unchanged | more |

The derivative helps only up to a point. It looks ahead by extending the present trend, and a trend three seconds old says little if the plant is mostly delay.

## Finding the Numbers

### Ziegler and Nichols, 1942

The oldest rules need one experiment. Either make a step in the power with the controller off, and read $K$, $\tau$ and $\theta$ from the record. Or, with P control only, raise the gain until the loop just keeps swinging, and note $K_u$ and $T_u$.

|  | from the step: $K_c$, $T_i$, $T_d$ | from the swing: $K_c$, $T_i$, $T_d$ |
| --- | --- | --- |
| P | $\tau/(K\theta)$ | $`0.5\,K_u`$ |
| PI | $`0.9\,\tau/(K\theta)`$, $`3.33\,\theta`$ | $`0.45\,K_u`$, $T_u/1.2$ |
| PID | $`1.2\,\tau/(K\theta)`$, $`2\,\theta`$, $`0.5\,\theta`$ | $`0.6\,K_u`$, $T_u/2$, $T_u/8$ |

The step rules give the stream $K_c = 1.2 \times 10/(2 \times 3) = 2.0$ kW/K, $T_i = 6$ s and $T_d = 1.5$ s.

Bringing a real plant to the edge of instability is a bad idea. A safer way is to replace the controller by a switch that turns the heater up or down by a fixed amount $d$, depending on the sign of the error. The loop then swings by itself, at nearly $T_u$, and with a size $a$ that one can choose through $d$. Then $K_u \approx 4d/(\pi a)$. For the stream, a simulated test with $d = 0.5$ kW gives $T_u = 10.6$ s and $K_u = 2.45$ kW/K. The period is right within 2%, the gain is 17% too low, because the formula treats the waves as sines and they are not. This error is on the safe side.

### SIMC, 2003

Ziegler and Nichols aimed at swings that shrink to a quarter each time. Today that counts as far too lively. Skogestad's rule asks first how fast the closed loop should be, with a time constant $\tau_c$, and works backwards. For our kind of plant it is a PI controller:

$$
K_c = \frac{\tau}{K(\tau_c + \theta)},
\qquad T_i = \min\left(\tau,\ 4(\tau_c + \theta)\right)
$$

There is one number to choose, and it means something. $\tau_c = \theta$ is a good default; larger values make the loop calmer and slower. With $\tau_c = 3$ s the stream gets $K_c = 10/(2 \times 6) = 0.833$ kW/K and $T_i = 10$ s.

### A Comparison

![Responses of the three tunings to a new set-point and to a loss of heater power](../../../scripts/algorithms/control_pid_tuning/control_pid_tuning.png)

On the left the set-point goes up by one degree. On the right the stream suddenly loses 0.5 kW, as if colder water came in.

|  | ZN step | ZN swing | SIMC |
| --- | --- | --- | --- |
| $K_c$ (kW/K), $T_i$, $T_d$ (s) | 2.00, 6.0, 1.5 | 1.77, 5.4, 1.35 | 0.83, 10, none |
| gain margin | 1.34 | 1.62 | 3.14 |
| overshoot, new set-point | 53% | 50% | 4% |
| settling time (s) | 28.7 | 22.6 | 18.2 |
| largest dip, lost power (K) | 0.27 | 0.28 | 0.39 |

The right panel is the case for Ziegler and Nichols: they were after quick recovery from disturbances, and they got it. The price is in the second row. A plant whose gain turns out a third higher than thought brings the first controller to the edge of instability. SIMC would bear three times the gain.

How long a disturbance is felt depends on one combination. In the end the integral alone must supply the lost power $\Delta u$, so $K_c/T_i$ times the integral of the error equals $\Delta u$:

```math
\int_0^\infty e\, dt = \frac{T_i}{K_c}\, \Delta u
```

For SIMC that is $12 \times 0.5 = 6$ K·s and for the first controller $3 \times 0.5 = 1.5$ K·s. Whoever wants quick recovery needs a small $T_i/K_c$, and has to find the margin for it elsewhere.

## Know Your Form

The same three numbers mean different things in different boxes. The formula above is the **ideal** form. Textbooks and software libraries often use the **parallel** form, $`K_p e + K_i\int e\,dt + K_d\,\dot{e}`$, with

$$
K_p = K_c,
\qquad K_i = \frac{K_c}{T_i},
\qquad K_d = K_c T_d
$$

Many process controllers use the **series** form $K_c'(1 + 1/(T_i's))(1 + T_d's)$, in which the derivative time also changes the other two:

$$
K_c = K_c'\left(1 + \frac{T_d'}{T_i'}\right),
\qquad T_i = T_i' + T_d',
\qquad T_d = \frac{T_i' T_d'}{T_i' + T_d'}
$$

Without derivative they agree. With it, tuning rules made for one form and typed into another give a different loop. Read the manual before typing.

## The Heater Has a Limit

One degree more needs 0.5 kW in the steady state. Suppose that the heater can give only 0.65 kW.

![Temperature and requested power with a limited heater, with and without anti-windup](../../../scripts/algorithms/control_pid_tuning/pid_windup.png)

This is the SIMC controller, which overshoots by 4% without a limit. Look at the red curve on the right. The controller asks for up to 1.08 kW and gets 0.65. The water warms more slowly than it would like, so an error persists, and the integral keeps growing. It is adding up a demand that nobody can meet. When the temperature reaches the set-point, the sum is far too large, and only a long time *above* the set-point brings it down. The overshoot is 15.4% and the response settles after 48 s. This is called **windup**, and it is the most common way for a well-tuned controller to misbehave.

The cure is to tell the integral what the actuator really does. In **back-calculation** the difference between the power given and the power asked for is fed into the integral:

```math
\frac{dI}{dt} = \frac{K_c}{T_i}\, e +
\frac{1}{T_t}\left(u_{\text{given}} - u_{\text{asked}}\right)
```

As soon as the heater is at its limit, the second term pulls the integral back, with the time constant $T_t$. Half of $T_i$ is used here. The blue curves have no overshoot and settle after 31 s. A simpler cure is to stop integrating while the actuator is at its limit. Every controller with an integral needs one or the other.

## The Sensor Has Noise

The derivative of a signal that jitters is large, however small the jitter. So a real derivative term is filtered:

$$
\frac{K_c T_d s}{1 + (T_d/N)s}
$$

Slow changes pass as before. For fast ones the gain stops at $N K_c$. Values of $N$ from 5 to 20 are usual.

![Requested heater power with sensor noise, for a weak and a strong derivative filter](../../../scripts/algorithms/control_pid_tuning/pid_noise.png)

The thermometer has a synthetic noise of 0.01 K here, and is read ten times per second. With $N = 100$ the power jumps about by 0.33 kW, two thirds of what the heater delivers. With $N = 5$ it is 0.08 kW. In both runs the *temperature* looks smooth, because the water evens it out. The relay that switches the heater does not think so. This is the reason why most loops leave the derivative out. It pays where the noise is small and the plant would swing without it, as in motors that position something.

Two more touches belong to a good controller. The derivative acts on the measurement and not on the error, since a jump of the set-point would otherwise give an infinite kick. And the proportional term may use only a part of the set-point, $K_c(br - y)$ with $b$ of 0.5, say. That calms the response to a new set-point and leaves the recovery from disturbances as it was.

## In a Computer

A digital controller reads, computes and writes once every $T_s$ seconds. This is the one behind the figures:

```python
def pid_step(state, r, y, kc, ti, td, n, t_track, ts, u_min, u_max):
    """One sample of a PID with filtered derivative on y and back-calculation."""
    e = r - y
    tf = td / n
    state["d"] = (tf * state["d"] - kc * td * (y - state["y_prev"])) / (tf + ts)
    u = kc * e + state["i"] + state["d"]
    u_sat = min(max(u, u_min), u_max)
    state["i"] += kc * ts / ti * e + ts / t_track * (u_sat - u)
    state["y_prev"] = y
    return u_sat
```

Between two samples the output stands still, which acts like an extra delay of about $T_s/2$. If the shortest thing that matters in the loop takes three seconds, a sample every 0.1 s does no harm and one every 3 s does.

## How Far the Rules Reach

The tuning rules assume a plant that rises smoothly to a new value. For a plant that is mostly delay, no PID is fast. A plant with a weakly damped resonance needs that resonance dealt with first. And an unstable plant cannot even be tested with a step.

In all these cases the three terms may still do the job, but the numbers must come from a model. The cruise control of the [introduction](./intro.md) is an example. With the car $m\dot{v} + bv = F$ and a PI controller the characteristic equation is

$$
m s^2 + (b + K_p)s + K_i = 0
$$

Asking for $\omega_n = 0.5$ rad/s and $\zeta = 0.8$ gives $K_i = m\omega_n^2 = 300$ N/m and $K_p = 2\zeta\omega_n m - b = 940$ N per m/s. Two gains place two poles. A plant of higher order has more poles than the controller has knobs, and then the poles that are left over deserve a look.

## Related Scripts

- [PID Tuning and Windup](../../../scripts/algorithms/control_pid_tuning/): simulates the heated stream with all controllers of this note, the relay test, the limited heater and the noisy sensor.
- [Bode and Nyquist Margins](../../../scripts/algorithms/control_bode_nyquist/): margins and sensitivity of a loop with a delay.

## Exercises

**Exercise 1.** A library expects $K_p$, $K_i$ and $K_d$. What do you enter for the Ziegler–Nichols step tuning of the stream?

<details>
<summary>Answer</summary>

$K_p = 2.0$ kW/K, $K_i = 2.0/6 = 0.333$ kW/(K·s) and $K_d = 2.0 \times 1.5 = 3.0$ kW·s/K.

</details>

**Exercise 2.** The pipe is lengthened, so that the thermometer is 5 s late. Find the SIMC tuning with $\tau_c = \theta$, and the error integral after a loss of 0.5 kW.

<details>
<summary>Answer</summary>

$K_c = 10/(2 \times 10) = 0.5$ kW/K and $T_i = \min(10, 40) = 10$ s. The integral is $20 \times 0.5 = 10$ K·s instead of 6. The longer the delay, the more every disturbance is felt, whatever the tuning.

</details>

**Exercise 3.** A plant $1/[s(s + 1)(s + 3)]$ is to get a PID controller by the second Ziegler–Nichols table. Find $K_u$ and $T_u$ with Routh's criterion, and the settings.

<details>
<summary>Answer</summary>

With P control the characteristic equation is $s^3 + 4s^2 + 3s + K_c = 0$, so $K_u = 12$, and $4s^2 + 12 = 0$ gives $\omega = \sqrt{3}$ rad/s and $T_u = 3.63$ s. The table gives $K_c = 7.2$, $T_i = 1.81$ s and $T_d = 0.45$ s.

</details>

**Exercise 4.** Cohen and Coon (1953) proposed

```math
K_c = \frac{\tau}{K\theta}\left(\frac{4}{3} + \frac{\theta}{4\tau}\right), \qquad T_i = \theta\,\frac{32 + 6\theta/\tau}{13 + 8\theta/\tau}, \qquad T_d = \frac{4\theta}{11 + 2\theta/\tau}
```

Evaluate this for the stream. Would you use it?

<details>
<summary>Answer</summary>

With $\theta/\tau = 0.3$: $K_c = 1.667 \times 1.408 = 2.35$ kW/K, $T_i = 3 \times 33.8/15.4 = 6.58$ s and $T_d = 12/11.6 = 1.03$ s. The gain is 17% above that of Ziegler and Nichols, whose margin was already only 1.34. It is a starting point to be turned down.

</details>

**Exercise 5.** The plant $1/[s(s + 1)(s + 2)]$ gets a PID controller in parallel form. Show that no choice of gains can move all closed-loop poles far to the left.

<details>
<summary>Answer</summary>

The characteristic equation is

```math
s^4 + 3s^3 + (2 + K_d)s^2 + K_p s + K_i = 0
```

The coefficient of $s^3$ is minus the sum of the four poles, and no gain appears in it. The sum stays at $-3$, so the average real part is $-0.75$. Pushing two poles to the left pushes the others to the right. With $K_p = 4$, $K_i = 0.25$ and $K_d = 10$ they are at $-1.32 \pm 3.05j$, $-0.27$ and $-0.08$. The two slow ones lie almost on the zeros of the controller, at $-0.32$ and $-0.08$, so they are barely seen: a step overshoots by 16% and settles in 2.8 s, with a small slow tail.

</details>

## References

- K. J. Åström, T. Hägglund, *Advanced PID Control*, ISA, 2006.
- J. G. Ziegler, N. B. Nichols, "Optimum settings for automatic controllers", *Transactions of the ASME*, 64, 759–768, 1942.
- G. H. Cohen, G. A. Coon, "Theoretical consideration of retarded control", *Transactions of the ASME*, 75, 827–834, 1953.
- D. E. Rivera, M. Morari, S. Skogestad, "Internal model control. 4. PID controller design", *Industrial & Engineering Chemistry Process Design and Development*, 25(1), 252–265, 1986.
- S. Skogestad, "Simple analytic rules for model reduction and PID controller tuning", *Journal of Process Control*, 13(4), 291–309, 2003.
- K. Ogata, *Modern Control Engineering*, 5th ed., Prentice Hall, 2010.
- G. F. Franklin, J. D. Powell, A. Emami-Naeini, *Feedback Control of Dynamic Systems*, 8th ed., Pearson, 2019.
