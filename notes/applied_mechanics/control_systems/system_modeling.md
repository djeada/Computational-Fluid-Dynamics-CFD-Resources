# System Modeling

A water tank stands under a tap. The tap runs, a hole near the bottom drains, and the level has come to rest at one metre because as much goes out as comes in. Now open the tap by another tenth. How high will the water rise, and how long will it take?

Both answers are needed before anyone can build a controller for that tank, and both come out of one line: what enters minus what leaves is what stays. This note turns such balances into models that a controller can be designed with, for tanks, motors, heaters and springs. It looks at the two shapes of response that nearly all of them share, and it asks how far the tank may move before the simple model lies.

## The Tank

Let the tank have the cross-section $A$ and the level $h$. Water enters at the rate $q$. By [Bernoulli's equation](../../fluid_mechanics/inviscid_flow/bernoulli.md) it leaves at a rate proportional to $\sqrt{h}$. The volume $Ah$ changes by the difference:

$$
A \frac{dh}{dt} = q - k_v \sqrt{h}
$$

Take $A = 1$ m² and an inflow of 10 L/s that holds the level at $\bar{h} = 1$ m. This fixes the outlet, $k_v = 0.01$ in SI units.

The square root is a nuisance. With it, twice the disturbance does not have twice the effect, and none of the methods of the next notes apply. So replace the curve of the outflow by its tangent at the working point. A small change $\delta h$ of the level changes the outflow by $\delta h/R$, with

$$
\frac{1}{R} = \frac{k_v}{2\sqrt{\bar{h}}} = \frac{\bar{q}}{2\bar{h}},
\qquad R = \frac{2\bar{h}}{\bar{q}} = 200\ \text{s/m}^2
$$

and the balance for small changes becomes linear:

```math
A R\, \frac{d(\delta h)}{dt} + \delta h = R\, \delta q
```

Two numbers now describe the tank. The **gain** $R$ says that each extra litre per second raises the level by 0.2 m in the end. The **time constant** $\tau = AR = 200$ s says how long that takes. The solution for a sudden change of the inflow is

```math
\delta h = R\, \delta q \left(1 - e^{-t/\tau}\right)
```

After one time constant it has covered 63% of the way, after three 95%, after four 98%. For the extra tenth, 1 L/s, the level goes to 1.2 m and is at 1.126 m after 200 s.

![The outflow of the tank with its tangent, and the level after a small and a large change of the inflow](../../../scripts/algorithms/control_second_order_response/tank_linearization.png)

The left panel shows the curve and the tangent, the right one the level computed with each. For the extra tenth they can hardly be told apart: the exact end is 1.21 m. Now cut the inflow in half. The tangent says that the level falls by a full metre and the tank runs empty. The real level stops at 0.25 m, because the lower the water, the more slowly it leaves.

The working point matters as well. At 0.25 m the gain and the time constant are both half as large. A controller tuned at a full tank meets another machine when the tank is nearly empty.

Linearization works the same way for any set of equations $\dot{\mathbf{x}} = \mathbf{f}(\mathbf{x}, u)$. Find a working point where $\mathbf{f} = 0$, and take the slopes there:

```math
\delta\dot{\mathbf{x}} = \mathbf{A}\,\delta\mathbf{x} + \mathbf{B}\,\delta u,
\qquad \mathbf{A} = \frac{\partial\mathbf{f}}{\partial\mathbf{x}},
\qquad \mathbf{B} = \frac{\partial\mathbf{f}}{\partial u}
```

## The Same Equation in Other Clothes

A small room with a heater of power $P$ stores heat, $C\dot{T}$, and loses it through its walls, $(T - T_\infty)/R$. That is the tank again, with the heat capacity for the area and the temperature for the level. So is a capacitor that discharges through a resistor.

The heated water stream of [PID Controllers](./pid_controllers.md) is a third one. A flow of 0.12 kg/s passes a heater that holds about 1.2 kg of water, with a heat capacity of 5 kJ/K. The flow carries heat away at $\dot{m}c_p = 0.12 \times 4180 = 502$ W/K. So the gain is $1/502$ K/W, or 2 K per kilowatt, and the time constant is $5000/502 = 10$ s.

|  | Mechanical | Electrical | Fluid | Thermal |
| --- | --- | --- | --- | --- |
| What drives | force | voltage | pressure | temperature difference |
| What flows | velocity | current | volume flow | heat flow |
| Loses | damper $c$ | resistor $R$ | valve, pipe | wall $R$ |
| Stores by level | spring $1/k$ | capacitor $C$ | tank $A/(\rho g)$ | heat capacity $C$ |
| Stores by motion | mass $m$ | coil $L$ | moving water $\rho l/A$ | (none) |

The last row decides whether a system can swing. An oscillation passes energy back and forth between a store of one kind and a store of the other. Heat has only one kind, so no combination of walls and rooms ever oscillates by itself. When a room temperature swings, the thermostat does it.

Each store adds one variable that has to be known at the start, a **state**, and raises the order of the equation by one. Counting the stores is a good check on any model.

## Transfer Functions

A mass on a spring with a damper obeys $m\ddot{x} + c\dot{x} + kx = F$. Try an input that grows or decays as $e^{st}$. The output does the same, every derivative brings down a factor $s$, and the differential equation turns into a division:

$$
G(s) = \frac{X}{F} = \frac{1}{ms^2 + cs + k}
$$

This ratio is the **transfer function**. The Laplace transform says the same in a way that holds for any input, provided the system starts at rest. For the tank it is $R/(\tau s + 1)$. The gain in the steady state is $G(0)$.

The values of $s$ where the denominator vanishes are the **poles**. There an output needs no input, so $e^{st}$ with $s$ a pole is a motion the system makes by itself. A real pole at $-1/\tau$ is a decay with that time constant. A pair of complex poles is a decaying swing. A pole with a positive real part is a growth. The zeros of the numerator create no motions of their own, but they weigh the ones that exist. A positive real zero makes the output start in the wrong direction, as the height of an aircraft does when the elevator is pulled.

### A Motor

Transfer functions show their worth when parts are coupled. A DC motor has a winding with resistance $R_a$ and inductance $L_a$, and a rotor with inertia $J$ and friction $b$. The current makes a torque $K i$, and the turning rotor makes a voltage $K\omega$ that opposes the current:

```math
(L_a s + R_a)\, i + K\omega = v,
\qquad (Js + b)\, \omega = K i
```

Eliminate the current, and integrate the speed once ($1/s$) to get the shaft angle:

$$
\frac{\Theta}{V} = \frac{K}{s\left[(L_a s + R_a)(Js + b) + K^2\right]}
$$

With $R_a = 2$ Ω, $L_a = 0.5$ H, $K = 0.1$ N·m/A, $J = 0.01$ kg·m² and $b = 0.1$ N·m·s this is $20/[s(s^2 + 14s + 42)]$, with poles at 0, $-4.35$ and $-9.65$ s⁻¹. The pole at zero means that a constant voltage makes the angle grow without end. A motor turns.

### Joining Blocks

Two blocks in series multiply, two in parallel add. A block $G$ whose output is fed back through $H$ and subtracted from its input gives $Y = G(R - HY)$, so

$$
\frac{Y}{R} = \frac{G}{1 + GH}
$$

These three rules, used from the inside outwards, reduce most diagrams. (For many loops that share blocks there is Mason's rule, which can be found in the books below. Solving the linear equations is usually as quick.)

## Two Stores: the Second-Order Response

Divide the equation of the mass on the spring by $m$, and write it for an output that ends at 1:

$$
G(s) = \frac{\omega_n^2}{s^2 + 2\zeta\omega_n s + \omega_n^2},
\qquad \omega_n = \sqrt{\frac{k}{m}},
\qquad \zeta = \frac{c}{2\sqrt{km}}
$$

For $\zeta < 1$ the poles are $-\zeta\omega_n \pm j\omega_d$ with $\omega_d = \omega_n\sqrt{1 - \zeta^2}$, as derived in [Vibrations](../dynamics/vibrations.md). They lie at the distance $\omega_n$ from the origin.

![Step responses for four damping ratios, and the positions of their poles](../../../scripts/algorithms/control_second_order_response/control_second_order_response.png)

Compare the two panels colour by colour. The real part of a pole says how fast the swing dies, the imaginary part how fast it swings. The angle of the pole to the negative real axis depends on $\zeta$ alone, and so does the overshoot. All times scale with $1/\omega_n$.

The step response is

$$
y = 1 - \frac{e^{-\zeta\omega_n t}}{\sqrt{1 - \zeta^2}}
\sin\left(\omega_d t + \arccos\zeta\right)
$$

Its first peak comes when $\omega_d t = \pi$. Put that time in, and the overshoot follows:

$$
t_p = \frac{\pi}{\omega_d},
\qquad M_p = e^{-\pi\zeta/\sqrt{1 - \zeta^2}}
$$

For $\omega_n = 2$ rad/s the simulated responses give:

| $\zeta$ | rise time (s) | first peak (s) | overshoot | settling time (s) | $4/(\zeta\omega_n)$ (s) |
| --- | --- | --- | --- | --- | --- |
| 0.1 | 0.55 | 1.58 | 72.9% | 19.2 | 20.0 |
| 0.3 | 0.66 | 1.65 | 37.2% | 5.62 | 6.67 |
| 0.5 | 0.82 | 1.81 | 16.3% | 4.04 | 4.00 |
| 0.7 | 1.06 | 2.20 | 4.6% | 2.99 | 2.86 |

The rule $4/(\zeta\omega_n)$ for the settling time takes the decay of the envelope, $e^{-4} \approx 0.02$, and ignores the swing inside it.

![A step response with its specifications, and the settling time as a staircase against the damping ratio](../../../scripts/algorithms/control_second_order_response/step_specifications.png)

The right panel shows how well that works. The blue staircase drops each time one more swing fits inside the 2% band. At $\zeta = 0.78$ even the first overshoot fits, and the response settles at $\omega_n t = 3.6$, where the rule says 5.1. That is 42% too long. Beyond this point the response creeps, and more damping makes it slower.

Real systems have more than two poles. If the others lie at least five times farther to the left than the slowest pair, they are gone before the pair has done much, and the formulas still serve.

## State Equations

For more variables, or several inputs, it is easier to keep the first-order equations as they are, one per store. The mass on the spring has the states position and velocity:

```math
\frac{d}{dt}\begin{bmatrix} x \\ v \end{bmatrix} = \begin{bmatrix} 0 & 1 \\ -k/m & -c/m \end{bmatrix} \begin{bmatrix} x \\ v \end{bmatrix} + \begin{bmatrix} 0 \\ 1/m \end{bmatrix} F
```

In general $\dot{\mathbf{x}} = \mathbf{A}\mathbf{x} + \mathbf{B}u$ and $y = \mathbf{C}\mathbf{x}$. This is the form computers integrate. The two descriptions belong together through

$$
G(s) = \mathbf{C}(s\mathbf{I} - \mathbf{A})^{-1}\mathbf{B}
$$

The poles are the eigenvalues of $\mathbf{A}$, unless a zero happens to hide one. [Stability Analysis](./stability_analysis.md) shows how much harm a hidden pole can do.

A broomstick balanced on a moving cart is the classic example. With the cart mass $M$, a point mass $m$ at the height $l$ and the small angle $\theta$ from the upright, the balances of the two bodies are $(M + m)\ddot{x} + ml\ddot{\theta} = F$ and $\ddot{x} + l\ddot{\theta} = g\theta$. Without a force they give

```math
\ddot{\theta} = \frac{(M + m)g}{Ml}\, \theta
```

with the two real poles $\pm\sqrt{(M + m)g/(Ml)}$. For a cart of 1 kg, a mass of 0.2 kg and a stick of 0.5 m they are $\pm 4.85$ s⁻¹. The positive one means that a small tilt grows by the factor $e$ every 0.21 s. Whoever balances it, hand or computer, must be a good deal quicker than that.

## Where Such Models End

The models here have one temperature for the whole room and one speed for the whole shaft. That is allowed as long as differences inside even out much faster than the thing we watch. A long pipe breaks the rule. Water that enters at one end arrives a time $T$ later, and no finite number of stores produces that delay. It enters the transfer function as $e^{-sT}$, which [Frequency Response](./frequency_response.md) can handle exactly.

The linear model also knows no limits: a valve that is fully open, a tank that overflows. And its numbers are only as good as the measurement behind them. A step test on the real machine, one change of the input and a record of the output, takes a few time constants and gives gain, delay and time constant at once. When it disagrees with the derivation, believe the test and look for the missing store.

## Related Scripts

- [Second-Order Step Response](../../../scripts/algorithms/control_second_order_response/): simulates the step responses, measures their specifications, and compares the draining tank with its linear model.

## Exercises

**Exercise 1.** The tank has settled at 1 m. Which steady level does an inflow of 12 L/s give, exactly and with the linear model? Below which change of the inflow does the linear model err by less than 1 cm?

<details>
<summary>Answer</summary>

Exactly, $h = (q/k_v)^2 = 1.44$ m. The linear model gives $1 + 200 \times 0.002 = 1.40$ m. With $x$ the relative change of the inflow, the exact level is $(1 + x)^2$ and the linear one $1 + 2x$. They differ by $x^2$ metres, so 1 cm is reached at $x = 0.1$, a change of 1 L/s.

</details>

**Exercise 2.** A shaft has $J = 0.02$ kg·m², a torsional spring of 2 N·m/rad and a damping of 0.1 N·m·s. Find its transfer function from torque to angle, $\omega_n$, $\zeta$ and the overshoot after a sudden torque.

<details>
<summary>Answer</summary>

$G = 1/(0.02s^2 + 0.1s + 2) = 50/(s^2 + 5s + 100)$. So $\omega_n = 10$ rad/s, $\zeta = 5/20 = 0.25$ and the steady gain is 0.5 rad per N·m. The overshoot is $`e^{-\pi \times 0.25/0.968} = 44\%`$.

</details>

**Exercise 3.** The inductance of the motor is often dropped. Do it for the motor of this note and compare the poles. Is it allowed here?

<details>
<summary>Answer</summary>

With $L_a = 0$ the bracket becomes $2(0.01s + 0.1) + 0.01 = 0.02s + 0.21$, a pole at $-10.5$ s⁻¹. The full model has $-4.35$ and $-9.65$, so the simple one is more than twice too fast. The winding has the time constant $L_a/R_a = 0.25$ s and the rotor $J/b = 0.1$ s. The inductance may be dropped only when the first is much shorter than the second.

</details>

**Exercise 4.** A pendulum of length 0.5 m obeys $ml^2\ddot{\theta} + mgl\sin\theta = 0$. Linearize it hanging and standing, and give the poles.

<details>
<summary>Answer</summary>

Hanging, $\sin\theta \approx \theta$ gives $s^2 = -g/l$ and $s = \pm 4.43j$ s⁻¹, a swing with a period of 1.42 s. Standing, $\theta = \pi + \delta$ and $\sin\theta \approx -\delta$, so $s = \pm 4.43$ s⁻¹. One of the two motions grows.

</details>

**Exercise 5.** A servo has the plant $1/[s(s + 1)]$, a tachometer that feeds the speed back with the gain 1 to the input of the plant, and an outer loop with the gain $K$ on the position error. Find the transfer function and the $K$ for $\zeta = 0.5$.

<details>
<summary>Answer</summary>

The tachometer multiplies the output by $s$, so the inner loop is

```math
\frac{1/[s(s+1)]}{1 + s/[s(s+1)]} = \frac{1}{s^2 + 2s}
```

The outer loop gives $K/(s^2 + 2s + K)$. With $2\zeta\omega_n = 2$ and $\zeta = 0.5$, $\omega_n = 2$ rad/s and $K = 4$. Without the tachometer the same $K$ would give $\zeta = 0.25$.

</details>

## References

- K. Ogata, *System Dynamics*, 4th ed., Pearson Prentice Hall, 2004.
- K. Ogata, *Modern Control Engineering*, 5th ed., Prentice Hall, 2010.
- N. S. Nise, *Control Systems Engineering*, 8th ed., Wiley, 2019.
- G. F. Franklin, J. D. Powell, A. Emami-Naeini, *Feedback Control of Dynamic Systems*, 8th ed., Pearson, 2019.
- K. J. Åström, R. M. Murray, *Feedback Systems: An Introduction for Scientists and Engineers*, Princeton University Press, 2008.
