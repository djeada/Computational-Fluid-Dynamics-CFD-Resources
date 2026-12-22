# Inertial Navigation Systems

Sit in a train with the blinds down. You feel it start, press you into the seat for a while, run smoothly, lean into a curve and brake. If you could feel this precisely enough and had a watch, you could say where you are. An **inertial navigation system** (INS) does exactly that. It feels accelerations and rotations, adds them up, and needs nothing from outside: no satellites, no radio, no view. It cannot be jammed, it works under the sea, and it delivers position, speed and attitude hundreds of times a second.

It has one weakness, and this weakness is the subject of most of this note. Whatever it feels wrongly, it also adds up. An error in the acceleration so small that no passenger could notice it becomes kilometres within the hour. We shall see how fast such errors grow, why the round Earth sets a limit to some of them, and how a few measurements from outside can keep them in check.

The method is an old one. Sailors advanced their last known position by speed, heading and time, and called it dead reckoning. Inertial systems became small enough for fighters around 1960, among them the LN-3 of the F-104G, and the first Boeing 747s crossed the oceans with three of them on board. Today a phone contains a crude one.

## Feeling Acceleration

Inside an accelerometer a small mass is held by a spring or by a servo. The instrument reports the force per unit mass needed to keep it in place. When the case accelerates, that force is there. But it is also there when the instrument lies on a table, since something has to hold the mass up against gravity. What it measures is therefore

$$
\mathbf f = \mathbf a - \mathbf g
$$

the **specific force**, with the acceleration $\mathbf a$ and gravity $\mathbf g$. On the table it reads 9.81 m/s² *upward*. In free fall it reads zero. No instrument inside the vehicle can tell gravity from acceleration. The navigation computer has to know gravity and put it back:

$$
\dot{\mathbf v} = \mathbf f + \mathbf g,
\qquad \dot{\mathbf p} = \mathbf v
$$

This has a consequence that dominates everything else. Suppose the computer believes that its instruments are level, but they are tilted by $0.05^\circ$. Then a part $g\sin0.05^\circ = 0.0086$ m/s² of the reading of 9.81 appears as a horizontal acceleration that does not exist. After ten minutes the imagined position is $\frac12 \times 0.0086 \times 600^2 = 1.5$ km away. To know where you are, you must first know which way is down.

## Feeling Rotation

That is the task of the gyroscopes, which measure the rate of turning. The oldest use a spinning wheel. In a **ring-laser gyro** two beams of light run in opposite directions round a triangle or square. If it turns, one beam has further to go than the other, their frequencies separate, and the difference

$$
\Delta f = \frac{4A\Omega}{\lambda L}
$$

is proportional to the rate $\Omega$, with the enclosed area $A$, the perimeter $L$ and the wavelength $\lambda$. For a triangle with 10 cm sides and red light of 633 nm, a rotation of one degree per second gives 1.6 kHz, and the rotation of the Earth 6.6 Hz. A **fibre-optic gyro** uses the same effect in a long coil of fibre. In the tiny **MEMS** gyros of phones a vibrating piece of silicon is pushed sideways by the Coriolis force when the chip turns.

The early systems used the gyros to steer motors. They held a platform level in a set of rings, the gimbals, while the airplane turned around it. In a **strapdown** system the sensors are bolted to the vehicle and turn with it. The platform exists only in the computer. This saves the delicate mechanics, but the gyros must now follow every fast roll, and the arithmetic must be good. Since the 1980s practically all new systems are of this kind.

## The Platform in the Computer

The attitude can be stored as a matrix $\mathbf C$ that turns vectors from the axes of the vehicle, the body, to those of the ground: $`\mathbf f^n = \mathbf C\,\mathbf f^b`$. If the body turns with the rates $\boldsymbol\omega = (\omega_x, \omega_y, \omega_z)$, measured along its own axes, the matrix changes as

```math
\dot{\mathbf C} = \mathbf C\,[\boldsymbol\omega\times],
\qquad
[\boldsymbol\omega\times] = \begin{bmatrix} 0 & -\omega_z & \omega_y \\ \omega_z & 0 & -\omega_x \\ -\omega_y & \omega_x & 0 \end{bmatrix}
```

Why not simply add up three angles? Take a book, turn it $90^\circ$ about its long edge and then $90^\circ$ about its short edge. Start again and do it in the other order. It ends up differently. Rotations about changing axes cannot be added like numbers.

Pilots still like roll $\phi$, pitch $\theta$ and yaw $\psi$. Their rates are

$$
\dot\phi = p + (q\sin\phi + r\cos\phi)\tan\theta,
\qquad \dot\theta = q\cos\phi - r\sin\phi,
\qquad \dot\psi = \frac{q\sin\phi + r\cos\phi}{\cos\theta}
$$

with the body rates $p, q, r$. Look at $\theta = 90^\circ$. The tangent and $1/\cos\theta$ become infinite. When the nose points straight up, roll and yaw are the same motion, and the three angles can no longer describe every turn. Mechanical platforms with three rings suffered from the same trouble, called **gimbal lock**.

Computers therefore use four numbers, a **quaternion**. A turn by the angle $\alpha$ about the unit axis $\mathbf e$ is stored as

$$
\mathbf q = \left(\cos\tfrac{\alpha}{2},\ \mathbf e\sin\tfrac{\alpha}{2}\right)
$$

and two turns are combined by the product $(a, \mathbf a)\otimes(b, \mathbf b) = (ab - \mathbf a\cdot\mathbf b,\ a\mathbf b + b\mathbf a + \mathbf a\times\mathbf b)$. During a step $\Delta t$ at the constant rate $\boldsymbol\omega$ the body turns by $\alpha = |\boldsymbol\omega|\Delta t$ about $\mathbf e = \boldsymbol\omega/|\boldsymbol\omega|$, so the new attitude is $\mathbf q_{k+1} = \mathbf q_k\otimes(\cos\frac\alpha2, \mathbf e\sin\frac\alpha2)$. There is no singular attitude, and rounding errors are repaired by scaling $\mathbf q$ back to length one. When the axis itself moves during a step, as in vibration, several gyro samples are combined with a so-called coning correction (Savage).

As a check with the book: $90^\circ$ about $x$ is $(c, c, 0, 0)$ and $90^\circ$ about $y$ is $(c, 0, c, 0)$, with $c = \sqrt{1/2}$. Their products in the two orders are $\frac12(1, 1, 1, 1)$ and $\frac12(1, 1, 1, -1)$. Both are turns by $120^\circ$, but about different axes.

## Small Errors, Added Twice

Now let the airplane stand still on the ground, with its INS running. A perfect system would report zero for ever. A real accelerometer has a **bias** $b$, a small constant offset, and a gyro has a bias $\varepsilon$.

The accelerometer bias is integrated twice: $\delta x = \frac12bt^2$. The gyro bias takes a longer way. It tilts the computed platform steadily, by $\varepsilon t$. The tilt leaks $g\varepsilon t$ of gravity into the horizontal, and integrating this twice gives

$$
\delta x = \tfrac16g\varepsilon t^3
$$

Take a good system for airliners, with $b = 50$ μg $= 4.9\times10^{-4}$ m/s² and $\varepsilon = 0.01$ degrees per hour. (At this rate a wheel would need four years for one turn.) After ten minutes the errors are 88 m and 17 m. After an hour both are above 3 km, and from then on the gyro leads.

![Position error of a stationary system from the two biases, with and without the curvature of the Earth, and from noise](../../../../scripts/algorithms/ins_dead_reckoning_errors/ins_error_growth.png)

The left panel shows the two laws with slopes 2 and 3. (The script uses $b = 5.0\times10^{-4}$ m/s².) The two lines cross at $t = 3b/(g\varepsilon)$, after 53 minutes. In a cheaper system with 1 mg and $10^\circ$ per hour they cross after only one minute. This is why the quality of an INS is the quality of its gyros.

Noise adds up too. A random error of density $N$ in the acceleration makes the velocity wander like a drunkard, and the position by $N\sqrt{t^3/3}$ on average. The right panel compares 400 simulated runs with this formula. For a noisy gyro the position error is $gN_\theta\sqrt{t^5/20}$. Then there are scale errors, which show only when the vehicle accelerates or turns, and axes that are not quite at right angles.

The table gives rough classes; makers draw the borders differently.

| Class | Gyro bias (°/h) | Accelerometer bias | Alone for ten minutes |
| --- | --- | --- | --- |
| navigation (laser, fibre) | 0.01 | 50 μg | 0.1 km |
| tactical | 1–10 | 1 mg | 2–20 km |
| phone and car (MEMS) | 10–1000 | 1–10 mg | useless without help |

## The Earth to the Rescue

Look at the middle panel. The dotted curves are the laws just derived. The solid ones are what a good INS really does. The accelerometer error rises to 650 m, *returns to zero* after 84 minutes, and starts again.

The reason is that the Earth is round. As the airplane moves, "level" turns with it, and the computer must turn its platform by $v/R$ to follow. If its velocity is wrong by $\delta v$, it turns the platform wrongly by $\delta v/R$. That sounds like one more error, but it has the right sign. An imagined motion forward tilts the platform so that gravity pushes the imagined motion back. With a tilt $\delta\theta$,

```math
\delta\dot v = b - g\,\delta\theta,
\qquad \delta\dot\theta = \varepsilon + \frac{\delta v}{R}
```

and differentiating the first and inserting the second gives

```math
\delta\ddot v + \frac gR\,\delta v = -g\varepsilon
```

This is a pendulum. Its frequency is $\omega_s = \sqrt{g/R}$ and its period

$$
T_s = 2\pi \sqrt{\frac{R}{g}} = 2\pi
\sqrt{\frac{6.371\times10^6}{9.81}} = 5063\ \text{s} = 84.4\ \text{min}
$$

A pendulum as long as the radius of the Earth would swing with this period. Its bob would sit at the centre of the Earth, so moving its upper end around could never disturb the vertical. Max Schuler described this in 1923, long before anyone could build it. An INS gets it for nothing.

For constant biases the solution, up to the sign, is

```math
\delta x_b = \frac{bR}{g}\left(1 - \cos\omega_st\right),
\qquad
\delta x_\varepsilon = R\varepsilon\left(t - \frac{\sin\omega_st}{\omega_s}\right)
```

The accelerometer error can never exceed $2bR/g$. On average the platform sits at a tilt $b/g$, at which the false reading of gravity cancels the bias. The gyro error still grows, but only in proportion to time, at $R\varepsilon = 0.31$ m/s. That is 1.1 km, or 0.6 nautical miles, per hour. When people speak of an INS "of one mile per hour", this is where the figure comes from.

The vertical direction has no such luck. If the computed height is too large, the model of gravity gives too small a value, the computer believes in an upward acceleration, and the height grows further: $`\delta\ddot h = (2g/R)\,\delta h`$. This is an unstable equilibrium. The error grows by a factor $e$ in $\sqrt{R/2g} = 570$ s. So every INS takes its height from somewhere else, usually from the air pressure.

## What Else the Earth Does

A good gyro at rest is not at rest. It feels the Earth turn at $15.04^\circ$ per hour, 1500 times its own bias. This has to be subtracted, but it is also a gift. The horizontal part of the rotation, $\Omega\cos\varphi$ at latitude $\varphi$, points north. Before take-off an INS first finds the vertical with its accelerometers, and then north with its gyros. A bias $\varepsilon$ spoils the heading by $\varepsilon/(\Omega\cos\varphi)$. At $45^\circ$ and $0.01^\circ$/h that is $0.05^\circ$. A gyro with $10^\circ$/h is hopeless here, since the signal itself is only $10.6^\circ$/h.

In flight a term is added to the velocity equation, because the ground is a turning frame of reference:

```math
\dot{\mathbf v} = \mathbf C\,\mathbf f^b + \mathbf g -
(2\boldsymbol\Omega + \boldsymbol\omega_{en})\times\mathbf v
```

Here $\boldsymbol\omega_{en}$, of size $v/R$, is the turning of the level frame. The first part is the Coriolis acceleration. At 250 m/s and $45^\circ$ it is 0.026 m/s², over fifty times the bias of a good accelerometer. A navigation system that left it out would miss by 4.6 km in ten minutes. Over a flat Earth without rotation, all this disappears. That simple form is good enough for cheap sensors and for a few minutes, and it is what the example below uses.

## A Little Help from Outside

A satellite receiver has the opposite character. Its position is wrong by a few metres at any time, but it does not drift. It is slow, says nothing about attitude, and fails in tunnels or when somebody jams it. The two belong together.

How should they be combined? Suppose the INS says 1000 m with an uncertainty $\sigma = 10$ m, and the receiver says 1012 m with $\sigma = 3$ m. The better instrument deserves more trust. The best average weights the receiver with

$$
K = \frac{10^2}{10^2 + 3^2} = 0.917
$$

and gives $1000 + 0.917 \times 12 = 1011$ m, with an uncertainty of $10\sqrt{1 - K} = 2.9$ m. That is less than either of them. This is one step of a **Kalman filter** in one dimension.

The real filter does more. It keeps a list of all errors that matter, of position, velocity, attitude and the biases of the sensors. The equations of error growth above tell it how each feeds the next. When a fix shows that the INS has drifted forward, the filter knows that a tilt and a gyro bias would have caused such a drift, and corrects them too. It learns the biases, which no receiver can measure. In matrix form, with the error vector $\delta\mathbf x$, its covariance $\mathbf P$, the transition matrix $\boldsymbol\Phi = \mathbf I + \mathbf F\Delta t$ built from the error equations, and noise covariances $\mathbf Q$ and $\mathbf R$:

```math
\mathbf P^- = \boldsymbol\Phi\mathbf P\boldsymbol\Phi^T + \mathbf Q,
\qquad
\mathbf K = \mathbf P^-\mathbf H^T\left(\mathbf H\mathbf P^-\mathbf H^T + \mathbf R\right)^{-1},
\qquad
\delta\mathbf x = \mathbf K\,(\mathbf p_{INS} - \mathbf p_{GNSS}),
\qquad
\mathbf P = (\mathbf I - \mathbf K\mathbf H)\mathbf P^-
```

$\mathbf H$ picks the position out of the list. After each fix the estimated errors are subtracted from the INS, and the list starts again from zero. (Computers prefer a longer form of the last equation, named after Joseph, which keeps $\mathbf P$ symmetric.) If the receiver's own position is used, as here, one speaks of loose coupling. Tight coupling uses the distance to each satellite, which still helps when fewer than four are in view.

## Ten Minutes with a Cheap Sensor

Let an airplane climb, cruise and descend for ten minutes with a MEMS unit of $10^\circ$/h and accelerometer biases of 0.02 and $-0.015$ m/s².

![A ten-minute flight navigated with a cheap sensor alone and with satellite fixes, the position errors, and the estimated gyro bias](../../../../scripts/algorithms/ins_dead_reckoning_errors/ins_gnss_fusion.png)

Alone, it is off by 26 m after one minute and by 16.5 km after ten. On the left one can see it dive into the ground while the airplane cruises. With one satellite fix per second, accurate to 3 m along the track and 5 m in height, the typical error is 1.9 m. The satellites are then switched off for a minute, in the shaded part. The error grows only to 3.4 m, whereas the uncalibrated sensor had needed the same minute to go astray by 26 m. The right panel shows why. After about four minutes the filter has found the gyro bias, and works with a much better sensor than was bought.

A filter also reports how far it may be trusted. This report rests on what it has been told, and that is where people go wrong.

![Along-track error and the filter's own three-sigma band, for a filter that estimates sensor biases and one that ignores them](../../../../scripts/algorithms/ins_dead_reckoning_errors/ins_overconfident_filter.png)

Both filters see the same flight. The one on the right has been told that the sensors have no biases. While the fixes arrive, hardly anyone would notice, although its error is outside its own $3\sigma$ band 11% of the time instead of almost never. Then the satellites disappear. The error reaches 55 m, the filter swears that it is below 45 m, and the estimate on the left is still within a few metres. A Kalman filter is optimal for the errors in its list. About the others it is silent.

## Related Scripts

- [INS Dead-Reckoning Errors](../../../../scripts/algorithms/ins_dead_reckoning_errors/): simulates the stationary systems, the flight and both filters. It works in one vertical plane, with one gyro and two accelerometers.

## Exercises

**Exercise 1.** An accelerometer has a bias of $1.0\times10^{-3}$ m/s². Find the position error after 1 min, 10 min and 1 h by double integration. What is the largest error on the real Earth, and when is it reached?

<details>
<summary>Answer</summary>

$\frac12bt^2$ gives 1.8 m, 180 m and 6.5 km. With the Schuler oscillation the error cannot exceed $2bR/g = 1.3$ km, reached after half a period, 42 min. The simple law is good for about the first quarter of an hour.

</details>

**Exercise 2.** What do three ideal accelerometers read (a) in a parked airplane, (b) in one that flies a steady level turn with $60^\circ$ of bank, (c) in a satellite?

<details>
<summary>Answer</summary>

(a) 9.81 m/s² upward. (b) The specific force is the lift divided by the mass, $g/\cos60^\circ = 19.6$ m/s², along the airplane's own vertical axis. To the accelerometers the turn feels like level flight on a heavier planet, and only the gyros reveal it. (c) Zero, since it falls freely.

</details>

**Exercise 3.** The navigation system with $\varepsilon = 0.01^\circ$/h flies for one hour. Compare the errors from $\frac16g\varepsilon t^3$ and from the Schuler solution.

<details>
<summary>Answer</summary>

$\varepsilon = 4.85\times10^{-8}$ rad/s. The first gives 3.7 km. In the second $\omega_st = 4.47$, $\sin4.47 = -0.97$, and

```math
\delta x = 0.309 \times \left(3600 + \frac{0.97}{1.241\times10^{-3}}\right) = 1.35\ \text{km}
```

The round Earth has removed almost two thirds of it.

</details>

**Exercise 4.** The INS says 500 m with $\sigma = 4$ m, a receiver 510 m with $\sigma = 4$ m. What does a Kalman filter make of this? What if the receiver is in fact wrong by 30 m because of a reflected signal, but still claims 4 m?

<details>
<summary>Answer</summary>

$K = 0.5$, so 505 m with $\sigma = 4/\sqrt2 = 2.8$ m. In the second case the filter moves by half of the false difference, 15 m or so, and becomes *more* certain. The filter can protect itself by comparing each difference with its expected size, here $\sqrt{4^2 + 4^2} = 5.7$ m. A difference of 30 m is more than five times that, and should be rejected.

</details>

**Exercise 5.** A ring-laser gyro is a triangle with sides of 10 cm and light of 633 nm. Verify the beat frequency for the rotation of the Earth. How would a gyro of twice the size compare?

<details>
<summary>Answer</summary>

$A = \frac{\sqrt3}{4} \times 0.01 = 4.33\times10^{-3}$ m² and $L = 0.30$ m, so $4A/(\lambda L) = 9.12\times10^4$. With $\Omega = 7.29\times10^{-5}$ rad/s this is 6.6 Hz. The factor grows with $A/L$, in proportion to the size, so a gyro of 20 cm gives 13.3 Hz. Large means sensitive, which is why the best systems are not the smallest.

</details>

## References

- Titterton, D. H., and Weston, J. L., *Strapdown Inertial Navigation Technology*, 2nd ed., Institution of Electrical Engineers, 2004.
- Groves, P. D., *Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems*, 2nd ed., Artech House, 2013.
- Britting, K. R., *Inertial Navigation Systems Analysis*, Wiley-Interscience, 1971.
- Farrell, J. A., *Aided Navigation: GPS with High Rate Sensors*, McGraw-Hill, 2008.
- Savage, P. G., "Strapdown Inertial Navigation Integration Algorithm Design, Part 1: Attitude Algorithms," *Journal of Guidance, Control, and Dynamics*, 21(1), 19–28, 1998.
- Brown, R. G., and Hwang, P. Y. C., *Introduction to Random Signals and Applied Kalman Filtering*, 4th ed., Wiley, 2012.
