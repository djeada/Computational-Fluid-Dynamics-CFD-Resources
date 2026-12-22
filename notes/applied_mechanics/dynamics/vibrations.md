# Mechanical Vibrations

A washing machine starts its spin cycle. As the drum gathers speed the machine begins to tremble, then to shake, and for a few seconds it seems about to walk across the floor. Then, although the drum turns faster and faster, it calms down and hums.

One would expect the opposite. The laundry never lies quite evenly, and the force from the uneven load grows with the square of the speed. The machine should shake most at the end. That it does not is due to a race between three forces, and this note follows it: first for one mass on a spring that is left alone, then for one that is shaken, and finally for several masses at once.

## One Mass on a Spring

Let a mass $m$ rest on a spring of stiffness $k$ and a damper that resists with $c\dot{x}$. Measure $x$ from the position of rest. There the spring already carries the weight, $k\delta_{\text{st}} = mg$, so the weight drops out and

$$
m\ddot{x} + c\dot{x} + kx = F(t)
$$

Leave out the damper and the force. The acceleration is then always proportional to the displacement and opposite to it, $\ddot{x} = -(k/m)x$, and the solution is a cosine with the **natural frequency**

$$
\omega_n = \sqrt{\frac km}
$$

in radians per second, or $f_n = \omega_n/2\pi$ in hertz. It does not depend on how far the mass was pulled. A 4 kg block on a spring of 900 N/m has $\omega_n = 15$ rad/s and swings 2.39 times per second, whether by a millimetre or by five centimetres.

There is a handy variant. Because $k/m = g/\delta_{\text{st}}$, the sag under the weight is all one needs to know: $\omega_n = \sqrt{g/\delta_{\text{st}}}$. A machine that presses its mounts down by 5 mm has $\omega_n = 44.3$ rad/s, or 7.05 Hz.

Many things that do not look like a mass on a spring obey the same equation:

| System | "Mass" | "Spring" | $\omega_n$ |
| --- | --- | --- | --- |
| two springs side by side | $m$ | $k_1 + k_2$ | $\sqrt{(k_1 + k_2)/m}$ |
| two springs end to end | $m$ | $k_1k_2/(k_1 + k_2)$ | $\sqrt{k_1k_2/[(k_1 + k_2)m]}$ |
| pendulum of length $L$, small swings | $mL^2$ | $mgL$ | $\sqrt{g/L}$ |
| light cantilever with a mass at its tip | $m$ | $3EI/L^3$ | $\sqrt{3EI/(mL^3)}$ |
| disk on a shaft in torsion | $I$ | $GJ/L$ | $\sqrt{GJ/(IL)}$ |

## Dying Away

Now switch the damper on. Try $x = e^{st}$, which turns the differential equation into $ms^2 + cs + k = 0$. Its roots are real if the damping is strong and complex if it is weak. The border lies at $c = 2\sqrt{km}$, and damping is measured in units of it:

$$
\zeta = \frac{c}{2\sqrt{km}},
\qquad s = \left(-\zeta \pm \sqrt{\zeta^2 - 1}\right)\omega_n
$$

For $\zeta < 1$ the motion is an oscillation in a shrinking envelope,

```math
x = e^{-\zeta\omega_nt}\left[x_0\cos\omega_dt + \frac{\dot{x}_0 + \zeta\omega_nx_0}{\omega_d}\sin\omega_dt\right],
\qquad \omega_d = \omega_n\sqrt{1 - \zeta^2}
```

![Free motion for several damping ratios, and the peaks of a lightly damped oscillation](../../../scripts/algorithms/dynamics_sdof_response/free_decay.png)

The left panel shows a 1 Hz oscillator let go at 10 mm. With **critical damping**, $\zeta = 1$, it returns to rest in the shortest time without crossing over. More damping than that makes it *slower*, as with a door closer full of thick oil. Most structures are far below: typical values are 0.01 to 0.05 for steel and concrete structures and 0.2 to 0.4 for the suspension of a car.

The right panel shows how to measure $\zeta$. With $\zeta = 0.05$ every peak is 73% of the one before. The ratio is always the same, and its logarithm is the **logarithmic decrement**

$$
\delta = \ln \frac{x_k}{x_{k+1}} = \frac{2\pi\zeta}{\sqrt{1 - \zeta^2}} \approx
2\pi\zeta
$$

Read off the figure: 10.0 falls to 2.1 mm over five cycles, so $\delta = \tfrac15\ln(10.0/2.1) = 0.312$ and $\zeta \approx 0.312/2\pi = 0.050$. One knock with a hammer and a recording are enough.

## Shaken

Let a force $F_0\sin\omega t$ act. After the free motion has died away, the mass moves with the frequency of the force: $x = X\sin(\omega t - \phi)$. Displacement, velocity and acceleration are sines too, each a quarter of a period apart. So the spring force $kX$ and the inertia $m\omega^2X$ are directly opposed, and the damper force $c\omega X$ stands at right angles to both. Pythagoras then gives

$$
F_0^2 = (kX - m\omega^2X)^2 + (c\omega X)^2
$$

Divide by $k$ and write $r = \omega/\omega_n$:

$$
\frac{X}{F_0/k} = \frac1{\sqrt{(1 - r^2)^2 + (2\zeta r)^2}},
\qquad \tan\phi = \frac{2\zeta r}{1 - r^2}
$$

The left side compares the amplitude with the deflection $F_0/k$ that a constant force would cause.

![Amplitude, phase and transmission against the frequency ratio](../../../scripts/algorithms/dynamics_sdof_response/dynamics_sdof_response.png)

Here is the race of the three forces. Follow the left and the middle panel together.

When the shaking is slow, $r \ll 1$, inertia is negligible, the spring holds the force, and the mass follows in step.

Near $r = 1$ comes **resonance**. Spring and inertia cancel. Only the damper is left to oppose the force, and the amplitude grows until it does: $1/(2\zeta)$ times the static value, ten times for $\zeta = 0.05$. The mass lags by a quarter period, so that the force always pushes in the direction of motion, like someone pushing a swing.

When the shaking is fast, $r \gg 1$, inertia dominates. The mass hardly moves, about $1/r^2$, and it moves *against* the force.

(The peak lies slightly below $r = 1$, at $\sqrt{1 - 2\zeta^2}$, and vanishes for $\zeta > 0.71$.)

**Example.** With $m = 10$ kg, $k = 4000$ N/m and $c = 40$ N·s/m we have $\omega_n = 20$ rad/s and $\zeta = 0.1$. A force of 100 N at 18 rad/s gives $r = 0.9$, and the amplitude is $25/\sqrt{0.19^2 + 0.18^2} = 95.5$ mm. A constant force of 100 N would move the mass by 25 mm.

Resonance needs time to build up, roughly $1/(\pi\zeta)$ cycles. This is what saves a machine that passes through it quickly.

### The Washing Machine

An uneven mass $m_u$ at the radius $e$, turning at $\omega$, acts as a force of $m_ue\omega^2$. Insert it for $F_0$:

```math
X = \frac{m_ue}{m}\, \frac{r^2}{\sqrt{(1 - r^2)^2 + (2\zeta r)^2}}
```

Take 0.5 kg of wet towels too many, 0.25 m from the axis, in a machine whose suspended part weighs 70 kg. Then $m_ue/m = 1.8$ mm. With $\zeta = 0.1$ the tub swings by $5 \times 1.8 = 8.9$ mm at resonance. At high speed the fraction tends to 1 and the swing settles at 1.8 mm, however fast the drum turns. The force has grown, but the inertia that opposes it has grown at the same rate. The tub simply moves so that the common centre of mass stands still. (The numbers are an estimate for a typical machine.)

So a washing machine is hung on soft springs on purpose. It spends its working life far above resonance, at the price of passing through it.

## Keeping Vibration In or Out

How much of the shaking reaches the floor? It gets there through the spring and the damper, which together transmit $X\sqrt{k^2 + (c\omega)^2}$. The ratio to $F_0$ is the **transmissibility**

$$
\mathcal{T} = \sqrt{\frac{1 + (2\zeta r)^2}{(1 - r^2)^2 + (2\zeta r)^2}}
$$

The same formula gives the motion of an instrument on a shaking table, divided by the motion of the table. It is drawn in the right panel above. All curves meet at $r = \sqrt2$. Below that, mounts make things worse. Only above does isolation begin, and there *damping does harm*, because the damper passes on force that the soft spring would hold back.

**Example.** A machine of 200 kg runs at 1200 revolutions per minute, $\omega = 125.7$ rad/s, and shakes with 500 N. Only 15% is to reach the floor. With little damping $\mathcal{T} = 1/(r^2 - 1) = 0.15$, so $r^2 = 7.67$ and $r = 2.77$. The mounts need $\omega_n = 125.7/2.77 = 45.4$ rad/s, or $k = 200(45.4)^2 = 412$ kN/m, and they sag by $g/\omega_n^2 = 4.8$ mm. The floor then feels 75 N. Better isolation requires softer mounts, and they sag more. That is the usual limit in practice.

## Two Masses and More

A tower sways in the wind at its natural frequency. It can be neither stiffened nor moved. What helps is a second, smaller mass on a spring of its own, near the top.

With two masses there are two coupled equations, conveniently written with matrices. For a chain ground–$`k_1`$–$`m_1`$–$`k_2`$–$`m_2`$ without damping,

```math
\begin{bmatrix} m_1 & 0 \\ 0 & m_2 \end{bmatrix}
\begin{bmatrix} \ddot{x}_1 \\ \ddot{x}_2 \end{bmatrix} +
\begin{bmatrix} k_1 + k_2 & -k_2 \\ -k_2 & k_2 \end{bmatrix}
\begin{bmatrix} x_1 \\ x_2 \end{bmatrix} = \mathbf{0}
\qquad \text{or} \qquad \mathbf{M}\ddot{\mathbf{x}} + \mathbf{K}\mathbf{x} = \mathbf{0}
```

Is there a motion in which both masses swing with the *same* frequency, in a fixed proportion? Try $\mathbf{x} = \boldsymbol{\phi}\cos\omega t$:

$$
\mathbf{K}\boldsymbol{\phi} = \omega^2\mathbf{M}\boldsymbol{\phi}
$$

This is an eigenvalue problem. It has as many solutions as there are masses, each with a natural frequency $\omega_j$ and a shape $\boldsymbol{\phi}_j$, called a **mode**.

**By hand.** Two masses of 10 kg stand between two walls, with three springs of 1000 N/m in a row. Then $\mathbf{K}$ has 2000 on the diagonal and $-1000$ beside it, and $\det(\mathbf{K} - \omega^2\mathbf{M}) = (2000 - 10\omega^2)^2 - 1000^2 = 0$. So $10\omega^2 = 1000$ or $3000$. In the first mode, at 10 rad/s, both masses move together and the middle spring does nothing. In the second, at 17.3 rad/s, they move against each other and stretch it twice as much.

Modes are worth the trouble because they do not disturb each other. As $\mathbf{M}$ and $\mathbf{K}$ are symmetric, $\boldsymbol{\phi}_i^T\mathbf{M}\boldsymbol{\phi}_j = 0$ for two different modes. Any motion can be written as a sum of modes, $\mathbf{x} = \sum_jq_j(t)\boldsymbol{\phi}_j$, and with the scaling $\boldsymbol{\phi}_j^T\mathbf{M}\boldsymbol{\phi}_j = 1$ each amplitude obeys the equation of a single mass,

$$
\ddot{q}_j + 2\zeta_j\omega_j\dot{q}_j +
\omega_j^2q_j = \boldsymbol{\phi}_j^T\mathbf{F}(t)
$$

(The damping has to be of a kind that does not couple the modes, which is usually assumed.) A bridge modelled with a hundred thousand unknowns is reduced in this way to a few dozen oscillators. Everything above applies to each of them.

### The Mass Damper

Now the tower. Model it as 1000 kg on a spring with 2 Hz and 1% damping, and add 50 kg tuned to the same 2 Hz.

![The two modes, the response of the main mass with and without absorber, and the stroke of the absorber](../../../scripts/algorithms/dynamics_two_dof_modes/dynamics_two_dof_modes.png)

The one natural frequency splits into two, 1.79 and 2.24 Hz. In the first mode the small mass swings five times as far as the large one, in the same direction, in the second four times as far in the opposite direction.

If the absorber has no damping (red), something remarkable happens at exactly 2 Hz: the main mass stands still. The small one swings just so that its spring cancels the force. But the new peaks to either side are as bad as the old one, 56 against 50 times the static deflection. That is of use only for a machine whose speed never varies.

Wind contains many frequencies. Here the absorber needs damping, and the best choice, worked out by Den Hartog, is

$$
\frac{\omega_a}{\omega_1} = \frac1{1 + \mu},
\qquad \zeta_a = \sqrt{\frac{3\mu}{8(1 + \mu)^3}},
\qquad \mu = \frac{m_2}{m_1}
$$

For $\mu = 0.05$: tune to 0.952 of the frequency, with $\zeta_a = 0.127$. The peak falls from 50 to 5.9 (blue), with 5% additional mass. The right panel shows the bill. The absorber swings by up to 20 times the static deflection relative to the main mass, and there has to be room for that. Den Hartog's formulas hold for a harmonic force on an undamped main mass; with 1% of damping they are still very nearly right.

## A Word About Time Steps

For an irregular force, an earthquake for example, one integrates in time. The standard in structural dynamics is the method of Newmark. With its usual constants, the acceleration is taken as constant during each step, at the mean of its values at the two ends. The method is stable for any step size and conserves the energy of an undamped linear system exactly.

![Undamped oscillation computed with 10 and 20 steps per period, compared with the exact one](../../../scripts/algorithms/dynamics_sdof_response/time_step.png)

Stable is not the same as right. With 10 steps per period the height is perfect after five periods, and the clock is wrong. Each period comes out 3.2% too long, and the curve is almost a sixth of a period late. The error is about $(\omega_n\Delta t)^2/12$. Twenty steps reduce it to 0.8%, fifty to 0.13%. In an earthquake calculation a wrong period means a wrong place on the resonance curve. Choose the step for the highest frequency that matters.

## Where the Theory Ends

All this is linear. Springs must follow Hooke's law, which holds for small motions; a pendulum released at $90^\circ$ needs 18% longer than $2\pi\sqrt{L/g}$. Damping is rarely proportional to speed. Friction and the flexing of joints take a share of their own, and $\zeta$ is then a number fitted to one amplitude. And the force was given in advance. When the motion itself creates the force, as with a power line that gallops in the wind, energy can flow in without any resonance in the sense used here ([Flow-Induced Vibrations](../fluid_loading/flow_induced_vibrations.md)).

## Related Scripts

- [SDOF Vibration Response](../../../scripts/algorithms/dynamics_sdof_response/): computes the free and forced response of a single-degree-of-freedom mass–spring–damper and checks the Newmark-β integrator against the closed-form free response.
- [Two-DOF Normal Modes and Tuned Mass Damper](../../../scripts/algorithms/dynamics_two_dof_modes/): solves the generalized eigenproblem of a two-degree-of-freedom spring–mass chain and uses it to explain the tuned mass damper.
- [Double Pendulum from Lagrange's Equations](../../../scripts/algorithms/dynamics_double_pendulum_lagrange/): integrates the Lagrange equations of a planar double pendulum and compares its small-amplitude motion with the normal modes of the linearized equations.
- [Jeffcott Rotor and Campbell Diagram](../../../scripts/algorithms/rotor_jeffcott_campbell/): computes the unbalance response of a Jeffcott rotor, amplitude and phase against speed for several damping ratios, and the Campbell diagram of an overhung disk whose gyroscopic moment splits each whirl mode into a forward and a backward branch.

## Exercises

**Exercise 1.** In a test the peaks fall from 12 mm to 3 mm over four cycles. Find $\delta$ and $\zeta$.

<details>
<summary>Answer</summary>

$\delta = \tfrac14\ln4 = 0.347$ and $\zeta = \delta/\sqrt{4\pi^2 + \delta^2} = 0.055$.

</details>

**Exercise 2.** The mounts of the isolated machine are made of rubber with $\zeta = 0.1$ and the same stiffness. What reaches the floor now? What would the transmissibility be at resonance, and why does one accept the damping?

<details>
<summary>Answer</summary>

With $r = 2.769$, $2\zeta r = 0.554$ and $\mathcal{T} = 1.143/6.690 = 0.171$, so 85 N instead of 75 N.

At $r = 1$ it is $\sqrt{1.04}/0.2 = 5.1$. Without damping the amplitude would keep growing for as long as the machine lingers there. The damping pays for itself at every start and stop.

</details>

**Exercise 3.** A footbridge has a natural frequency of 1.9 Hz and $\zeta = 0.005$. A walking person exerts a force of 280 N amplitude on it at just this frequency. The bridge behaves like a mass of 40 000 kg. Find the steady amplitude and the acceleration. (The figures are illustrative.)

<details>
<summary>Answer</summary>

$\omega_n = 11.94$ rad/s and $`k = 40\,000(11.94)^2 = 5.70`$ MN/m. The static deflection is 0.049 mm, and resonance multiplies it by 100: 4.9 mm. The acceleration is $11.94^2(0.0049) = 0.70$ m/s², which walkers find unpleasant.

A person needs about $1/(\pi\zeta) = 64$ cycles to build it up and may be across before that.

</details>

**Exercise 4.** A car body of 1200 kg rests on four springs and sinks by 120 mm under its own weight. Find its natural frequency. What happens to it with four passengers of 75 kg each?

<details>
<summary>Answer</summary>

$\omega_n = \sqrt{9.81/0.12} = 9.04$ rad/s, or 1.44 Hz. With 1500 kg on the same springs the frequency falls by the factor $\sqrt{1200/1500} = 0.894$, to 1.29 Hz.

</details>

**Exercise 5.** For the undamped absorber show that the main mass stands still at $\omega = \sqrt{k_2/m_2}$. How far does the absorber swing if $F_0 = 1000$ N?

<details>
<summary>Answer</summary>

The second equation of motion is $(k_2 - m_2\omega^2)X_2 = k_2X_1$. At this frequency the bracket is zero, so $X_1 = 0$.

The first one becomes $-k_2X_2 = F_0$. With $k_2 = 50(2\pi \times 2)^2 = 7896$ N/m, $X_2 = -127$ mm. The minus sign says that the absorber moves against the force.

</details>

## References

- S. S. Rao, *Mechanical Vibrations*, 6th ed., Pearson, 2017.
- D. J. Inman, *Engineering Vibration*, 4th ed., Pearson, 2014.
- W. T. Thomson and M. D. Dahleh, *Theory of Vibration with Applications*, 5th ed., Prentice Hall, 1998.
- J. P. Den Hartog, *Mechanical Vibrations*, 4th ed., McGraw-Hill, 1956.
- A. K. Chopra, *Dynamics of Structures*, 5th ed., Pearson, 2017.
- N. M. Newmark, "A method of computation for structural dynamics", *Journal of the Engineering Mechanics Division, ASCE*, 85(EM3), 67–94, 1959.
- R. D. Blevins, *Flow-Induced Vibration*, 2nd ed., Van Nostrand Reinhold, 1990.
