# Airplane Stability and Control

Load two heavy suitcases into the very back of a small airplane, more than the handbook allows, and take off. At first nothing seems wrong. Then a gust lifts the nose a little, and instead of coming down again, the nose goes on rising. The pilot pushes it down and it goes on falling. The wings and the tail are the same as yesterday. Only the centre of gravity has moved, by perhaps thirty centimetres.

This note explains why those centimetres matter. It finds the one point on the airplane ahead of which the centre of gravity has to stay, then lets the airplane move and looks at how it nods, wallows and rolls when it is left alone. The aircraft is the one from [How Airplanes Fly](how_airplanes_work.md): 1100 kg, flying at 55 m/s near the ground.

## A Gust from Below

Suppose the airplane flies in balance, and a gust from below raises its angle of attack by $2^\circ$. Every lifting surface now lifts more. The extra lift of each surface acts at its [aerodynamic centre](airfoil_design.md#the-point-that-moves-and-the-point-that-stays), and what matters is on which side of the centre of gravity that is.

![The extra lift of wing and tail in a gust, drawn to scale, with their arms, and the moment curves for three positions of the centre of gravity](../../../../scripts/algorithms/airplane_longitudinal_modes/airplane_static_margin.png)

On the left are the two extra forces, to scale. The wing gets 4306 N, acting 20 cm ahead of the centre of gravity. This turns the nose *up*, with a moment of 872 N m, and would increase the disturbance. The tail gets only 514 N, but 4.40 m behind the centre of gravity. This turns the nose *down*, with 2262 N m. The tail wins by 1390 N m, and the airplane turns back into its old attitude. A small force on a long arm beats a large one on a short arm.

An airplane whose first reaction opposes the disturbance is called **statically stable**.

## The Neutral Point

Now shift the centre of gravity back. The arm of the wing grows and that of the tail shrinks, and at some position the two moments cancel. The extra lift of wing and tail together then acts exactly at the centre of gravity. This is the **neutral point**, and we can find it as we would find a centre of mass.

Let positions be measured in fractions $h$ of the mean chord $\bar c$ from its leading edge. When the angle of attack changes by one radian, the lift coefficient of the wing changes by its slope $a_w$, acting at $h_{ac}$. The tail, with area $S_t$ and slope $a_t$ of its own, contributes

$$
a' = \eta \frac{S_t}{S}a_t\left(1 - \frac{d\varepsilon}{d\alpha}\right)
$$

acting a distance $l_t$ further back. Two effects make the tail weaker than its size. The air reaching it has been slowed by the fuselage, which the factor $\eta \approx 0.9$ describes. And it flies in the downwash of the wing. When the wing lifts more, the air behind it sinks faster by $d\varepsilon/d\alpha$ per unit of $\alpha$, so the tail feels only a part of the change. For the ideal wing the downwash far behind is $2C_L/(\pi AR)$, which makes $d\varepsilon/d\alpha = 2a_w/(\pi AR)$.

The weighted mean of the two positions is

$$
h_n = h_{ac} + \frac{a'}{a} \frac{l_t}{\bar c},
\qquad a = a_w + a'
$$

where $a$ is the slope of the whole airplane. The distance from the centre of gravity to the neutral point is the **static margin**, $SM = h_n - h$. The whole extra lift acts on this arm, so the pitching-moment coefficient $C_m$ (the moment divided by $\frac12\rho V^2S\bar c$, nose-up positive) changes with the angle of attack as

```math
C_{m\alpha} = -a\, SM
```

Our aircraft has $\bar c = 1.49$ m, $a_w = 4.11$, $h_{ac} = 0.20$, $S_t = 3.4$ m², $a_t = 4.0$ and $l_t = 4.6$ m, with $S = 16.2$ m² and $AR = 7.47$. The fuselage is counted with the wing; it moves $h_{ac}$ forward from the usual quarter chord. Then

```math
\frac{d\varepsilon}{d\alpha} = \frac{2 \times 4.11}{\pi \times 7.47} = 0.350,
\qquad
a' = 0.9 \times \frac{3.4}{16.2} \times 4.0 \times 0.650 = 0.491,
\qquad
a = 4.60
```

```math
h_n = 0.20 + \frac{0.491}{4.60} \times \frac{4.6}{1.49} = 0.20 + 0.33 = 0.53
```

The tail carries only a tenth of the extra lift, and yet it moves the neutral point back by a third of the chord. With the centre of gravity at $h = 0.336$ the margin is 0.193 and $C_{m\alpha} = -0.89$ per radian. As a check, $0.89 \times 0.0349 \times 1853 \times 16.2 \times 1.49 = 1390$ N m for our gust, the number found above.

The formula answers the question of the suitcases. The neutral point lies $0.193 \times 1.49 = 0.29$ m behind the centre of gravity. If the load moves it further back than that, $C_{m\alpha}$ becomes positive and every disturbance grows. Designers keep a margin of 5 to 20% of the chord.

## Balance Is Not Yet Stability

To fly at a constant angle, the moment must also be *zero*. The right panel above plots $C_m$ against the angle of attack for three positions of the centre of gravity. A stable airplane has a falling line. If this line is to cross zero at an angle where the wing lifts, it must start above zero. The moment at zero lift, $C_{m0}$, must be positive.

A cambered wing does the opposite. Its own moment is nose-down, $-0.05$ in our case. So the tail must be set to push *down* when the wing lifts nothing, at an angle about $3^\circ$ smaller than the wing. With this we get $C_{m0} = 0.06$. Look at any light aircraft from the side and you can see this difference.

The crossing point is moved with the elevator. A deflection $\delta_e$, counted positive with the trailing edge down, adds lift at the tail and a nose-down moment. For steady flight at a wanted $C_L$ both conditions must hold:

$$
C_{L\alpha}\alpha + C_{L\delta}\delta_e = C_L,
\qquad C_{m0} + C_{m\alpha}\alpha + C_{m\delta}\delta_e = 0
$$

with $\alpha$ counted from zero lift. With $C_{L\delta} = 0.43$ and $C_{m\delta} = -1.28$ per radian our aircraft needs $\delta_e = -0.5^\circ$ at 55 m/s ($C_L = 0.36$), and $-8.2^\circ$ at $C_L = 1.2$, close to the stall. To fly slowly the pilot has to pull.

How much, depends on the static margin. If the small lift of the elevator is neglected, eliminating $\alpha$ gives

$$
\frac{d\delta_e}{dC_L} \approx \frac{SM}{C_{m\delta}}
$$

At the neutral point the elevator no longer has to move at all, and test pilots find it in flight by extrapolating to that condition. In the other direction there is a limit too. With the centre of gravity 10% of the chord further *forward*, $-14.5^\circ$ are needed at $C_L = 1.2$. Go on, and the elevator reaches its stop before the nose is up for landing. So stability sets the rear limit of the centre of gravity, and control the forward one.

## Two Ways to Nod

Static stability says in which direction the airplane starts to turn. It does not say what happens then. For that we need the equations of motion: two forces, one moment, and the four variables forward speed $u$, vertical speed $w$, pitch rate $q$ and pitch angle $\theta$, all as small deviations from steady flight. In matrix form $\dot{\mathbf x} = A\mathbf x$, and the eigenvalues of $A$ tell the story. For our aircraft they come in two pairs so different that they hardly know of each other.

![Longitudinal eigenvalues, and the response to a small elevator step in the first seconds and over the following minutes](../../../../scripts/algorithms/airplane_longitudinal_modes/airplane_longitudinal_modes.png)

### The Short Period

The fast pair is $-4.07 \pm 3.83i$ per second. The airplane swings about its centre of gravity like a weathervane, and in the middle panel this is over within a second. There is no time for the speed to change, so we may hold it fixed. What is left is an oscillator for the angle of attack:

```math
\ddot\alpha + (4.12 + 1.73 + 2.30)\,\dot\alpha + (21.8 + 9.5)\,\alpha = 0
```

The spring is mostly the static margin: 21.8 s⁻² is $aSM$ turned into an angular acceleration. The three parts of the damping come from the tail, which is pushed up or down through the air as the airplane turns; from the downwash, which reaches the tail with a delay; and from the wing, whose lift moves the airplane away. The result is $\omega_n = \sqrt{31.3} = 5.6$ rad/s and a damping ratio $\zeta = 8.14/(2 \times 5.6) = 0.73$. A disturbance is halved in 0.17 s. The full equations give the same numbers to three digits.

### The Phugoid

The slow pair is $-0.015 \pm 0.210i$. Look at the right panel. Speed and pitch angle swing for minutes, half a cycle every fifteen seconds, while the angle of attack stays practically constant.

Lanchester explained this in 1908 without any matrix. Suppose the airplane is a little too fast. At constant angle of attack its lift is then larger than its weight, and it climbs. Climbing costs speed. Soon it is too slow, lifts too little, and sinks, gaining speed again. If drag and thrust cancel, the energy $\frac12V^2 + gh$ is constant, so at the height $\Delta h$ above the average $V^2 = U^2 - 2g\Delta h$. The lift goes with $V^2$, and therefore

$$
\Delta\ddot h = g\left(\frac{V^2}{U^2} - 1\right) = -\frac{2g^2}{U^2}\Delta h
$$

This is a pendulum with the frequency $`\omega = \sqrt2\,g/U`$ and the period

```math
T = \sqrt2\,\pi \frac{U}{g} = 0.453\, U \quad (U \text{ in m/s},\ T \text{ in s})
```

Mass, wing and shape have all dropped out. An airliner at 230 m/s takes 104 s for one swing. For our aircraft the formula gives 24.9 s, and the full equations 29.9 s. The angle of attack is not quite constant, and that accounts for the difference. The damping is feeble, 0.07, because only drag takes energy out of the motion. An aircraft with low drag has a weakly damped phugoid.

A pilot corrects the phugoid without noticing. The short period is another matter. It is as fast as human reactions, and it has to be well damped by nature or by a computer. Military specifications (MIL-F-8785C) ask for a phugoid damping ratio of at least 0.04 for the best grade, but for the short period of roughly a third or more.

## Moving the Centre of Gravity Back

![Longitudinal eigenvalues as the static margin shrinks, and the largest growth rate against the static margin](../../../../scripts/algorithms/airplane_longitudinal_modes/airplane_margin_sweep.png)

Here the centre of gravity is moved back step by step, from a margin of 30% (dark blue) to $`-10\%`$ (red). At first the short period only becomes slower: its two points slide down toward the axis. They meet at a margin of 6 to 7%, and the airplane no longer oscillates but returns lazily. One of the points then travels to the right.

The right panel shows the fastest growth. In front of the neutral point it is negative, everything dies out. Behind it, it shoots up. At $`-5\%`$ a disturbance doubles in 3.2 s, at $`-10\%`$ in 1.4 s. A pilot can hold the first for a while. The second leaves no time to look out of the window.

Some fighters are built this way on purpose. They turn faster and waste no lift on the tail, and a computer moves the control surfaces many times a second to replace the missing stability. What happens when it cannot move them fast enough is shown in [Static and Dynamic Stability of Oscillating Systems](pecking.md#when-the-elevator-is-too-slow).

## Sideways

Seen from above, the fin does for direction what the tailplane does for pitch. If the airplane slips to the right, the wind strikes the fin from the right and turns the nose into it. This is **weathercock stability**. The airplane has a second reaction, a roll, and it comes from the shape of the wing. With the tips raised by a dihedral angle $\Gamma$, a slip by an angle $\beta$ increases the angle of attack of the wing on the side of the slip by about $\beta\Gamma$. For $5^\circ$ each this is $0.4^\circ$. That wing lifts more, and the airplane rolls away from the slip. Swept wings, or a wing set high on the fuselage, do the same.

Three motions follow. The first is simple. A rolling airplane is stopped by its own wings, because the wing going down meets the air at a larger angle. The roll rate dies out in about a tenth of a second here, and when the pilot holds the ailerons still, the airplane keeps a constant roll rate.

![Sideslip and bank angle after a sideslip of five degrees, and the trade between spiral stability and Dutch-roll damping](../../../../scripts/algorithms/airplane_longitudinal_modes/airplane_lateral_modes.png)

The second is the **Dutch roll**, on the left. After a slip the nose swings back, overshoots and swings again, and the dihedral makes the wings rock along in step, a quarter turn behind, like a skater. (The derivatives used here are representative of small aircraft, not measured on one type.) The period is 2.1 s and the damping ratio 0.22.

The third is the **spiral**. After the Dutch roll has died out, look at the bank angle: $0.3^\circ$ remain, and they fade slowly, by half in 53 s. In a bank the airplane slips toward the low wing. The dihedral raises that wing, but the fin turns the nose into the slip, and the turn makes the *outer* wing faster, which steepens the bank. If the fin wins, the airplane tightens its turn by itself, very slowly at first. A pilot in cloud without a horizon may not feel it until it is too late.

The right panel shows the dilemma. Each point is an airplane with a different dihedral effect. Without any, the Dutch roll is well damped but the spiral diverges, doubling in about 20 s. With more, the spiral becomes stable and the Dutch roll suffers. A larger fin moves the airplane the other way. Many aircraft are given a slightly unstable spiral, since pilots correct it without effort. Swept wings bring much dihedral effect, and airliners use a **yaw damper**, a small computer moving the rudder, to quiet the Dutch roll.

All these results are for small deviations from steady flight with attached flow. A stalled or spinning airplane is a different animal.

## Related Scripts

- [Longitudinal Modes of a Light Aircraft](../../../../scripts/algorithms/airplane_longitudinal_modes/): computes the neutral point, the trim, both sets of modes and all figures of this note.
- [Static and Dynamic Stability Classification](../../../../scripts/plots/airplane_stability_classification/): shows the five kinds of motion after a disturbance.

## Exercises

**Exercise 1.** An aircraft has $S = 16$ m², $\bar c = 1.5$ m, a tail of 3.6 m² with $a_t = 4.3$, $\eta = 0.9$ and $d\varepsilon/d\alpha = 0.35$, placed 4.5 m behind the aerodynamic centre of the wing at $h_{ac} = 0.22$. The wing slope is 4.4. Find $h_n$. Where may the centre of gravity be at most, if a margin of 5% is wanted?

<details>
<summary>Answer</summary>

$a' = 0.9 \times (3.6/16) \times 4.3 \times 0.65 = 0.566$ and $a = 4.966$. Then $h_n = 0.22 + (0.566/4.966) \times 3 = 0.562$, and the rear limit is $h = 0.512$, or 0.77 m behind the leading edge of the mean chord.

</details>

**Exercise 2.** The neutral point of an aircraft is 0.62 m and its centre of gravity 0.45 m behind the leading edge of the mean chord of 1.5 m. The lift slope is 5.2. Find the static margin and $C_{m\alpha}$. A passenger of 80 kg moves back by 1.5 m in this 1200 kg aircraft. What is the margin now?

<details>
<summary>Answer</summary>

$SM = 0.17/1.5 = 0.113$ and $C_{m\alpha} = -5.2 \times 0.113 = -0.59$. The centre of gravity moves by $80 \times 1.5/1200 = 0.10$ m, and the margin falls to $0.07/1.5 = 0.047$. More than half of it is gone.

</details>

**Exercise 3.** An aircraft has $C_{m0} = 0.06$, $C_{m\alpha} = -1.0$ and $C_{m\delta} = -1.31$ per radian. Which elevator angle holds it at $\alpha = 5^\circ$ from zero lift? Which way does the pilot move the stick?

<details>
<summary>Answer</summary>

$\delta_e = -(0.06 - 1.0 \times 0.0873)/(-1.31) = -0.0208$ rad $= -1.2^\circ$. The trailing edge goes up, which pushes the tail down. The pilot pulls.

</details>

**Exercise 4.** Model gliders are often built with a very light tail on a long boom. If the tail area is halved and the arm doubled, what happens to the neutral point, and what to the tail's part in the damping of the short period?

<details>
<summary>Answer</summary>

The product of area and arm is unchanged, so $a'l_t$ stays the same and the neutral point hardly moves (through the small change of $a$ it moves back a little). The damping comes from the vertical speed of the tail, $ql_t$, which makes a force proportional to $S_tl_t$ and a moment proportional to $S_tl_t^2$. It doubles. A long tail damps better for the same margin.

</details>

**Exercise 5.** Estimate the phugoid period at 60 m/s and the height difference between the top and the bottom of a swing in which the speed varies between 55 and 65 m/s.

<details>
<summary>Answer</summary>

$T = 0.453 \times 60 = 27$ s. The energy gives $\Delta h = (65^2 - 55^2)/(2 \times 9.81) = 61$ m. That would be alarming close to the ground, but in 13 seconds a pilot can easily prevent it.

</details>

## References

- Etkin, B., and Reid, L. D., *Dynamics of Flight: Stability and Control*, 3rd ed., Wiley, 1996.
- Nelson, R. C., *Flight Stability and Automatic Control*, 2nd ed., McGraw-Hill, 1998.
- Cook, M. V., *Flight Dynamics Principles*, 3rd ed., Butterworth-Heinemann, 2013.
- Anderson, J. D., Jr., *Aircraft Performance and Design*, McGraw-Hill, 1999.
- Lanchester, F. W., *Aerodonetics*, Constable, London, 1908.
- U.S. Department of Defense, *Military Specification: Flying Qualities of Piloted Airplanes*, MIL-F-8785C, 1980.
