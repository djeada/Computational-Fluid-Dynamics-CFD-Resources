# Gears and Transmissions

A small motor of 15 kW turns at 1500 revolutions per minute. A winch needs its drum to turn slowly and pull hard. The power is right, but it comes in the wrong form: too much speed, too little moment. A pair of toothed wheels exchanges the one for the other and loses one or two percent on the way.

That it runs smoothly is less obvious than it looks. Cut some teeth of any shape into two wheels and they will turn each other, with a rattle. For the speed to be steady at every instant, the flanks must have a special shape. This note finds that shape, then designs the first stage of the winch, and ends with a gear whose axles themselves go round in circles.

## What a Tooth Has to Do

Two wheels turn at $\omega_1$ and $\omega_2$, and at some moment two flanks touch. The flanks neither separate nor press into each other, so at the point of contact both move equally fast along the common normal. The normal passes the two axles at the distances $h_1$ and $h_2$, which gives

$$
\omega_1 h_1 = \omega_2 h_2
$$

The normal cuts the line between the axles in the same ratio. So the ratio of the speeds is constant only if this normal always passes through one fixed point on that line. This is the **pitch point**, and the statement is called the fundamental law of gearing. The two circles through the pitch point roll on each other like wheels without teeth. They are the **pitch circles**.

Which curves do that? Wind a string around a circle and unwind it, keeping it taut. Its end draws an **involute**. The string is always tangent to the circle and always at right angles to the curve.

![An involute drawn by an unwound string, and two gears in mesh with the line on which they touch](../../../scripts/plots/gears_involute_profile/gears_involute_profile.png)

Now give both wheels involute flanks, each unwound from its own **base circle** (dotted in the right panel). The common normal must be a taut string for both. There is just one such line, the tangent to the two base circles, like a crossed belt. It stands still in space, and so does the point where it cuts the line between the axles. The law is satisfied.

The angle of this line, the **pressure angle** $\alpha$, is $20^\circ$ in most gears. The base circle then has the radius $r_b = r\cos\alpha$, with $r$ the radius of the pitch circle. Three gifts come with the involute. The force keeps its direction. The ratio stays right if the axles are mounted slightly too far apart, since the base circles do not change. And a straight-sided cutter produces wheels with any number of teeth.

Only at the pitch point do the flanks roll. Before and after it they also slide, faster the further away. That is where the oil is needed.

## Sizes

The size of a tooth is given by the **module** $m$, the pitch diameter divided by the number of teeth $N$. Only wheels with the same module and pressure angle fit together. A standard tooth stands one module above the pitch circle and goes $1.25$ modules below it.

For the first stage of the winch we choose a module of 4 mm, 20 teeth on the pinion and 60 on the gear:

$$
d_1 = 4 \times 20 = 80\ \text{mm},
\qquad d_2 = 240\ \text{mm},
\qquad \frac{\omega_1}{\omega_2} = \frac{N_2}{N_1} = 3
$$

The axles are 160 mm apart. The gear turns at 500 rpm.

Before one pair of teeth separates, the next must have met. Contact begins and ends where the tip circles cut the line of action, on the red line in the figure. Neighbouring flanks follow each other along that line at the distance $p_b = \pi m\cos\alpha$. The length of contact divided by this distance is the **contact ratio**:

$$
\epsilon = \frac{\sqrt{r_{a1}^2 - r_{b1}^2} + \sqrt{r_{a2}^2 - r_{b2}^2} - C\sin\alpha}{\pi m\cos\alpha}
$$

with the tip radii $r_a$, the base radii $r_b$ and the distance $C$ of the axles. For the 20 and 40 teeth in the figure it is $19.31/11.81 = 1.64$, for our winch 1.67. A value of 1.67 means that two pairs share the load for 67% of the time. Below about 1.2 the gear becomes noisy.

## Too Few Teeth

A large ratio in one stage wants a tiny pinion. There is a limit.

![A pinion with eight teeth cut into by its gear, and the fewest teeth a pinion may have](../../../scripts/plots/gears_involute_profile/gear_interference.png)

The left panel puts a pinion of 8 teeth together with a gear of 40. The red dots mark places where the tip of the gear would lie inside the pinion. An involute exists only outside its base circle. Below it, the tip of the gear meets metal that was never meant to touch it. In the workshop the cutter removes that metal, and leaves a tooth with a thin waist.

It begins when the tip circle of the gear passes the point where the line of action touches the base circle of the pinion. For the gear ratio $i$ this gives the smallest pinion

$$
N_{\min} = \frac{2}{(1 + 2i)\sin^2\alpha}\left(i +
\sqrt{i^2 + (1 + 2i)\sin^2\alpha}\right)
$$

plotted on the right. For $20^\circ$ it is 13 teeth for equal wheels, 15 for our ratio of 3, and 18 against a straight rack. Our 20 are safe. If fewer are needed, the cutter is held a little further out, which shifts the whole profile (it needs a partner cut to match).

## The Force on a Tooth

The pinion rim moves at

$$
v = \pi d_1 n = \pi \times 0.080 \times 25 = 6.28\ \text{m/s}
$$

so 15 kW need the tangential force $`F_t = 15\,000/6.28 = 2387`$ N. But flanks can only push along the line of action. To get $F_t$ along the rim, the tooth has to push harder and at an angle:

$$
F = \frac{F_t}{\cos\alpha} = 2541\ \text{N},
\qquad F_r = F_t\tan\alpha = 869\ \text{N}
$$

![Forces on a pinion tooth to scale, and the bending stress at its root against the module](../../../scripts/plots/gears_involute_profile/tooth_load.png)

The left panel shows the push of the gear on the pinion. The part $F_r$ does no work. It tries to force the wheels apart, bends the shafts and loads the [bearings](./bearings.md). A designer who sizes the bearings for $F_t$ alone is 6% short.

### Will It Break?

Wilfred Lewis looked at the tooth in 1892 as a short beam held at its root and bent by $F_t$ at its tip. With the width $b$ and all lengths of the tooth in proportion to the module, the stress at the root is

```math
\sigma = \frac{F_t}{b\, m\, Y}
```

The number $Y$ contains the shape. For $20^\circ$ teeth it is

| $N$ | 12 | 15 | 17 | 20 | 24 | 30 | 38 | 50 | 60 | 100 | rack |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $Y$ | 0.245 | 0.290 | 0.303 | 0.322 | 0.337 | 0.359 | 0.384 | 0.409 | 0.422 | 0.447 | 0.485 |

With a width of 40 mm,

$$
\sigma = \frac{2387}{0.040 \times 0.004 \times 0.322} = 46\ \text{MPa}
$$

In motion it is worse. Teeth are never perfect, and each pair meets with a small blow. Barth's old rule for cut teeth multiplies by $(6.1 + v)/6.1$ with $v$ in m/s, here 2.03, which makes 94 MPa. Fine ground teeth do better.

The right panel shows the stress against the module, for the same teeth numbers and a width of ten modules. The larger tooth is thicker, and its larger wheel needs less force for the same moment. At standstill the stress falls with the cube of the module: 5 mm instead of 4 cuts it to about half. Small steps in the module do a lot.

Every tooth is bent once per turn, 90 000 times per hour at the pinion, so the stress has to be compared with a [fatigue](../strength_materials/fatigue.md) strength. And Lewis' formula is only the beginning. It leaves out the notch at the root and the pressure between the flanks, which after long running breaks small pits out of the surface. In hardened gears these pits often decide. The standards AGMA 2001 and ISO 6336 treat both and add factors for shocks, misalignment and accuracy.

## Other Kinds of Wheels

|  | Axles | Ratio of one stage | Efficiency |
| --- | --- | --- | --- |
| spur | parallel | up to about 6 | 98–99% |
| helical | parallel | up to about 10 | 97–99% |
| bevel | crossing in one point | up to about 6 | 97–99% |
| worm | crossing at a distance | 5 to 100 | 40–90% |

(Typical values.) **Helical** teeth run at an angle $\psi$ to the axle. A tooth comes into contact at one end and the contact moves across, so the load is taken over gently and the gear is quiet. The price is an axial push $F_t\tan\psi$ that a bearing must hold. Reversing gears in cars are often straight, and one can hear it.

A **worm** is a screw that turns a wheel. One turn moves the wheel on by one tooth per thread, so a single thread and 40 teeth give a ratio of 40. But the flanks slide all the way. The efficiency is that of a [screw](../statics/friction.md#screws), $\tan\lambda/\tan(\lambda + \phi)$ with the lead angle $\lambda$ and the friction angle $\phi$, and what was said there holds here too. If the wheel cannot drive the worm backwards, more than half of the power is lost.

## Trains

For the drum of the winch a ratio of 3 is not enough. Several stages in a row multiply their ratios: $3 \times 4 \times 4 = 48$, at an efficiency of about $`0.98^3 = 94\%`$. The torque grows by the same factor, so each stage has larger teeth than the one before. One stage of 48 would need a gear with nearly a thousand teeth.

A wheel put between two others changes the direction and nothing else, whatever its size.

### A Gear That Goes Around

In a planetary gear a **sun** drives several **planets**, which roll inside a toothed **ring**. The planets sit on a **carrier**, and the carrier turns as well.

![A planetary gear with a held ring, and the velocities along its radius](../../../scripts/plots/gears_involute_profile/planetary_gear.png)

With a sun of 24 teeth, planets of 18 and a ring of 60, hold the ring and turn the sun at 3000 rpm. The right panel gives the answer without a formula. Where a planet touches the sun it moves as fast as the sun's edge, 15.1 m/s. Where it touches the ring it stands still. Its axle is in the middle, so it moves half as fast, 7.5 m/s. The axle is at the radius 84 mm, and so the carrier turns at 857 rpm. The ratio is 3.5.

The general rule comes from sitting on the carrier. From there, all axles stand still and the gear is an ordinary train, in which the sun turns the ring backwards through the planets:

$$
\frac{\omega_{\text{ring}} - \omega_{\text{carrier}}}{\omega_{\text{sun}} - \omega_{\text{carrier}}} = -\frac{N_{\text{sun}}}{N_{\text{ring}}}
$$

This is the Willis equation. It has three speeds and is one equation, so two have to be given. Holding the ring gives $1 + 60/24 = 3.5$, holding the sun and driving the ring $1 + 24/60 = 1.4$, and holding the carrier $-2.5$, backwards. One set of wheels has three gears, chosen by brakes and clutches. Automatic gearboxes work like this. If none is held, the gear adds two speeds, which is what hybrid cars use to join an engine and a motor.

For the parts to fit, $N_{\text{ring}} = N_{\text{sun}} + 2N_{\text{planet}}$, and for $k$ evenly spaced planets $(N_{\text{sun}} + N_{\text{ring}})/k$ must be a whole number: $84/3 = 28$. With 25 and 61 teeth, three planets could not be mounted evenly.

## Related Scripts

- [Involute Gear Geometry](../../../scripts/plots/gears_involute_profile/): draws the involute, the meshing and interfering teeth, the tooth force and the planetary gear of this note to scale.

## Exercises

**Exercise 1.** Two gears with the module 3 mm have 18 and 54 teeth. Find the diameters, the distance of the axles, and the outer and root diameter of the pinion. Is the pinion large enough?

<details>
<summary>Answer</summary>

54 and 162 mm, 108 mm apart. The pinion measures $54 + 6 = 60$ mm outside and $54 - 7.5 = 46.5$ mm at the root. For a ratio of 3 at least 15 teeth are needed, so it is.

</details>

**Exercise 2.** The axles of the winch stage are mounted 161 mm apart instead of 160. What happens to the ratio, the pressure angle and the contact ratio?

<details>
<summary>Answer</summary>

The base circles, 37.59 and 112.76 mm, are unchanged, and so is the ratio, 3. The line of action is steeper: $\cos\alpha = 150.35/161$ gives $\alpha = 20.95^\circ$. The contact ratio falls to

```math
\frac{22.87 + 51.58 - 161\sin 20.95^\circ}{11.81} = \frac{16.88}{11.81} = 1.43
```

The gear runs correctly, with more play and less overlap.

</details>

**Exercise 3.** A helical pinion has 30 teeth, the module 3 mm measured at right angles to the teeth, $\psi = 25^\circ$, and passes on 10 kW at 1000 rpm. Find its diameter and the tangential and axial force.

<details>
<summary>Answer</summary>

Along the circumference the teeth are spaced more widely, $m_t = 3/\cos 25^\circ = 3.310$ mm, so $d = 99.3$ mm. The torque is $`10\,000/104.7 = 95.5`$ N·m, $F_t = 2 \times 95.5/0.0993 = 1923$ N and $F_a = 1923\tan 25^\circ = 897$ N.

</details>

**Exercise 4.** In the planetary gear of this note the sun turns at 3000 rpm and a second motor turns the ring. Which ring speed makes the carrier stand still? Which doubles its 857 rpm?

<details>
<summary>Answer</summary>

Solved for the carrier, the Willis equation is $\omega_{\text{carrier}} = (24\omega_{\text{sun}} + 60\omega_{\text{ring}})/84$. It stands still for $\omega_{\text{ring}} = -1200$ rpm. For 1714 rpm the ring must turn at $`(84 \times 1714.3 - 72\,000)/60 = 1200`$ rpm, with the sun.

</details>

**Exercise 5.** A worm with one thread, a lead angle of $4.5^\circ$ and $\mu = 0.08$ drives a wheel with 40 teeth. It receives 1.5 kW at 1450 rpm. Find the torque of the wheel. Does the drive hold a hanging load?

<details>
<summary>Answer</summary>

$\phi = 4.57^\circ$ and $\eta = \tan 4.5^\circ/\tan 9.07^\circ = 0.493$. The worm has $1500/151.8 = 9.88$ N·m, the wheel $`9.88 \times 40 \times 0.493 = 195`$ N·m at 36.25 rpm. On paper $\lambda < \phi$ and the drive holds, by less than a tenth of a degree. Vibration or better oil would let it creep, so it needs a brake.

</details>

## References

- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
- Norton, R. L., *Machine Design: An Integrated Approach*, 5th ed., Pearson, 2014.
- Litvin, F. L., and Fuentes, A., *Gear Geometry and Applied Theory*, 2nd ed., Cambridge University Press, 2004.
- Uicker, J. J., Pennock, G. R., and Shigley, J. E., *Theory of Machines and Mechanisms*, 5th ed., Oxford University Press, 2017.
- Dudley, D. W., *Handbook of Practical Gear Design*, CRC Press, 1994.
- ANSI/AGMA 2001-D04, *Fundamental Rating Factors and Calculation Methods for Involute Spur and Helical Gear Teeth*, American Gear Manufacturers Association, 2004.
