# Friction

A ladder leans against a wall. You test it with your foot on the lowest rung, and it stands. You climb, and near the top, when it is too late to change your mind, the foot slides away. Nothing about the ladder has changed on the way up, nor has the floor. What has changed is how much the floor is asked to do.

Friction is unlike the other forces of statics. A weight has a value. Friction has a limit, and below that limit it takes whatever value the balance requires. This note starts from the ladder and then looks at machines that live on friction: wedges that stay where they are driven, screws that hold a car, and a rope that lets one hand hold a ship.

## The Law and Its Two Halves

Press a block to the floor with a normal force $N$ and push it sideways, harder and harder. At first it does not move, so the floor must push back exactly as hard as we do. At some point it breaks loose, and then the resistance stays roughly constant, a little lower than its peak. Experiments going back to Amontons (1699) and Coulomb (1785) condense this into

$$
F \le \mu_s N \quad \text{at rest},
\qquad F = \mu_k N \quad \text{when sliding}
$$

with the friction directed against the sliding, or against the sliding that is about to happen. The numbers $\mu_s$ and $\mu_k$ depend on the pair of surfaces, but hardly on the area of contact or the speed.

![Friction against the push on a block, the holding ratio of a rope around a bollard, and the efficiency of a screw](../../../scripts/plots/statics_friction_curves/statics_friction_curves.png)

The left panel shows this for a block of 100 N with $\mu_s = 0.5$ and $\mu_k = 0.4$. On the blue line friction equals the push, whatever that is. At 50 N it reaches its limit and drops to 40 N. (The drop is what makes brakes squeal and violins sound: the surfaces stick, slip, and stick again.)

The most common mistake with friction is to read the first half of the law as an equation. A block pushed with 20 N feels 20 N of friction, not 50. The value $\mu_s N$ is only reached when sliding is about to begin.

Coefficients scatter widely with finish, dirt, moisture and temperature. These are typical ranges for dry surfaces, good for estimates. A design needs values measured for the actual pair, taken at the unfavourable end.

| Surfaces, dry | $\mu_s$ | $\mu_k$ |
| --- | --- | --- |
| steel on steel | 0.5–0.8 | 0.4–0.6 |
| tyre on asphalt or concrete | 0.8–1.0 | 0.6–0.8 |
| wood on wood | 0.25–0.5 | 0.2–0.4 |
| brake lining on cast iron | 0.35–0.5 | 0.3–0.45 |
| PTFE on steel | 0.04–0.1 | 0.04–0.1 |

## The Ladder

The ladder is 5 m long, weighs $20 \times 9.81 = 196$ N and leans at an angle $\theta$ to the floor. A person of 80 kg, 785 N, stands at a fraction $s$ of its length. Take the wall as smooth. It can then only push horizontally, with a force $P$, so the floor must carry the whole weight, $N = 981$ N, and its friction must balance the wall, $F = P$.

Moments about the foot give $P$. The wall pushes at the height $L\sin\theta$; the weights have the arms $\tfrac{1}{2}L\cos\theta$ and $sL\cos\theta$:

```math
F = P = \frac{\tfrac{1}{2} W_{\text{ladder}} + s\,W_{\text{person}}}{\tan \theta}
```

Here is the answer to the riddle. $N$ does not depend on $s$, but $F$ grows with every rung.

![Forces on a ladder that is about to slip, and the friction ratio needed at the foot against the height of the climber](../../../scripts/plots/statics_friction_curves/ladder_climb.png)

The right panel plots the ratio $F/N$ that the foot needs. On a floor that can give 0.3, a ladder at $65^\circ$ slips when the person is 68% of the way up. There $F = (98 + 534)/2.145 = 294$ N, just 0.3 of 981 N. At $55^\circ$ it ends at 41%. At $75.5^\circ$ even the top needs only 0.23. The usual advice to put the foot out by a quarter of the height amounts to $76^\circ$.

The length has cancelled, and so has the size of $g$. Would a heavier person be safer, pressing the foot down harder? No. For someone much heavier than the ladder, the ratio at the top approaches $1/\tan\theta$ from below.

## The Angle of Friction

Add the normal force and the friction to one contact force. When sliding is about to begin, that force leans away from the normal by the **angle of friction**

$$
\phi = \tan^{-1} \mu_s
$$

The contact holds as long as the force it must supply stays within this angle, inside a cone around the normal. For $\mu_s = 0.3$ the angle is $16.7^\circ$.

This turns many friction problems into geometry. A block on a slope must be held by a vertical force, equal and opposite to its weight. The vertical is inclined to the normal of the slope by the angle $\theta$ of the slope. So the block slides when $\theta > \phi$, whatever it weighs. Tilting a board until things slide is a way to measure $\mu_s$.

If a horizontal force $P$ also acts on the block, the contact force may lean by $\phi$ to either side, and there is a whole range in which the block rests:

$$
W \tan(\theta - \phi) \le P \le W \tan(\theta + \phi)
$$

For 200 N on a slope of $25^\circ$ with $\mu_s = 0.4$ ($\phi = 21.8^\circ$), that is from 11 to 213 N. Friction makes the answer to "which force holds the block?" an interval. (The upper limit requires $\theta + \phi < 90^\circ$; beyond that no horizontal force moves the block up. It jams.)

## Slide or Tip?

Push a tall crate and it may fall over before it slides. A crate of $W = 1000$ N is $b = 1$ m wide and is pushed at a height $h = 1.5$ m, with $\mu_s = 0.4$. It slides at $\mu_s W = 400$ N. It tips about its front edge when the push turns it more strongly than the weight holds it:

$$
Ph = \frac{Wb}{2} \quad \implies \quad P = \frac{Wb}{2h} = 333\ \text{N}
$$

The smaller number wins, so the crate tips.

![A crate pushed at two strengths, with the floor force moving to the edge, and a map of sliding and tipping](../../../scripts/plots/statics_friction_curves/slide_or_tip.png)

Watch the orange arrow in the left panel. The floor pushes back with 1000 N in both cases, but not in the same place. Balance of moments puts it at a distance $Ph/W$ ahead of the centre: 0.225 m for 150 N, and 0.5 m, the edge, for 333 N. A free-body diagram with the normal force fixed under the centre of the crate cannot balance, and hides the danger.

Weight cancels when the two limits are compared. The crate tips first if $\mu_s > b/(2h)$, the curve in the right panel. Good grip is no friend here. Push lower.

## Wedges

A wedge of angle $\alpha$ is driven under a load $W$ that can only move up and down. Both faces of the wedge rub, with the same $\phi$. The upper contact force leans from the vertical by $\alpha + \phi$, and the balance of the load gives its horizontal part, $W\tan(\alpha + \phi)$. The floor adds $W\tan\phi$. So driving takes

$$
P = W\left[\tan(\alpha + \phi) + \tan \phi\right]
$$

To pull it out, friction reverses on both faces:

$$
Q = W\left[\tan(\phi - \alpha) + \tan \phi\right]
$$

For $W = 5$ kN, $\alpha = 10^\circ$ and $\mu = 0.3$, driving takes 4.01 kN and pulling 2.09 kN.

![Force to drive a wedge and to pull it out, against its angle](../../../scripts/plots/statics_friction_curves/wedge_forces.png)

As long as $Q$ is positive the wedge stays put when left alone; it is **self-locking**. The orange line crosses zero at $\alpha = 2\phi$, here $33^\circ$. There are two faces that would have to slip, which is why it is twice the angle of friction. A steeper wedge shoots out when the hammer is lifted, and an oily one does at a much smaller angle: for $\mu = 0.05$ the limit is $5.7^\circ$.

## Screws

A screw is a wedge wound round a cylinder. Unroll one turn of the thread, with mean radius $r$ and lead $l$ (the advance per turn), and it is a slope with the angle $\lambda = \tan^{-1}(l/(2\pi r))$. The nut is the block on it, loaded by $W$ and pushed horizontally by the turning moment $M/r$. The limits for the block on a slope give at once

$$
M_{\text{raise}} = Wr \tan(\phi + \lambda),
\qquad M_{\text{lower}} = Wr \tan(\phi - \lambda)
$$

for a square thread without collar friction. If $\lambda < \phi$, the load has to be wound down; it does not come by itself. A car jack relies on this.

It has a price. The efficiency, useful work over work put in, is

$$
\eta = \frac{Wl}{2\pi M_{\text{raise}}} = \frac{\tan \lambda}{\tan(\lambda + \phi)}
$$

At the limit of self-locking, $\lambda = \phi$, it equals $(1 - \mu^2)/2$. **A screw that holds its load by itself wastes more than half of the work.** In the right panel of the first figure the thick parts of the curves mark the self-locking range, and all of them lie below the dotted line at 50%. A ball screw avoids friction and reaches far higher values, but it needs a brake.

Ordinary threads have sloping flanks, which press harder for the same load. Replacing $\mu$ by $\mu/\cos 30^\circ$ for metric threads accounts for it approximately. The underside of a bolt head rubs as well, and usually takes about as much of the tightening moment as the thread.

## A Rope Around a Post

A rope lies around a post over an angle $\beta$, pulled gently at one end with $T_1$. How much can it hold at the other end?

Look at a tiny piece that covers the angle $d\theta$. The tension at its two ends points in slightly different directions, and together they press it against the post with $`dN = T\,d\theta`$. Friction can take up $`\mu\,dN`$, so the tension can rise by $`dT = \mu T\,d\theta`$ along the piece. A quantity that grows in proportion to itself grows exponentially:

```math
\frac{T_2}{T_1} = e^{\mu\beta}
```

with $\beta$ in radians. The radius of the post does not appear.

With $\mu = 0.3$ one turn multiplies the pull by 6.6, two turns by 43, and two and a half by 111. A sailor who pulls with 50 N holds 5.57 kN, more than half a tonne. The middle panel of the first figure shows the lines on a logarithmic scale; note how much the coefficient matters. After three turns, $\mu = 0.1$ gives a factor of 7 and $\mu = 0.5$ one of 12 000.

A flat belt that drives a pulley works the same way. The moment it passes on is $(T_2 - T_1)r$, and it slips when the ratio of the tensions reaches $e^{\mu\beta}$. A V-belt wedges itself into its groove, which multiplies $\mu$ by $1/\sin\gamma$ for a groove of angle $2\gamma$, about three for $38^\circ$. At high speed the belt is flung outwards and loses grip.

## Rolling

A wheel that rolls does not slide, so where does its resistance come from? The wheel and the ground deform. The contact force moves a small distance $a$ ahead of the axle, and turns the wheel back with $Wa$. To keep it rolling takes a force at the axle of about

```math
P = W\, \frac{a}{r} = C_{rr} W
```

Typical values of $C_{rr}$ are 0.001 for steel wheels on rails and 0.01 for car tyres on asphalt. A car of 1500 kg needs about 150 N, against some 10 kN to drag it with locked wheels. In a tyre the lost energy heats the rubber as it is squeezed and released.

## Where the Law Ends

Coulomb's law is a summary of experiments and not a law of nature. On the scale of the surface, only the tips of the roughness touch. More load flattens more tips, so the true contact area grows with the load, and with it the friction. The law fails where this picture does: for soft rubber, whose coefficient falls with pressure; for clean metals, which weld together; for surfaces kept apart by a film of oil, where the friction is that of a [viscous fluid](../../fluid_mechanics/fluid_properties/viscosity.md) and depends on speed.

In indeterminate structures it has another limit. The law says how large friction can be, not how large it is. A ladder at rest against a *rough* wall has four unknown contact forces and three equations, and statics cannot tell how the two contacts share the task.

## Related Scripts

- [Friction Curves](../../../scripts/plots/statics_friction_curves/): computes the block, the ladder, the crate, the wedge, the screw and the rope of this note.

## Exercises

**Exercise 1.** A crate of 50 kg lies on a ramp of $20^\circ$ with $\mu_s = 0.3$. Does it stay? What force along the ramp just holds it, and what force starts to push it up?

<details>
<summary>Answer</summary>

$20^\circ > 16.7^\circ$, so it slides. $W\sin 20^\circ = 167.8$ N and $\mu_s W\cos 20^\circ = 138.3$ N. It is held by $167.8 - 138.3 = 29.5$ N and starts up at $167.8 + 138.3 = 306$ N.

</details>

**Exercise 2.** How many turns around a bollard with $\mu = 0.25$ let 100 N hold 10 kN?

<details>
<summary>Answer</summary>

$\beta = \ln(100)/0.25 = 18.4$ rad, or 2.93 turns. Three full turns give a factor of 111, enough for 11.1 kN.

</details>

**Exercise 3.** The square thread of a jack has a mean diameter of 30 mm, a lead of 6 mm and $\mu = 0.15$. It lifts 20 kN. Find the moments for raising and lowering and the efficiency.

<details>
<summary>Answer</summary>

$\lambda = \tan^{-1}(6/(2\pi \times 15)) = 3.64^\circ$ and $\phi = 8.53^\circ$. $`M_{\text{raise}} = 20\,000 \times 0.015 \times \tan 12.17^\circ = 64.7`$ N·m and $`M_{\text{lower}} = 300 \tan 4.89^\circ = 25.7`$ N·m. The screw locks itself, and $`\eta = 0.0637/0.2157 = 29.5\%`$.

</details>

**Exercise 4.** You pull a sledge of weight $W$ over level ground with a rope at an angle $\alpha$ above the horizontal. Which angle needs the smallest force? Evaluate it for $W = 200$ N and $\mu = 0.4$.

<details>
<summary>Answer</summary>

Horizontally $P\cos\alpha = \mu N$, vertically $N = W - P\sin\alpha$, so

```math
P = \frac{\mu W}{\cos\alpha + \mu\sin\alpha} = \frac{W\sin\phi}{\cos(\alpha - \phi)}
```

It is smallest for $\alpha = \phi = 21.8^\circ$, where $P = W\sin\phi = 74.3$ N, against 80 N for a level pull. Lifting a little takes load off the runners.

</details>

**Exercise 5.** A flat belt covers $160^\circ$ of a pulley of 200 mm diameter, with $\mu = 0.3$. Its tension must not exceed 1.2 kN. Find the largest torque, and the power at 1500 revolutions per minute.

<details>
<summary>Answer</summary>

$\beta = 2.793$ rad and $e^{0.838} = 2.311$, so $T_1 = 519$ N. The torque is $(1200 - 519) \times 0.1 = 68.1$ N·m, and with $\omega = 157.1$ rad/s the power is 10.7 kW.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Meriam, J. L., Kraige, L. G., and Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Beer, F. P., Johnston, E. R., and Mazurek, D. F., *Vector Mechanics for Engineers: Statics*, 12th ed., McGraw-Hill Education, 2019.
- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
- Bowden, F. P., and Tabor, D., *The Friction and Lubrication of Solids*, Oxford University Press, 1950 (reprinted 2001).
- Gillespie, T. D., *Fundamentals of Vehicle Dynamics*, SAE International, 1992.
