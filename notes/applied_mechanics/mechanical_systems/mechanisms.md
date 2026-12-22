# Mechanisms and Linkages

A small motor under the bonnet of a car turns round and round, always the same way. In front of the windscreen a blade swings to the right, stops, and swings back. No electronics reverses the motor. Between the two there are only a few rods with pins at their ends, and the lengths of these rods contain the whole motion.

This note works out how four bars do that, how fast the blade moves and how well it is pushed, and what happens when one of the rods is given the wrong length. Then it looks at the two other classics, the crank with a piston and the cam. The tool is the same throughout: write down that the loop closes, and differentiate.

## How Many Motors Does It Need?

A loose rod in the plane can shift in two directions and turn, so it has three freedoms. A pin that joins it to another rod takes two of them away: the ends must stay together. A slider takes two as well. A contact that may both roll and slide, as between a cam and its follower, takes only one. With $n$ links, one of them being the frame, $j_1$ pins and sliders and $j_2$ rolling and sliding contacts, what remains is

$$
M = 3(n - 1) - 2j_1 - j_2
$$

This is the rule of Grübler and Kutzbach. Four bars with four pins have $9 - 8 = 1$: one motor drives them. Three bars have $6 - 6 = 0$, a rigid triangle. Five have 2.

The rule counts and does not look. A rolling wheel at the end of a follower can spin freely, so the count gives one freedom too many. Railway wheels coupled by two parallel rods have one constraint too many on paper, and run well as long as the lengths are exactly equal. When they are not, they bind.

## Four Bars

Our wiper has the frame $d = 120$ mm between the fixed pivots, the crank $a = 40$ mm on the motor, the rocker $c = 90$ mm that carries the blade, and the coupler $b = 110$ mm between them.

Will the crank get all the way round? The worst moments are when it points straight away from the other pivot and straight towards it. In both, the coupler and the rocker must still span the gap. Working this out for all cases gives Grashof's rule: some link can turn fully if the shortest and the longest together are not longer than the other two,

$$
s + l \le p + q
$$

Here $40 + 120 = 160$ and $110 + 90 = 200$, so it holds. The link that turns is the shortest one, and which machine we get depends on where it is. As a neighbour of the frame it is a crank, and the opposite link rocks. If it *is* the frame, both its neighbours turn fully. If it is the coupler, both arms only rock.

![The linkage at the two ends of its swing with a coupler curve, and the rocker angle and transmission angle over one turn](../../../scripts/algorithms/mechanisms_four_bar_linkage/mechanisms_four_bar_linkage.png)

Look at the two coloured positions on the left. At each end of the swing the crank and the coupler lie in one line, once stretched out ($a + b = 150$ mm from the motor to the end of the rocker) and once folded back ($b - a = 70$ mm). The law of cosines gives the crank angles, $36.9^\circ$ and $228.2^\circ$, and the rocker swings through $54.6^\circ$ between them.

The two crank angles are not opposite each other. The crank turns $191.3^\circ$ for the way out and $168.7^\circ$ for the way back, so the return is faster by a factor of 1.134. Shaping machines use the same effect on purpose: slow while cutting, quick on the empty stroke.

A point fixed to the coupler neither turns nor swings. It draws the violet loop, a curve of the sixth degree that comes in endless variety. Film projectors, sewing machines and walking toys live on such curves.

### Where Everything Is

Put the pivots on a horizontal line and describe each link by its length and its angle to that line. Going around the loop brings us back:

$$
a e^{i\theta_2} + b e^{i\theta_3} = d + c e^{i\theta_4}
$$

The crank angle $\theta_2$ is given. Moving $a e^{i\theta_2}$ to the right and taking the length of both sides removes $\theta_3$ and leaves Freudenstein's equation for the rocker angle:

$$
K_1\cos\theta_4 - K_2\cos\theta_2 + K_3 = \cos(\theta_2 - \theta_4)
$$

with $K_1 = d/a$, $K_2 = d/c$ and $K_3 = (a^2 - b^2 + c^2 + d^2)/(2ac)$. With $t = \tan(\theta_4/2)$ it is a quadratic, $At^2 + Bt + C = 0$, where

$$
A = \cos\theta_2 - K_1 - K_2\cos\theta_2 + K_3,
\qquad B = -2\sin\theta_2,
\qquad C = K_1 - (K_2 + 1)\cos\theta_2 + K_3
$$

Its two solutions are the two ways to put the parts together, one the mirror image of the other about the line from the crank pin to the rocker pivot. The linkage stays in the one it was built in.

At $\theta_2 = 90^\circ$ the constants are $K_1 = 3$, $K_2 = 4/3$ and $K_3 = 5/3$, so $A = -4/3$, $B = -2$ and $C = 14/3$. The solution for our assembly is $t = 1.266$, or $\theta_4 = 103.4^\circ$. The coupler then runs from $(0, 40)$ to $(99.2, 87.6)$ mm. Its length is 110 mm, as it must be, and its angle $\theta_3 = 25.6^\circ$.

### How Fast

Differentiate the loop equation. Each term keeps its direction turned by $90^\circ$ and gets its angular velocity as a factor. The equation is now linear, and its solution is

```math
\omega_4 = \omega_2\, \frac{a}{c}\,
\frac{\sin(\theta_2 - \theta_3)}{\sin(\theta_4 - \theta_3)}
```

At $\theta_2 = 90^\circ$ with the crank at 10 rad/s this gives $\omega_4 = 10 \times 0.444 \times 0.902/0.977 = 4.10$ rad/s. The numerator vanishes when crank and coupler are in line. These are the ends of the swing we have already seen.

![Angular velocity and acceleration of the rocker over one turn of the crank](../../../scripts/algorithms/mechanisms_four_bar_linkage/four_bar_motion.png)

A second differentiation gives the accelerations, again from linear equations. The curves in the figure are far from sines. The return stroke, on both sides of $0^\circ$, is the shorter one and needs the higher speed, 5.9 rad/s against 4.4. The largest acceleration, 85 rad/s², comes just before the right end. It is the inertia at these peaks that wears the pins, so a wiper at double speed loads them four times as much.

### How Well It Pushes

The coupler can only push along its own length. The part of that push that turns the rocker is proportional to the sine of the angle $\mu$ between the two, the **transmission angle**. At $90^\circ$ all of it does. Near $0^\circ$ or $180^\circ$ the rocker is merely stretched or squeezed, and friction wins. Applying the law of cosines twice gives

$$
\cos\mu = \frac{b^2 + c^2 - a^2 - d^2 + 2ad\cos\theta_2}{2bc}
$$

The extremes come where the crank lies along the frame. For the wiper they are $45.8^\circ$ and $105.8^\circ$. A usual rule keeps $\mu$ between $40^\circ$ and $140^\circ$.

### The Wrong Length

Suppose a wider swing is wanted, and someone makes the crank longer.

![Transmission angle for three crank lengths, and the linkage stuck with coupler and rocker in line](../../../scripts/algorithms/mechanisms_four_bar_linkage/four_bar_long_crank.png)

With 70 mm the crank still turns, but the angle runs out of the gray band at both ends: the drive will be rough. With 85 mm Grashof's rule is broken, $85 + 120 > 110 + 90$. The red curve ends at $154^\circ$. There the coupler and the rocker have been pulled into one straight line of 200 mm, and the crank pin cannot go further. A motor would have to stop, or something would have to bend.

The same position has its uses. A small sideways push on the pin between two nearly straight bars stretches or squeezes them with a huge force. Toggle clamps and stone crushers are built to work there.

### Choosing the Lengths

Usually one knows the motion and wants the lengths. Freudenstein's equation is linear in $K_1$, $K_2$ and $K_3$. So three wanted pairs of crank and rocker angles give three linear equations, and then $a = d/K_1$, $c = d/K_2$ and $b^2 = a^2 + c^2 + d^2 - 2acK_3$. Between the three positions the motion has some error, and one must check afterwards that the linkage can move from one to the next without being taken apart. For more demands a computer searches for the best compromise.

## The Crank and the Piston

An engine turns the task around: a piston moves to and fro and a crank must go round. With the crank radius $r$, the rod length $l$ and the crank angle $\theta$ from the top, the piston is at

$$
x = r\cos\theta + \sqrt{l^2 - r^2\sin^2\theta}
$$

If the rod were infinitely long, this would be a pure cosine. For a real rod, expand the root in the small ratio $\lambda = r/l$ and differentiate twice at constant speed:

$$
\ddot{x} \approx - r\omega^2\left(\cos\theta + \lambda\cos 2\theta\right)
$$

For $r = 50$ mm, $l = 200$ mm and 3000 rpm, $r\omega^2 = 4935$ m/s². At the top the piston is accelerated with $1.25 \times 4935 = 6169$ m/s², or 630 times its weight. At the bottom, the two terms work against each other and only 3701 m/s² are left.

![Piston acceleration with its approximations, and the shaking force of one cylinder and of an in-line four](../../../scripts/algorithms/mechanisms_four_bar_linkage/mechanisms_slider_crank.png)

In the left panel the two-term formula lies on the exact curve; it is never wrong by more than 41 m/s². The first term alone misses the flat part around the bottom.

The right panel shows what this does to the car. With 0.5 kg of piston and rod, one cylinder shakes the engine with up to 3.1 kN, once per turn. In a four-cylinder engine two pistons go up while two go down, and the first terms cancel. The second terms do not. When $\theta$ grows by $180^\circ$, $2\theta$ grows by a full turn, so all four push together: $4 \times 0.5 \times 0.25 \times 4935 = 2.5$ kN, twice per turn. This is the hum of a four-cylinder car. Larger engines carry two extra shafts that turn at double speed and cancel it.

## Cams

A linkage stops only for an instant. If a valve is to stay closed for half a turn, open, and close again, one shapes a disk so that a follower riding on it does exactly that. The freedom is complete, and it can be misused.

Lift a follower by $h = 10$ mm while the cam turns through $\beta = 90^\circ$ at 1500 rpm. Three candidates, with $x = \theta/\beta$:

| Law | lift / $h$ | highest speed | highest acceleration |
| --- | --- | --- | --- |
| harmonic | $\tfrac{1}{2}(1 - \cos\pi x)$ | $`1.571\, h\omega/\beta`$ | $`4.93\, h\omega^2/\beta^2`$ |
| cycloidal | $x - \sin(2\pi x)/(2\pi)$ | $`2\, h\omega/\beta`$ | $`6.28\, h\omega^2/\beta^2`$ |
| 3-4-5 | $10x^3 - 15x^4 + 6x^5$ | $`1.875\, h\omega/\beta`$ | $`5.77\, h\omega^2/\beta^2`$ |

![Lift and acceleration of a follower for three motion laws](../../../scripts/algorithms/mechanisms_four_bar_linkage/cam_motion_laws.png)

By eye the three lifts are the same. The table even favours the harmonic law: 494 m/s² against 628 for the cycloid. But look at the red curve on the right. Its acceleration starts with its highest value, out of nothing. The force in the follower does the same, like the blow of a hammer, and everything between cam and valve rings. The other two begin and end at zero. The rule is that between two rests **the acceleration must be continuous**, even if its peak is higher.

The cam pushes at right angles to its surface, and that direction leans away from the direction of the follower by the **pressure angle** $\phi$. For a follower that points at the axis of the cam,

$$
\tan\phi = \frac{ds/d\theta}{R_p + s}
$$

with $s$ the lift and $R_p$ the distance of the roller from the axis before the rise. When $\phi$ is too large the follower is pressed against its guide and jams; $30^\circ$ is the usual limit. With $R_p = 30$ mm the harmonic law reaches $16^\circ$ and the cycloidal one $20^\circ$. A smaller cam has steeper flanks, so this angle decides how small a cam can be.

## What Has Been Left Out

All links were rigid and all pins fitted perfectly. Real pins have play, and where the force changes sign the parts cross that play and knock. At high speed the links bend, and the output lags and overshoots. The calculation here then gives the forces that excite the vibration. Those forces follow from the accelerations by the methods of [Rigid Body Kinetics](../dynamics/rigid_body_kinetics.md).

## Related Scripts

- [Four-Bar Linkage Kinematics](../../../scripts/algorithms/mechanisms_four_bar_linkage/): computes the linkage, the crank and piston, and the cam laws of this note.
- [Involute Gear Geometry](../../../scripts/plots/gears_involute_profile/): draws the involute construction, a standard 20° spur pinion and gear in mesh with their line of action and path of contact, and the smallest pinion that can mesh without interference.

## Exercises

**Exercise 1.** Find the number of freedoms of (a) a crank with rod and piston, (b) a disk cam that lifts a flat follower turning about a pin, (c) six bars with seven pins.

<details>
<summary>Answer</summary>

(a) Four links, three pins and a slider: $9 - 8 = 1$. (b) Three links, two pins, one sliding contact: $6 - 4 - 1 = 1$. (c) $15 - 14 = 1$.

</details>

**Exercise 2.** The bars of the wiper are put together again, with the 40 mm bar as the frame and the others in the same order. What moves how? And with the 90 mm bar as the frame?

<details>
<summary>Answer</summary>

Grashof's rule still holds, because it does not care which bar is fixed. With the shortest bar as the frame, both its neighbours turn fully, one of them unevenly. The 90 mm bar lies opposite the 40 mm bar, so with it as the frame the shortest bar is the coupler, and both arms only rock.

</details>

**Exercise 3.** What is the longest crank for the wiper that satisfies Grashof's rule? And the longest that keeps the transmission angle above $40^\circ$?

<details>
<summary>Answer</summary>

$a + 120 \le 200$ gives 80 mm. The smallest angle is at $\theta_2 = 0$, where the distance to be spanned is $d - a$. For $\mu = 40^\circ$ it must be $\sqrt{110^2 + 90^2 - 2 \times 110 \times 90\cos 40^\circ} = 70.9$ mm, so $a = 49.1$ mm. The largest angle is then $`\arccos\left[(20\,200 - 169.1^2)/19\,800\right] = 115^\circ`$, also inside the range.

</details>

**Exercise 4.** Find the velocity of the piston of this note at $\theta = 60^\circ$, and compare the exact acceleration there, $-1851$ m/s², with the approximation.

<details>
<summary>Answer</summary>

$\omega = 314.2$ rad/s. The rod stands at $\sin\phi = 0.25\sin 60^\circ = 0.2165$, $\cos\phi = 0.9763$. Differentiating $x$ gives

```math
\dot{x} = -r\omega\sin\theta\left(1 + \frac{\lambda\cos\theta}{\cos\phi}\right) = -13.60 \times 1.128 = -15.35\ \text{m/s}
```

The approximation gives $-4935(0.5 - 0.125) = -1851$ m/s², the same to four digits.

</details>

**Exercise 5.** A linkage with $d = 120$ mm must bring its rocker to $90.32^\circ$, $103.37^\circ$ and $129.00^\circ$ at the crank angles $30^\circ$, $90^\circ$ and $150^\circ$. Find its bars.

<details>
<summary>Answer</summary>

```math
\begin{aligned}
-0.0056K_1 - 0.8660K_2 + K_3 &= 0.4952 \\
-0.2312K_1 + K_3 &= 0.9729 \\
-0.6293K_1 + 0.8660K_2 + K_3 &= 0.9336
\end{aligned}
```

gives $K_1 = 3.00$, $K_2 = 1.333$ and $K_3 = 1.666$, so $a = 40$ mm, $c = 90$ mm and $b = 110$ mm. It is our wiper.

</details>

## References

- Norton, R. L., *Design of Machinery: An Introduction to the Synthesis and Analysis of Mechanisms and Machines*, 5th ed., McGraw-Hill, 2012.
- Uicker, J. J., Pennock, G. R., and Shigley, J. E., *Theory of Machines and Mechanisms*, 5th ed., Oxford University Press, 2017.
- Erdman, A. G., Sandor, G. N., and Kota, S., *Mechanism Design: Analysis and Synthesis*, Vol. 1, 4th ed., Prentice Hall, 2001.
- Freudenstein, F., "Approximate synthesis of four-bar linkages", *Transactions of the ASME*, 77, 853–861, 1955.
- Hibbeler, R. C., *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
