# Speed of Sound and Mach Number

How does the air in front of a wing know that a wing is coming? Smoke in a wind tunnel begins to part well ahead of the leading edge. The message travels as pressure: molecules pushed by the wing push their neighbours, and the disturbance runs ahead at the **speed of sound**. If the wing itself moves faster than that, the message never gets out in front, and the air is taken by surprise. Everything peculiar to supersonic flow follows from this.

So two questions come first. How fast does a small pressure disturbance travel? And what changes when an object keeps up with it or overtakes it?

Numbers are for air with $\gamma = 1.4$ and $R = 287\ \text{J/(kg K)}$.

## How Fast Is a Weak Push?

Picture a long tube of still gas with a piston at one end. Nudge the piston forward at the small speed $dV$. A front runs into the gas at some speed $a$. Ahead of it nothing has happened yet: the pressure is $p$, the density $\rho$, the gas is at rest. Behind it the pressure is $p + dp$, the density $\rho + d\rho$, and the gas moves with the piston.

The front moves, which makes the bookkeeping awkward. Travel with it instead. Then the picture is steady: gas streams into the front at speed $a$ and leaves slightly slower, at $a - dV$. Two balances apply per unit area.

*Mass* that enters must leave:

$$
\rho a = (\rho + d\rho)(a - dV)
\qquad \Rightarrow
\qquad dV = a \frac{d\rho}{\rho}
$$

where the product of the two small changes was dropped.

*Momentum*: each second the mass $\rho a$ is slowed by $dV$, and the pressure difference provides the force,

```math
dp = \rho a\, dV
```

Eliminate $dV$ between them:

$$
a^2 = \frac{dp}{d\rho}
$$

Sound is fast in a medium that needs a lot of pressure for a little compression. In water, $a \approx 1480\ \text{m/s}$, because water hardly yields.

### Newton's Mistake

One question is left open. When gas is compressed its temperature may or may not change, and $dp/d\rho$ depends on which it is. Newton assumed the temperature stays constant. Then $p = \rho RT$ gives $a = \sqrt{RT}$, which is $290\ \text{m/s}$ at $20\ ^\circ\text{C}$. The measured value is about $343\ \text{m/s}$, and a 15% discrepancy is hard to blame on the clock.

Laplace found the reason more than a century later. Compressed gas warms up, and in a sound wave the warm and cold regions are too far apart for the heat to leak from one to the other before the wave has moved on. The compression is adiabatic. Because the gradients are gentle, it is reversible as well, so the [entropy](thermodynamics.md) stays constant and $p \propto \rho^\gamma$. Hence

$$
a^2 = \left(\frac{\partial p}{\partial \rho}\right)_s = \frac{\gamma p}{\rho} = \gamma R
T
$$

$$
a = \sqrt{\gamma R T}
$$

The missing factor is $\sqrt{1.4} = 1.18$. In a given gas the speed of sound depends on nothing but temperature. Pressure and density cancel: thin air at $11\ \text{km}$ carries sound more slowly only because it is colder.

| Medium | Condition | $a$ |
| --- | --- | --: |
| Air | $288.15\ \text{K}$, sea-level standard | $340.3\ \text{m/s}$ |
| Air | $216.65\ \text{K}$, standard at $11\ \text{km}$ | $295.0\ \text{m/s}$ |
| Helium | $293.15\ \text{K}$ | $1007\ \text{m/s}$ |
| Water | about $20\ ^\circ\text{C}$ | about $1480\ \text{m/s}$ |

There is a good physical reason for the temperature. The message is passed on by molecules in flight, so it cannot outrun them. Their root-mean-square speed is $v_\text{rms} = \sqrt{3RT}$, and therefore $`a = \sqrt{\gamma/3}\,v_\text{rms}`$. In air, sound travels at 68% of the speed of the molecules that carry it.

The momentum balance is worth keeping too. In sea-level air, $`dp = \rho a\,dV`$ says that a gust of just $1\ \text{m/s}$, started suddenly, goes with a pressure step of $1.225 \times 340.3 = 417\ \text{Pa}$. Bernoulli's equation gives only $0.6\ \text{Pa}$ for the same speed in steady flow. In water the step is about $1.5\ \text{MPa}$, enough to burst pipes when a valve is shut too fast.

## The Mach Number

The ratio of the flow speed to the local speed of sound is the **Mach number**

$$
M = \frac{V}{a}
$$

It compares how fast the fluid moves with how fast news about the motion can spread. It also measures energy: from the previous note, $V^2/2$ divided by $c_p T$ equals $\frac{\gamma - 1}{2}M^2$. Mind the word *local*. An airliner at $250\ \text{m/s}$ flies at $M = 0.85$ in the cold air at $11\ \text{km}$, but the same speed at sea level is only $M = 0.73$.

### Outrunning One's Own Sound

Let a small source give off a pulse at regular intervals while it moves. Each pulse spreads as a sphere around the place where it was sent out.

![Wavefronts of a source at rest, at Mach 0.6, at Mach 1 and at Mach 2](../../../scripts/plots/sound_and_mach_number/sound_wavefronts.png)

The red dot is the source now, and the gray dots are its earlier positions. At $M = 0.6$ the circles crowd together in front, which is the Doppler effect, but they still run ahead. Air in front is warned. At $M = 1$ all circles touch at the source and none gets past it. At $M = 2$ the source has left them behind, and they share two straight tangents. In three dimensions these form the **Mach cone**. Outside the cone there is silence.

During the time $t$ the source moves $Vt$ while a pulse grows to the radius $at$. The radius drawn to the tangent point is at right angles to the cone, so the half-angle $\mu$ satisfies

$$
\sin\mu = \frac{at}{Vt} = \frac1M
$$

| $M$ | $1.2$ | $1.5$ | $2$ | $3$ | $5$ |
| --- | --: | --: | --: | --: | --: |
| $\mu$ | $56.4^\circ$ | $41.8^\circ$ | $30.0^\circ$ | $19.5^\circ$ | $11.5^\circ$ |

The tangent lines are **Mach waves**. A photograph that shows them gives away the speed of the flow: measure the angle, take the inverse of its sine.

The circles above are geometry. The next picture is a numerical solution of the wave equation for a humming source that has accelerated to $M = 2$. The older, curved wavefronts were sent out while it was still slow.

![Computed pressure field of a source that has accelerated to Mach 2](../../../scripts/simulations/mach_cone_moving_source/mach_cone_moving_source.png)

### Example: Hearing a Sonic Boom

An aircraft passes overhead at $M = 1.5$, three kilometres up. Take $a = 340\ \text{m/s}$ everywhere. When does the boom arrive, and where is the aircraft then?

![Geometry of the sonic boom reaching an observer on the ground](../../../scripts/plots/sound_and_mach_number/sonic_boom.png)

The observer hears it when the cone sweeps over them. At that moment the aircraft is ahead by the distance $x$ with $\tan\mu = h/x$, and since $\sin\mu = 1/M$,

$$
x = \frac{h}{\tan\mu} = h \sqrt{M^2 - 1} = 3000 \times 1.118 = 3354\ \text{m}
$$

At $1.5 \times 340 = 510\ \text{m/s}$ this takes $6.6\ \text{s}$. As a check, follow the blue arrow in the figure. The sound that is heard first was sent out $`h\tan\mu = 2683\ \text{m}`$ before the aircraft was overhead, $5.26\ \text{s}$ earlier. Its path of $4025\ \text{m}$ takes $11.84\ \text{s}$, and $11.84 - 5.26 = 6.58\ \text{s}$. The real atmosphere is colder higher up, which bends the rays and shifts the answer somewhat.

The boom is not a single event at the moment of "breaking the sound barrier". The cone is dragged along the ground for as long as the flight is supersonic, and everyone it passes hears it once.

### What Changes with M

| Range | Name | What is new |
| --- | --- | --- |
| below about $0.3$ | incompressible | density practically constant |
| $0.3$ to $0.8$ | subsonic | density changes matter, no shocks |
| $0.8$ to $1.2$ | transonic | supersonic pockets that usually end in shocks |
| $1.2$ to $5$ | supersonic | shocks and expansion fans, upstream undisturbed |
| above about $5$ | hypersonic | air behind shocks hot enough to vibrate and dissociate |

The borders are conventions. A thick wing develops its first supersonic pocket at a lower flight Mach number than a thin one.

## When May Density Be Treated as Constant?

Low-speed fluid mechanics assumes constant density. How good is that? Along a streamline without friction the momentum equation is $`dp = -\rho V\,dV`$, and in isentropic flow $`dp = a^2\,d\rho`$. Together

$$
\frac{d\rho}{\rho} = -M^2 \frac{dV}{V}
$$

The density changes by $M^2$ times the relative change in speed. At $M = 0.1$ the density is a hundred times less sensitive than the speed. At $M = 2$ it is four times *more* sensitive, a reversal that explains the shape of [supersonic nozzles](isentropic_flow.md).

The largest change in most flows occurs where the stream is brought to rest. From the total-density formula,

$$
\frac{\rho_0}{\rho} = \left(1 + \frac{\gamma - 1}{2}M^2\right)^{1/(\gamma - 1)} \approx
1 + \frac{M^2}{2}
$$

while Bernoulli's equation misses the fraction $M^2/4$ of the pressure rise:

$$
\frac{p_0 - p}{\frac12\rho V^2} = 1 + \frac{M^2}{4} + \frac{2 - \gamma}{24}M^4 + \cdots
$$

![Density rise at a stagnation point and the pressure rise missed by Bernoulli against Mach number](../../../scripts/plots/sound_and_mach_number/compressibility_error.png)

| $M$ | density rise | missed by Bernoulli |
| --: | --: | --: |
| $0.1$ | $`0.50\%`$ | $`0.25\%`$ |
| $0.2$ | $`2.01\%`$ | $`1.00\%`$ |
| $0.3$ | $`4.56\%`$ | $`2.27\%`$ |
| $0.5$ | $`12.97\%`$ | $`6.41\%`$ |

This is where the rule "incompressible below $M = 0.3$" comes from. Nothing happens at $0.3$; the error has simply reached about 5% in density, and that is as much as most engineers accept. In sea-level air it means about $100\ \text{m/s}$. A car at $130\ \text{km/h}$ is at $M = 0.11$.

The rule is about density changes caused by *speed*. Slow flows can have large density changes for other reasons. The air in a flame expands several times over at walking pace. The atmosphere thins with height. And in water hammer or a humming combustion chamber the waves themselves are the subject, however slowly the fluid moves.

There is a consequence for CFD. A compressible solver that marches explicitly in time may not let a sound wave cross more than about one cell per step, so the step is limited by $\Delta x/(V + a)$. At $M = 0.01$ the flow then needs about a hundred steps to move by a single cell. Low-speed codes avoid this by removing sound from the equations altogether.

## Related Scripts

- [Sound Waves and the Mach Number](../../../scripts/plots/sound_and_mach_number/): draws the wavefronts, the sonic-boom geometry and the compressibility errors of this note.
- [Mach Cone of a Moving Sound Source](../../../scripts/simulations/mach_cone_moving_source/): simulates the sound of a small source that accelerates from rest to twice the speed of sound and animates its pressure field, from the Doppler-compressed wavefronts of a subsonic source through the pile-up at Mach 1 to the Mach cone of a supersonic one.
- [probability_distribution_function_of_nitrogen_molecules](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/): plots the Maxwell–Boltzmann speed distribution of $\mathrm{N_2}$ and marks $v_{rms}$. Multiply $`v_{rms}`$ by $\sqrt{\gamma/3} = 0.683$ to get the speed of sound at each temperature.
- [compressible_vs_incompressible](../../../scripts/plots/compressible_vs_incompressible/): follows air through a long pipe with and without density changes, starting at $M = 0.3$.
- [Converging-Diverging Nozzle Flow](../../../scripts/plots/nozzle_flow/): shows where a nozzle flow passes through Mach 1 and what the back pressure does to it.

## Exercises

**Exercise 1.** You see lightning and hear the thunder nine seconds later. How far away was it at $15\ ^\circ\text{C}$, and at $-15\ ^\circ\text{C}$? Is the common rule "three seconds per kilometre" good enough?

<details>
<summary>Answer</summary>

At $288.15\ \text{K}$ $a = 340.3\ \text{m/s}$ and the distance is $3.06\ \text{km}$. At $258.15\ \text{K}$ $a = \sqrt{1.4 \times 287 \times 258.15} = 322.1\ \text{m/s}$ and it is $2.90\ \text{km}$. The rule gives $3\ \text{km}$, within about 4% in both cases, since $a$ varies only with the square root of the temperature.

</details>

**Exercise 2.** A schlieren photograph of a projectile in air at $288.15\ \text{K}$ shows weak waves at $40^\circ$ to the flight direction, far from the body. How fast is it? Why should one not measure the wave at its nose?

<details>
<summary>Answer</summary>

$M = 1/\sin 40^\circ = 1.556$ and $V = 1.556 \times 340.3 = 529\ \text{m/s}$. The wave at the nose is a shock, not a Mach wave. It is steeper than the Mach angle and would give too small a Mach number.

</details>

**Exercise 3.** An airspeed indicator computes $V = \sqrt{2(p_0 - p)/\rho}$. By how much does it overestimate the speed at $M = 0.3$, $0.5$ and $0.8$?

<details>
<summary>Answer</summary>

The ratio of indicated to true speed is the square root of $`(p_0 - p)/(\frac12\rho V^2)`$. That quantity is $1.0227$, $1.0641$ and $1.1704$, so the overestimates are $`1.1\%`$, $`3.2\%`$ and $`8.2\%`$.

</details>

**Exercise 4.** Air with a total temperature of $293.15\ \text{K}$ flows past a model. Up to what speed does the density vary by less than 1%?

<details>
<summary>Answer</summary>

Solve $(1 + 0.2M^2)^{2.5} = 1.01$: $`M = \sqrt{5(1.01^{0.4} - 1)} = 0.141`$. The static temperature is $`293.15/(1 + 0.2 \times 0.141^2) = 292.0\ \text{K}`$, $a = 342.5\ \text{m/s}$ and $V = 48\ \text{m/s}$.

</details>

**Exercise 5.** An aircraft flies at $M = 2$ at $10\ \text{km}$. With an average speed of sound of $320\ \text{m/s}$, how long after it passes overhead is the boom heard? Show that for very large $M$ the delay tends to $h/a$, and explain why.

<details>
<summary>Answer</summary>

The delay is $`t = h\sqrt{M^2 - 1}/(Ma) = 10\,000 \times 1.732/640 = 27.1\ \text{s}`$. For large $M$ the ratio $\sqrt{M^2 - 1}/M$ tends to one and $t \to h/a = 31\ \text{s}$. A very fast source crosses the sky almost instantly, its cone is nearly flat, and the sound simply comes straight down.

</details>

## References

- Anderson, J. D., *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003. Chapter 3 covers the speed of sound and Mach number.
- Anderson, J. D., *Fundamentals of Aerodynamics*, McGraw-Hill.
- Liepmann, H. W., and Roshko, A., *Elements of Gasdynamics*, Wiley, 1957 (reprinted by Dover).
