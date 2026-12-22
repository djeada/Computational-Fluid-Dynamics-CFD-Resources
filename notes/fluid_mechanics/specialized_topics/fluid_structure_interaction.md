# Fluid–Structure Interaction Theory

In November 1940 the Tacoma Narrows Bridge twisted itself to pieces in a wind of only $19\ \text{m/s}$. The wind was steady, and the bridge had been designed to carry a far larger static load. What destroyed it was a conversation between the two: the wind moved the deck, the moving deck changed the airflow, and the changed airflow pushed the deck farther.

Whenever a body moves or bends enough to alter the flow that loads it, the fluid and the structure have to be treated as one system. This note is about what a fluid does to a moving structure. It can add inertia, it can take energy out of a vibration, and it can put energy in. The last case is the dangerous one. How to couple two solvers on a computer is the subject of a [companion note](../../applied_mechanics/fluid_loading/fluid_structure_interaction.md).

## Two Problems with a Common Boundary

In the fluid, velocity $\mathbf{v}$ and pressure $p$ obey the [Navier–Stokes equations](../governing_equations/navier_stokes.md). In the solid, the displacement $\mathbf{d}$ obeys Newton's law with the elastic stress $\boldsymbol\sigma_s$:

$$
\rho_s \frac{\partial^2\mathbf{d}}{\partial t^2} = \nabla\cdot\boldsymbol\sigma_s +
\rho_s\mathbf{g}
$$

For small strains $\boldsymbol\sigma_s$ is proportional to the strain $\boldsymbol\varepsilon = \frac12(\nabla\mathbf{d} + \nabla\mathbf{d}^T)$. Where they touch, two conditions join them. The fluid sticks to the moving wall, and the forces at the wall are equal and opposite:

$$
\mathbf{v} = \frac{\partial\mathbf{d}}{\partial t},
\qquad \boldsymbol\sigma_f\mathbf{n} = \boldsymbol\sigma_s\mathbf{n}
$$

with $\boldsymbol\sigma_f = -p\mathbf{I} + \boldsymbol\tau$ and $\mathbf{n}$ normal to the wall. The first condition passes the motion to the fluid, the second passes the load back. A third difficulty hides in the geometry: the boundary on which these conditions hold moves, and where to is part of the solution.

Much can be learned from a structure with a single degree of freedom, a mass $m$ on a spring $k$ with a damper $c$, that moves by $y$ in a stream of speed $U$. For small motion the fluid force depends linearly on acceleration, velocity and displacement. Move these parts to the left side:

```math
(m + m_a)\,\ddot y + (c + c_a)\,\dot y + (k + k_a)\, y = F(t)
```

The fluid adds **mass**, **damping** and **stiffness**. The added mass exists even in still fluid. The other two grow with $U$, and they can be *negative*. The rest of this note takes them in turn.

## Added Mass

Move your open hand to and fro in a bathtub. Even apart from friction it feels heavier than in air, because water has to be pushed out of the way, and that water must be accelerated too.

To find out how much, take a circular cylinder of radius $a$ that moves through fluid at rest with speed $\dot y$ along $\theta = 0$. The [potential flow](../inviscid_flow/potential_flow.md) around it is a doublet, $`\phi = -\dot y\,a^2\cos\theta/r`$: on the surface it gives the radial velocity $\dot y\cos\theta$, as it must. Its kinetic energy per unit length is, by the divergence theorem, an integral over the surface alone,

```math
T = \frac{\rho_f}{2}\int|\nabla\phi|^2dV = \frac{\rho_f}{2}\int_0^{2\pi}(\dot y\,
a\cos\theta)(\dot y\cos\theta)\, a\, d\theta = \tfrac12\left(\rho_f\pi a^2\right)\dot
y^2
```

So the cylinder behaves as if it had the extra mass $m_a = \rho_f\pi a^2$, exactly the mass of the fluid it displaces. For a sphere it is half of the displaced mass. For other shapes one writes $m_a = C_a$ times the displaced mass, with $C_a$ from tables.

The added mass lowers the natural frequency. With $m^*$ the ratio of the body's mass to the displaced mass,

```math
\frac{f_{fluid}}{f_{vacuum}} = \sqrt{\frac{m}{m + m_a}} = \sqrt{\frac{m^*}{m^* + C_a}}
```

![Natural frequency of a cylinder in a fluid relative to vacuum, against the mass ratio](../../../scripts/algorithms/added_mass_and_flutter/added_mass_frequency.png)

In air, on the far right, the effect is lost in the thickness of the line. In water a solid steel rod ($m^* = 7.87$) vibrates $`6\%`$ more slowly, and a polyethylene rod ($m^* = 0.95$) $`30\%`$ more slowly. Whoever measures the frequencies of a ship's propeller in the workshop and forgets this will be badly surprised at sea.

Computing with such light structures is awkward. A program that alternates between a fluid solver and a structural solver treats the added mass as a force from the previous round. If the added mass exceeds the structural mass, each round overcorrects the last, and the iteration explodes however small the time step is. Exercise 4 shows why.

## Vortex Shedding and Lock-In

Behind a cylinder in a stream, vortices break away alternately on either side. They pull it sideways with a frequency that is proportional to the speed,

```math
f_s = St\, \frac{U}{D}
```

where the **Strouhal number** $St$ is about $0.2$ for a circular cylinder over a wide range, from $Re \approx 300$ to $10^5$. Trouble arises when $f_s$ comes near the natural frequency $f_n$. In terms of the **reduced velocity** $U_r = U/(f_nD)$ that is

```math
St\, U_r = 1
\qquad\Longrightarrow
\qquad U_r \approx 5
```

**Example.** A steel chimney of $3\ \text{m}$ diameter with $f_n = 0.8\ \text{Hz}$ resonates at $U = 5 \times 0.8 \times 3 = 12\ \text{m/s}$, a perfectly ordinary wind. For this reason tall chimneys carry a spiral fin near the top, which prevents the vortices from forming in step along the height.

![Amplitude and frequency of a cylinder free to move across a stream, from a wake-oscillator model](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/fluid_loading_viv_wake_oscillator.png)

These curves come from a model in which the wake is itself an oscillator, coupled to the cylinder. Look at the middle panel. For a heavy cylinder, $m^* = 20$, the frequency does not simply cross the natural one as $U_r$ grows. It holds on to it over a range: the motion of the cylinder now dictates when vortices are shed. This is **lock-in**, and it means that the dangerous wind speeds form a band and not a single value. For a light cylinder the band is much wider.

Fortunately the amplitude is self-limiting. Beyond about one diameter the regular shedding breaks down. Vortex-induced vibration rarely destroys at once; it wears a structure out by [fatigue](../../applied_mechanics/strength_materials/fatigue.md).

## When the Fluid Feeds the Vibration

Now suppose that the wind is steady and sheds nothing, but the force depends on the body's velocity. An ice-coated power line moving down with speed $\dot y$ sees the wind arrive from slightly below. For a circular section this changes nothing much. For some shapes the lift that results points *in the direction of motion*. Then $c_a$ is negative and proportional to $U$, say $c_a = -\beta U$. The free motion $y \propto e^{st}$ has

$$
\mathrm{Re}(s) = -\frac{c - \beta U}{2m}
$$

Below the speed $U = c/\beta$ a disturbance dies out. Above it, it grows. This is **galloping**, an instability with one degree of freedom. The frequency of the wind plays no role; there is none.

### Flutter

A wing can move up and down and it can twist. Without wind the two motions have different frequencies. Twist changes the angle of attack and with it the lift, which moves the wing up; and moving it up twists it, if the centre of mass does not lie on the axis about which it twists. If the phase between the two is right, the lift does work on the wing in every cycle.

The simplest model already shows it. Take a section with half chord $b$, mass $m$ per unit span, plunge $h$ (down) and twist $\theta$ (nose up). Let its centre of mass lie $x_\theta b$ behind the elastic axis and its radius of gyration be $r_\theta b$. Assume that the lift is that of a steady flow at the present angle, $L = 2\pi\rho bU^2\theta$, acting a quarter chord behind the leading edge, that is $(\frac12 + a)b$ in front of the elastic axis if this lies $ab$ behind midchord. Newton's laws for the two motions are

```math
\begin{aligned}
  m\ddot h + mx_\theta b\,\ddot\theta + k_hh &= -L \\
  mx_\theta b\,\ddot h + mr_\theta^2b^2\,\ddot\theta + k_\theta\theta &= \left(\tfrac12 + a\right)bL
\end{aligned}
```

There is no damping anywhere. Insert $e^{st}$, and the condition for a nonzero solution is that a two-by-two determinant vanishes. It is a quadratic in $s^2$, and as long as both roots $s^2$ are real and negative, the motion is a pair of steady oscillations.

![Frequencies and growth rates of a wing section against flow speed, and the twist just below and above flutter](../../../scripts/algorithms/added_mass_and_flutter/wing_section_flutter.png)

Speeds are given as $U/(b\omega_\theta)$, with $\omega_\theta$ the frequency of twisting alone. The section has a mass $20$ times $\pi\rho b^2$, a plunge frequency of $`0.4\,\omega_\theta`$, $x_\theta = 0.1$, $r_\theta^2 = 0.24$ and $a = -0.2$. As the speed rises, the aerodynamic moment acts against the twist spring and the twist slows down, until at $1.84$ the two frequencies are equal. There the roots become complex. One solution decays and the other grows; this is **flutter**. The last panel shows how abrupt it is. At $`90\%`$ of the critical speed a push of one degree stays small. At $`105\%`$ it has grown past a hundred degrees within five periods, which means that the wing has long since failed.

**Example.** For a light aircraft's wing with $b = 0.75\ \text{m}$ and a twist frequency of $10\ \text{Hz}$, $\omega_\theta = 62.8\ \text{rad/s}$, this gives $1.84 \times 0.75 \times 62.8 = 87\ \text{m/s}$.

What helps? Let the centre of mass move forward to the elastic axis, $x_\theta = 0$, and in this model the flutter disappears. That is why control surfaces carry balance weights ahead of their hinges. Making the wing stiffer in torsion raises $\omega_\theta$, and the critical speed with it.

There is a static relative. When the aerodynamic moment outgrows the twist spring altogether, the wing simply twists off. For our section this **divergence** happens at

```math
\frac{U_D}{b\omega_\theta} = \sqrt{\frac{m}{\pi\rho b^2}\,\frac{r_\theta^2}{1 + 2a}} = 2.83
```

later than flutter. For wings swept forward it often comes first.

### Beyond the Steady Lift

The model assumed that the lift follows the angle at once. In fact each change of lift leaves a vortex in the wake, which acts back on the wing for as long as it is near. The measure is the **reduced frequency** $k = \omega b/U$, the angle in radians by which the oscillation advances while the air travels half a chord. For $k < 0.05$ the steady formula is good; in our example flutter sets in at $k = 0.56/1.84 = 0.30$, where it is not. Theodorsen solved the problem for a thin oscillating airfoil in 1935:

```math
L = \pi\rho b^2\left(\ddot h + U\dot\theta - ba\,\ddot\theta\right) + 2\pi\rho
UbC(k)\left[\dot h + U\theta + b\left(\tfrac12 - a\right)\dot\theta\right]
```

The first bracket is added mass. In the second, $C(k)$ is a complex number that falls from $1$ at $k = 0$ toward $\frac12$ and introduces a delay. The terms with $\dot h$ provide damping, so the real flutter speed generally differs from that of the simple model. In matrix form, with aerodynamic mass, damping and stiffness matrices $\mathbf{M}_A$, $\mathbf{C}_A$ and $\mathbf{K}_A$, the flutter condition for motion $e^{i\omega t}$ reads

$$
\det\left[\mathbf{K} + U^2\mathbf{K}_A + i\omega U\mathbf{C}_A - \omega^2(\mathbf{M} +
\mathbf{M}_A)\right] = 0
$$

and the flutter speed is the lowest $U$ for which it has a solution with real $\omega$.

As for the bridge at Tacoma Narrows, its last motion is often called resonance with vortex shedding. The numbers disagree. The deck was $2.4\ \text{m}$ deep, and with $St \approx 0.11$ for such a section, vortices at $19\ \text{m/s}$ would have been shed at about $0.9\ \text{Hz}$, while it twisted at $0.2\ \text{Hz}$. It was a torsional flutter: the twisting itself created the force that kept it going.

## Which Effect to Expect

Four numbers give a first orientation.

| Number | Definition | What it tells |
| --- | --- | --- |
| mass ratio $m^*$ | body mass / displaced mass | below about $10$, added mass matters |
| reduced velocity $U_r$ | $U/(f_nD)$ | near $1/St$, expect lock-in; large, the flow is quasi-steady |
| damping ratio $\zeta$ | $c/(2\sqrt{km})$ | with $m^*$, limits the amplitude |
| Cauchy number | $\rho U^2/E$ | how much the flow bends the body by its pressure ($E$: elastic modulus) |

If all the effects are small, the calculation can go one way: compute the flow around the rigid body, then apply the loads. A steel bridge in a light breeze is such a case. A heart valve, whose tissue is as light as the blood around it, a parachute or a sail needs both at once.

The linear theory of this note predicts when a vibration starts, not how large it becomes. That depends on separation, stall and large deflections. For a model test, matching $m^*$, $\zeta$ and $U_r$ is essential and usually possible. The Reynolds number would need to match as well, but at reduced scale it rarely can.

## Related Scripts

- [Added Mass and Flutter of a Wing Section](../../../scripts/algorithms/added_mass_and_flutter/): Computes how much a surrounding fluid lowers the natural frequency of a cylinder, and at what flow speed a wing section that can bend and twist begins to flutter.
- [Vortex-Induced Vibration with a Wake Oscillator](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/): models vortex-induced vibration of an elastically mounted cylinder with the coupled structure and van der Pol wake oscillators of Facchinetti, de Langre and Biolley (2004).
- [Partitioned Fluid–Structure Coupling and the Added-Mass Instability](../../../scripts/algorithms/fluid_loading_partitioned_fsi/): couples a structure solver and a fluid solver through their interface in the Dirichlet–Neumann way used by partitioned FSI codes, and shows that explicit coupling becomes unstable once the added mass of the fluid exceeds the structural mass, whatever the time step, while implicit coupling with Aitken relaxation converges to the monolithic solution.

## Exercises

**Exercise 1.** A cylinder of diameter 0.05 m with natural frequency 2.2 Hz in water stands in a current of 0.5 m/s. Find the shedding frequency for $St = 0.2$ and the reduced velocity. Is lock-in likely?

<details>
<summary>Answer</summary>

$f_s = 0.2 \times 0.5/0.05 = 2.0$ Hz and $U_r = 0.5/(2.2 \times 0.05) = 4.5$. The two frequencies are within 10%, and in water the mass ratio is small and the band wide. Lock-in is likely.

</details>

**Exercise 2.** A spring-mounted section has $m = 5$ kg, $k = 2000$ N/m and $c = 4$ N s/m. Find its natural frequency and damping ratio. The wind adds a force $+\beta U\dot y$ with $\beta = 0.8$ N s/m². At what speed does it start to gallop, and how long does an oscillation take to double at a speed 20% higher?

<details>
<summary>Answer</summary>

$\omega_n = \sqrt{k/m} = 20$ rad/s, so $f_n = 3.18$ Hz, and $\zeta = 4/(2\sqrt{10000}) = 0.02$. Galloping starts at $U = c/\beta = 5$ m/s. At 6 m/s the net damping is $4 - 4.8 = -0.8$ N s/m and the growth rate $0.8/(2 \times 5) = 0.08\ \text{s}^{-1}$. The amplitude doubles in $\ln 2/0.08 = 8.7$ s, about 28 oscillations.

</details>

**Exercise 3.** An air bubble has almost no mass of its own. Released from rest in water, with what acceleration does it start to rise? (The added mass of a sphere is half the displaced mass.)

<details>
<summary>Answer</summary>

Buoyancy is $\rho Vg$ and the only inertia is $\frac12\rho V$, so the acceleration is $2g = 19.6$ m/s². Without added mass it would be nearly a thousand times $g$.

</details>

**Exercise 4.** A structure obeys $m_sa = F - m_aa$, where the last term is the force of the fluid. A partitioned solver uses the fluid force from the previous round: $m_sa_{k+1} = F - m_aa_k$. When does this converge? For $m_s = 2$ kg and $m_a = 3$ kg, find the relaxation factors $\omega$ for which $a_{k+1} = (1 - \omega)a_k + \omega(F - m_aa_k)/m_s$ converges, and the best one.

<details>
<summary>Answer</summary>

Subtract the exact solution: the error obeys $e_{k+1} = -(m_a/m_s)e_k$, so it shrinks only if $m_a < m_s$. No time step appears, so a smaller one does not help. With relaxation the factor is $1 - \omega(1 + m_a/m_s) = 1 - 2.5\omega$. Its magnitude is below one for $0 < \omega < 0.8$, and $\omega = 0.4$ converges in one round. Without relaxation the factor is $-1.5$ and the iteration diverges.

</details>

## References

- R. D. Blevins, *Flow-Induced Vibration*, 2nd ed., Van Nostrand Reinhold, 1990.
- M. P. Païdoussis, S. J. Price, E. de Langre, *Fluid-Structure Interactions: Cross-Flow-Induced Instabilities*, Cambridge University Press, 2011.
- R. L. Bisplinghoff, H. Ashley, R. L. Halfman, *Aeroelasticity*, Addison-Wesley, 1955.
- T. Theodorsen, "General theory of aerodynamic instability and the mechanism of flutter", NACA Report 496, 1935.
- P. Causin, J.-F. Gerbeau, F. Nobile, "Added-mass effect in the design of partitioned algorithms for fluid-structure problems", *Computer Methods in Applied Mechanics and Engineering* 194, 2005.
