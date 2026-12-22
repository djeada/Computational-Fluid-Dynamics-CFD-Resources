# Shock Waves and Expansion Fans

A shock wave is as close to a discontinuity as nature gets. In sea-level air it is a few ten-millionths of a metre thick, a few times the distance a molecule flies between collisions. Within that distance, seen from a fighter flying at $M = 2$, the oncoming air is slowed from $680$ to $255\ \text{m/s}$, compressed to four and a half times its pressure, and heated by two hundred kelvin.

Why would a gas, which is happy to let sound pass gently, do anything so violent? This note first shows how a smooth wave turns into a shock by itself. Then it derives the jump from three conservation laws, extends the result to slanted shocks, and ends with the opposite process, the gentle expansion around a corner.

Numbers are for air with $\gamma = 1.4$ and $R = 287\ \text{J/(kg K)}$. State 1 is ahead of the wave and state 2 behind it.

## How a Shock Is Born

A weak pulse travels at the speed of sound. A strong one does not travel at a single speed. Where the pressure is high the gas is hotter, so sound runs faster there. The gas is also moving forward itself and carries the sound along. Each part of the pulse therefore advances at its own $a + u$, and the crest is the fastest.

![A smooth pressure pulse steepening until its front is vertical](../../../scripts/plots/shock_and_expansion_waves/shock_steepening.png)

The figure shows an exact solution without viscosity: a pulse one metre long whose crest is 20% above atmospheric pressure. The crest gains on the front, and after two metres of travel, six milliseconds, the front is vertical. Beyond that the formula would let the crest overtake the front and give three pressures at one point. That cannot happen. Viscosity and heat conduction, negligible until now, take over in the steep front and hold it at a tiny finite thickness. The result is a shock.

The rear of the pulse does the opposite and becomes ever longer. **Compressions steepen, expansions spread.** This is why there are compression shocks but expansion *fans*. Everyday sound stays sound only because its amplitude is so small that it dies out long before it can steepen.

## The Jump Across a Normal Shock

For most purposes the inside of a shock is irrelevant. Put a thin box around it, move with it, and require that mass, momentum and energy balance. Viscous stresses and heat conduction act only inside the box, not on its faces:

$$
\rho_1 u_1 = \rho_2 u_2
$$

$$
p_1 + \rho_1 u_1^2 = p_2 + \rho_2 u_2^2
$$

$$
h_1 + \frac{u_1^2}{2} = h_2 + \frac{u_2^2}{2}
$$

Together with $p = \rho RT$ and $h = c_p T$, these **Rankine–Hugoniot conditions** are enough to find state 2. One solution is trivial: nothing happens. To find the other, divide the momentum equation by the mass equation and use $a^2 = \gamma p/\rho$:

$$
\frac{a_1^2}{\gamma u_1} - \frac{a_2^2}{\gamma u_2} = u_2 - u_1
$$

The energy equation gives $a$ in terms of $u$. The total temperature is the same on both sides, and with it the speed $`a^*`$ that the gas would have at $M = 1$:

$$
a^2 = \frac{\gamma + 1}{2} a^{*2} - \frac{\gamma - 1}{2} u^2
$$

Insert this on both sides. A factor $u_2 - u_1$ appears everywhere. If it is not zero, that is, if there is a shock at all, it can be cancelled, and what remains is remarkably short:

$$
u_1 u_2 = a^{*2}
$$

This is **Prandtl's relation**. If one speed is above $`a^*`$, the other must be below it. A normal shock always joins a supersonic to a subsonic flow.

From here the ratios follow. Since $`\rho_2/\rho_1 = u_1/u_2 = u_1^2/a^{*2}`$, the energy equation gives the first one below, and the momentum equation the second:

$$
\frac{\rho_2}{\rho_1} = \frac{u_1}{u_2} = \frac{(\gamma + 1) M_1^2}{(\gamma - 1) M_1^2 + 2},
\qquad \frac{p_2}{p_1} = 1 + \frac{2\gamma}{\gamma + 1}\left(M_1^2 - 1\right)
$$

$$
\frac{T_2}{T_1} = \frac{p_2}{p_1} \frac{\rho_1}{\rho_2},
\qquad
M_2^2 = \frac{1 + \frac{\gamma - 1}{2} M_1^2}{\gamma M_1^2 - \frac{\gamma - 1}{2}}
$$

| $M_1$ | $M_2$ | $p_2/p_1$ | $\rho_2/\rho_1$ | $T_2/T_1$ | $p_{02}/p_{01}$ | $(s_2 - s_1)/R$ |
| --: | --: | --: | --: | --: | --: | --: |
| $1.2$ | $0.8422$ | $1.513$ | $1.342$ | $1.128$ | $0.9928$ | $0.0072$ |
| $1.5$ | $0.7011$ | $2.458$ | $1.862$ | $1.320$ | $0.9298$ | $0.0728$ |
| $2$ | $0.5774$ | $4.500$ | $2.667$ | $1.688$ | $0.7209$ | $0.3273$ |
| $3$ | $0.4752$ | $10.333$ | $3.857$ | $2.679$ | $0.3283$ | $1.1137$ |
| $5$ | $0.4152$ | $29.000$ | $5.000$ | $5.800$ | $0.0617$ | $2.7852$ |

![Jumps in pressure, temperature and density, and the total pressure left behind the shock](../../../scripts/plots/shock_and_expansion_waves/normal_shock_jumps.png)

Look at the density in the left panel. Pressure and temperature grow without limit, but the density can never rise by more than $(\gamma + 1)/(\gamma - 1) = 6$. A strong shock heats the gas so much that it resists further compression. Eliminating $M_1$ shows this as a relation between pressure and density alone, the *Hugoniot curve*:

```math
\frac{\rho_2}{\rho_1} = \frac{1 + 6\,p_2/p_1}{6 + p_2/p_1}
\qquad (\gamma = 1.4)
```

At $p_2/p_1 = 4.5$ a shock compresses the gas $2.67$ times. An isentropic compression to the same pressure would reach $4.5^{1/1.4} = 2.93$. The difference is waste heat.

### Example: a Shock at Mach 2

Air at $M_1 = 2$, $288.15\ \text{K}$ and $101.3\ \text{kPa}$ meets a normal shock.

Ahead: $a_1 = 340.3\ \text{m/s}$, $u_1 = 680.5\ \text{m/s}$, $\rho_1 = 1.225\ \text{kg/m}^3$, $T_0 = 1.8 \times 288.15 = 518.7\ \text{K}$, $p_{01} = 7.824 \times 101.3 = 792.8\ \text{kPa}$.

Behind: $p_2 = 456.0\ \text{kPa}$, $T_2 = 486.3\ \text{K}$, $\rho_2 = 3.267\ \text{kg/m}^3$, $u_2 = 680.5/2.667 = 255.2\ \text{m/s}$, $p_{02} = 0.7209 \times 792.8 = 571.5\ \text{kPa}$.

The three balances are easy to check. The mass flux is $`834\ \text{kg/(m}^2\,\text{s)}`$, the momentum flux $p + \rho u^2$ is $668.7\ \text{kPa}$, and $c_p T + u^2/2$ is $521.0\ \text{kJ/kg}$ on both sides. Prandtl's relation gives $680.5 \times 255.2 = 1.737\times10^5\ \text{m}^2/\text{s}^2$, the square of $`a^* = 416.7\ \text{m/s}`$.

### Why There Are No Expansion Shocks

The three balances do not care about direction. They also have solutions for $M_1 < 1$. At $M_1 = 0.8$ they describe a sudden drop to 58% of the pressure, with subsonic flow becoming supersonic. What forbids it is the second law. A shock exchanges no heat with its surroundings, so its entropy change follows from the [total pressure](thermodynamics.md):

$$
\frac{s_2 - s_1}{R} = -\ln \frac{p_{02}}{p_{01}}
$$

For $M_1 = 0.8$ the formulas give $p_{02}/p_{01} = 1.0165$. The entropy would fall, and the total pressure would rise for free. Only the branch $M_1 > 1$ exists.

A numerical scheme does not know this by itself. The [Riemann solver](../../numerical/fvm/riemann_solvers.md) of Roe, for example, can produce expansion shocks unless an *entropy fix* is added.

### What a Shock Costs

The total pressure behind the shock tells how much of the stream's ability to do work is left. For weak shocks the loss is very small. Expanding the logarithm,

$$
\frac{s_2 - s_1}{R} \approx \frac{2\gamma}{3(\gamma + 1)^2}\left(M_1^2 - 1\right)^3
$$

The pressure jump grows like $M_1^2 - 1$, the loss like its third power. This formula is for truly weak shocks: at $M_1 = 1.05$ it is 19% too high, and at $1.2$ it is nearly twice the exact value. Still, a normal shock at $M_1 = 1.2$ costs only 0.7% of the total pressure. At $M_1 = 3$ it costs two thirds.

A jet engine must slow the air to subsonic speed before it reaches the compressor. At $M = 1.2$ a normal shock in front of the inlet does this well enough. At $M = 3$ it would be ruinous, and the way out is the subject of the next section.

### Measuring Speed Behind a Shock

A tube pointed into a supersonic stream has a shock standing in front of its mouth. The gas on the axis passes the shock, which is normal there, and is then brought to rest isentropically. The tube reads $p_{02}$, not $p_{01}$:

$$
\frac{p_{02}}{p_1} = \left[\frac{(\gamma + 1)^2 M_1^2}{4\gamma M_1^2 - 2(\gamma - 1)}\right]^{\gamma/(\gamma - 1)} \frac{1 - \gamma + 2\gamma M_1^2}{\gamma + 1}
$$

This is **Rayleigh's pitot formula**. At $M_1 = 2$ the tube reads $`5.64\,p_1`$. The isentropic formula would lead one to expect $`7.82\,p_1`$.

## Oblique Shocks

Now let the stream meet a wedge that turns it by the angle $\theta$. The shock that forms is slanted, at a *wave angle* $\beta$ to the stream.

Split the velocity into a part along the shock and a part across it. The pressure does not vary along the shock, so nothing changes the tangential part. It passes through unaltered. Seen by someone running along the shock at that speed, the flow is an ordinary normal shock, only with the smaller Mach number

$$
M_{n1} = M_1 \sin\beta
$$

All the ratios of the table apply with $M_{n1}$ in place of $M_1$. Behind the shock, the flow makes the angle $\beta - \theta$ with it, so $M_2 = M_{n2}/\sin(\beta - \theta)$.

The angle $\beta$ comes from geometry. Ahead of the shock $\tan\beta = u_{n1}/u_t$, behind it $\tan(\beta - \theta) = u_{n2}/u_t$, and the ratio of the normal velocities is the density ratio:

$$
\frac{\tan(\beta - \theta)}{\tan\beta} = \frac{(\gamma - 1) M_1^2 \sin^2\beta + 2}{(\gamma + 1) M_1^2 \sin^2\beta}
$$

Solved for $\theta$ this is the **$\theta$–$`\beta`$–$`M`$ relation**:

```math
\tan\theta = 2\cot\beta\, \frac{M_1^2 \sin^2\beta - 1}{M_1^2 (\gamma + \cos 2\beta) + 2}
```

![Wave angle against flow deflection for four Mach numbers, with weak and strong solutions](../../../scripts/plots/shock_and_expansion_waves/theta_beta_mach.png)

Enter the diagram from below with the deflection you need, and go up. For $10^\circ$ at $M = 2$ you meet the curve twice. The lower crossing is the **weak** shock, whose downstream flow is almost always still supersonic. The upper one is the **strong** shock (dashed), nearly normal, with subsonic flow behind. On a body in an open stream the weak one appears. The strong one needs a high pressure downstream to hold it in place, as may happen in an inlet.

At zero deflection the weak branch starts at the Mach angle, $30^\circ$ for $M = 2$. A vanishing shock is a [Mach wave](speed_of_sound.md).

Go farther to the right and the curve ends. The largest possible turn is

| $M_1$ | $1.5$ | $2$ | $3$ | $5$ | $\infty$ |
| --- | --: | --: | --: | --: | --: |
| $\theta_\text{max}$ | $12.1^\circ$ | $23.0^\circ$ | $34.1^\circ$ | $41.1^\circ$ | $45.6^\circ$ |

A blunter body cannot be served by an attached shock. The shock **detaches** and stands ahead as a curved **bow shock**, normal on the axis and fading into a Mach wave far away. The simulation below shows one at $M = 3$ in front of a step, whose vertical face turns the stream by $90^\circ$. Where the bow shock reaches the ceiling (upper left) it turns into a short, nearly normal *Mach stem*. The flow behind it could not be turned back by an attached reflected shock. From there an oblique shock runs down to the step and is reflected up again. The bright spot at the corner of the step is an expansion fan, which comes later in this note.

![Computed bow shock and reflections in Mach 3 flow over a step](../../../scripts/simulations/supersonic_forward_facing_step/supersonic_forward_facing_step.png)

### Example: a Wedge of 10 Degrees at Mach 2

The weak solution is $\beta = 39.3^\circ$, so $M_{n1} = 2\sin 39.3^\circ = 1.267$. The normal-shock formulas at $1.267$ give $M_{n2} = 0.803$, $p_2/p_1 = 1.707$, $T_2/T_1 = 1.170$ and $p_{02}/p_{01} = 0.985$. Behind the shock $M_2 = 0.803/\sin 29.3^\circ = 1.64$.

The strong solution would be $\beta = 83.7^\circ$ with $p_2/p_1 = 4.44$ and $M_2 = 0.604$.

The weak shock costs 1.5% of the total pressure and the normal one at the same speed 28%. This is the secret of supersonic inlets. Slow the air through several weak oblique shocks and finish with a mild normal one. At $M = 3$, two ramps of $12^\circ$ and $15^\circ$ take the Mach number to $2.41$ and $1.80$, and a normal shock does the rest. The total pressure left is $`0.940 \times 0.934 \times 0.814 = 71\%`$, against $`33\%`$ with one normal shock.

## Around a Corner: the Prandtl–Meyer Fan

When the wall turns *away* from the stream the flow has more room, and supersonic flow with more room accelerates. We saw that expansions spread, so there is no jump. The turn is made in infinitely many small steps, each at a Mach wave. The waves all start at the corner, and since the Mach number rises from one to the next, each is inclined a little more flatly. Together they form a fan.

![Pressure and streamlines at Mach 2 into and around a 10 degree corner](../../../scripts/plots/shock_and_expansion_waves/wedge_and_corner.png)

Compare the two halves. On the left the streamlines (orange) kink at the shock. On the right they curve smoothly between the first and the last wave of the fan.

A single Mach wave changes only the velocity component across it. If the flow turns by $d\theta$ and speeds up by $dV$, geometry requires $`dV/V = d\theta\,\tan\mu`$, and $\tan\mu = 1/\sqrt{M^2 - 1}$ because $\sin\mu = 1/M$. So

```math
d\theta = \sqrt{M^2 - 1}\,
\frac{dV}{V} = \frac{\sqrt{M^2 - 1}}{1 + \frac{\gamma - 1}{2} M^2} \frac{dM}{M}
```

where $V = Ma$ and the constant total temperature were used to replace $dV/V$. Integrating from $M = 1$ gives the **Prandtl–Meyer function**

$$
\nu(M) = \sqrt{\frac{\gamma + 1}{\gamma - 1}} \arctan
\sqrt{\frac{\gamma - 1}{\gamma + 1}\left(M^2 - 1\right)} - \arctan \sqrt{M^2 - 1}
$$

It is the angle through which a stream at $M = 1$ must be turned to reach $M$. A turn by $\theta$ from any other Mach number simply adds up:

$$
\nu(M_2) = \nu(M_1) + \theta
$$

| $M$ | $1.5$ | $2$ | $2.5$ | $3$ | $\infty$ |
| --- | --: | --: | --: | --: | --: |
| $\nu$ | $11.91^\circ$ | $26.38^\circ$ | $39.12^\circ$ | $49.76^\circ$ | $130.45^\circ$ |

Every step is infinitely weak, so the whole fan is isentropic. $T_0$ and $p_0$ stay the same.

### Example: a Corner of 10 Degrees at Mach 2

$\nu(M_2) = 26.38^\circ + 10^\circ = 36.38^\circ$ gives $M_2 = 2.385$. With constant $p_0$,

$$
\frac{p_2}{p_1} = \left(\frac{1 + 0.2 \times 2^2}{1 + 0.2 \times 2.385^2}\right)^{3.5} = 0.548,
\qquad \frac{T_2}{T_1} = 0.842
$$

The fan begins at $\mu_1 = 30^\circ$. Its last wave makes $\mu_2 = 24.8^\circ$ with the new flow direction, or $14.8^\circ$ with the old one.

With shocks and fans a thin supersonic wing can be analysed on paper: a shock below, a fan above, and the pressure difference is the lift (Exercise 4). Part of that pressure force points backward. This *wave drag* is there even without any friction.

## Where the Theory Ends

The jump conditions are conservation laws and hold for any gas. The formulas in terms of $M_1$ assume constant specific heats. At $M_1 = 5$ and $T_1 = 220\ \text{K}$ they predict $T_2 = 1276\ \text{K}$, where $c_p$ is already 18% above its cold value. The pressure ratio is hardly affected, since it is set by momentum, but the temperature is lower and the density higher than predicted. At $M_1 = 10$ the formulas give over $4000\ \text{K}$, and the real air dissociates instead.

In CFD, a shock that is a fraction of a micrometre thick cannot be resolved. The scheme spreads it over a few cells. What must be right is the conservation of mass, momentum and energy across them, which puts the shock in the right place with the right strength. The [Sod shock tube](../../../scripts/simulations/sod_shock_tube/) is the standard test.

## Related Scripts

- [Shock Waves and Expansion Fans](../../../scripts/plots/shock_and_expansion_waves/): computes the figures and examples of this note from the exact relations.
- [Mach Cone of a Moving Sound Source](../../../scripts/simulations/mach_cone_moving_source/): simulates the sound of a small source that accelerates from rest to twice the speed of sound and animates its pressure field, from the Doppler-compressed wavefronts of a subsonic source through the pile-up at Mach 1 to the Mach cone of a supersonic one.
- [Supersonic Forward-Facing Step](../../../scripts/simulations/supersonic_forward_facing_step/): solves the 2D compressible Euler equations for a Mach 3 stream that meets a forward-facing step in a wind tunnel, the benchmark of Woodward and Colella (1984), and animates the shock pattern that forms.
- [Riemann Solver Comparison](../../../scripts/algorithms/riemann_solver_comparison/): compares five Riemann solvers inside the same first-order Godunov finite-volume scheme for the 1D Euler equations: the exact solver, Rusanov (local Lax–Friedrichs), HLL, HLLC and Roe with Harten's entropy fix.
- [Sod Shock Tube](../../../scripts/simulations/sod_shock_tube/): animates Sod's shock tube, the standard test of compressible-flow solvers, computed with a first-order Godunov scheme and a second-order MUSCL–Hancock scheme and compared with the exact Riemann solution at every frame.
- [Fanno and Rayleigh Flow](../../../scripts/plots/fanno_rayleigh_flow/): Computes duct flow with friction (Fanno) and with heat addition (Rayleigh), shows both on a temperature–entropy diagram, and solves a compressed-air pipe and a combustor up to the point of choking.

## Exercises

**Exercise 1.** An explosion drives a shock through still air at $288.15\ \text{K}$ and $101.3\ \text{kPa}$. The pressure behind it is twice atmospheric. How fast does the shock travel, and how strong is the wind behind it?

<details>
<summary>Answer</summary>

Move with the shock. From $`p_2/p_1 = 2`$, $`M_1^2 = 1 + \frac{2.4}{2.8} = 1.857`$, so $M_1 = 1.363$ and the shock travels at $1.363 \times 340.3 = 463.7\ \text{m/s}$. The density ratio is $2.4 \times 1.857/(0.4 \times 1.857 + 2) = 1.625$, so in the moving frame the air leaves at $463.7/1.625 = 285.4\ \text{m/s}$. Seen from the ground, it follows the shock at $463.7 - 285.4 = 178\ \text{m/s}$, far more than any hurricane.

</details>

**Exercise 2.** A pitot tube in a supersonic wind tunnel reads eight times the static pressure at the wall. Find the Mach number. What would the isentropic formula give?

<details>
<summary>Answer</summary>

Solving Rayleigh's formula for $p_{02}/p_1 = 8$ gives $M_1 = 2.417$. The isentropic relation gives $`M = \sqrt{5(8^{0.2857} - 1)} = 2.014`$, 17% too low, because it ignores the loss in the shock.

</details>

**Exercise 3.** A wedge of $15^\circ$ is placed in air at $M_1 = 3$. Find the wave angle, the Mach number behind the shock, and the pressure and total-pressure ratios. What happens if the wedge angle is increased to $40^\circ$?

<details>
<summary>Answer</summary>

$\beta = 32.24^\circ$ and $M_{n1} = 1.600$. Then $M_{n2} = 0.668$, $p_2/p_1 = 2.82$, $p_{02}/p_{01} = 0.895$ and $M_2 = 0.668/\sin 17.24^\circ = 2.25$. A wedge of $40^\circ$ exceeds $\theta_\text{max} = 34.1^\circ$, so the shock detaches and a bow shock stands ahead of it.

</details>

**Exercise 4.** A flat plate flies at $M = 2.5$ with an angle of attack of $5^\circ$. Find its lift and wave-drag coefficients from the shock below and the fan above. Compare with linear theory, $c_l = 4\alpha/\sqrt{M^2 - 1}$ and $c_d = 4\alpha^2/\sqrt{M^2 - 1}$.

<details>
<summary>Answer</summary>

Below, a shock with $\theta = 5^\circ$ has $\beta = 27.42^\circ$ and $p_l/p_\infty = 1.380$. Above, $\nu = 39.12^\circ + 5^\circ$ gives $M_u = 2.723$ and $p_u/p_\infty = 0.708$. The dynamic pressure is $`\frac{\gamma}{2}M^2 p_\infty = 4.375\,p_\infty`$, so the force normal to the plate has the coefficient $(1.380 - 0.708)/4.375 = 0.1536$. Hence $c_l = 0.1536\cos 5^\circ = 0.1530$ and $c_d = 0.1536 \sin 5^\circ = 0.0134$. Linear theory gives $0.1523$ and $0.0133$, less than 1% away.

</details>

## References

- Anderson, J. D., *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003. Chapters 3 and 4 cover normal and oblique shocks and expansion waves.
- Liepmann, H. W., and Roshko, A., *Elements of Gasdynamics*, Wiley, 1957 (reprinted by Dover).
- Ames Research Staff, *Equations, Tables, and Charts for Compressible Flow*, NACA Report 1135, 1953. Includes normal-shock tables and oblique-shock charts.
- Anderson, J. D., *Fundamentals of Aerodynamics*, McGraw-Hill.
