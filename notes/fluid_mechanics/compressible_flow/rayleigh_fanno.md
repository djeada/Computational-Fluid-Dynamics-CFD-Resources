# Fanno and Rayleigh Flow

Blow air through a long, insulated pipe of constant width. Friction acts against the flow, so the air should slow down. It does the opposite: it leaves faster than it came in. Now replace friction by a flame. Heating also makes the stream faster, and just before it reaches the speed of sound, adding more heat makes it *colder*.

A changing area is not the only thing that drives a gas flow. Friction and heat do so too, and both push the Mach number toward one, from below and from above. At $M = 1$ they reach a limit. A pipe can be too long for its flow, and a flame too hot for its duct. The flow is then **choked**, and conditions upstream have to give way.

The two effects are studied separately, in a duct of constant cross-section:

- **Fanno flow** has friction and no heat exchange: compressed-air lines, bleed ducts, vent pipes.
- **Rayleigh flow** has heat exchange and no friction: combustors, afterburners, ramjets.

Numbers are for air with $\gamma = 1.4$, $R = 287\ \text{J/(kg K)}$ and $c_p = 1004.5\ \text{J/(kg K)}$.

## Friction: Fanno Flow

The surprise has a short explanation. Friction lowers the pressure along the pipe. At lower pressure the gas takes more room. The pipe does not get wider and the mass must pass, so the gas has to move faster.

To make this quantitative, follow a slice of the pipe of length $dx$ and diameter $D$. The wall holds the gas back with the shear stress $\tau_w$, written with the Darcy friction factor $f_D$ of [pipe flow](../internal_flow/pipes.md) as $`\tau_w = \frac{f_D}{8}\rho V^2`$. (Books on gas dynamics often use the Fanning factor $f = f_D/4$. Their $4fL/D$ is our $f_D L/D$.) Three relations hold between the small changes in the slice.

*Mass*: $\rho V$ is constant, so

$$
\frac{d\rho}{\rho} = -\frac{dV}{V}
$$

*Energy*: $c_p T + V^2/2$ is constant, because [friction does not remove energy](thermodynamics.md). With $V^2 = M^2\gamma RT$,

$$
\frac{dT}{T} = -(\gamma - 1)M^2 \frac{dV}{V}
$$

As the gas speeds up, it cools. In the ideal-gas law the relative changes add, $dp/p = d\rho/\rho + dT/T$, so

$$
\frac{dp}{p} = -\left[1 + (\gamma - 1)M^2\right] \frac{dV}{V}
$$

*Momentum*: pressure drop, acceleration and friction balance. Divided by $p$, and with $\rho V^2 = \gamma p M^2$,

```math
\frac{dp}{p} + \gamma M^2 \frac{dV}{V} + \frac{\gamma M^2}{2} \frac{f_D\,dx}{D} = 0
```

Insert the pressure from the line above. The terms with $\gamma M^2$ combine and leave

```math
\frac{dV}{V} = \frac{\gamma M^2}{2(1 - M^2)}\, \frac{f_D\,dx}{D}
```

Everything said in the introduction is in this one line. Below $M = 1$ the right side is positive, and friction accelerates the flow. Above $M = 1$ it is negative, and friction slows it. Near $M = 1$ the denominator goes to zero and the change becomes ever more abrupt.

### How Long May a Pipe Be?

Replace $V$ by $M$ and integrate from a given Mach number to $M = 1$. The length covered is the **choking length** $L^*$:

$$
\frac{f_D L^*}{D} = \frac{1 - M^2}{\gamma M^2} + \frac{\gamma + 1}{2\gamma}
\ln\left[\frac{(\gamma + 1) M^2}{2 + (\gamma - 1) M^2}\right]
$$

For a shorter pipe of length $L$ the lengths subtract: what is left at the end is $`f_D L_2^*/D = f_D L_1^*/D - f_D L/D`$, and that gives $M_2$.

The state at any point is found by comparing with the state the flow would have at $M = 1$, marked by an asterisk. From the constant total temperature and constant $\rho V$,

```math
\frac{T}{T^*} = \frac{\gamma + 1}{2 + (\gamma - 1) M^2},
\qquad \frac{p}{p^*} = \frac{1}{M} \sqrt{\frac{T}{T^*}},
\qquad \frac{\rho}{\rho^*} = \frac{V^*}{V} = \frac{p}{p^*}\frac{T^*}{T}
```

```math
\frac{p_0}{p_0^*} = \frac{1}{M}\left[\frac{2 + (\gamma - 1) M^2}{\gamma + 1}\right]^{\frac{\gamma + 1}{2(\gamma - 1)}}
```

The last expression is the area ratio $`A/A^*`$ of [isentropic flow](isentropic_flow.md). That is no accident: for a given mass flow and total temperature, losing total pressure and narrowing the duct use up the same reserve.

| $M$ | $f_D L^*/D$ | $T/T^*$ | $p/p^*$ | $p_0/p_0^*$ |
| --: | --: | --: | --: | --: |
| $0.2$ | $14.533$ | $1.1905$ | $5.4554$ | $2.9635$ |
| $0.3$ | $5.2993$ | $1.1788$ | $3.6191$ | $2.0351$ |
| $0.5$ | $1.0691$ | $1.1429$ | $2.1381$ | $1.3398$ |
| $0.8$ | $0.0723$ | $1.0638$ | $1.2893$ | $1.0382$ |
| $1$ | $0$ | $1$ | $1$ | $1$ |
| $1.5$ | $0.1360$ | $0.8276$ | $0.6065$ | $1.1762$ |
| $2$ | $0.3050$ | $0.6667$ | $0.4082$ | $1.6875$ |
| $3$ | $0.5222$ | $0.4286$ | $0.2182$ | $4.2346$ |

Look at the first column. Going from $M = 0.2$ to $0.3$ takes nearly two thirds of the whole length. The step from $0.8$ to $1$ takes a few diameters. For supersonic flow the lengths are short from the start, and even an infinite Mach number allows only $0.8215$. With $f_D = 0.02$ that is 41 diameters.

### Example: Compressed Air in a Pipe

Air enters a pipe with $D = 5\ \text{cm}$ and $f_D = 0.02$ at $M_1 = 0.3$, $300\ \text{K}$ and $200\ \text{kPa}$. The pipe is $8\ \text{m}$ long. How does the air come out?

The choking length is $`L^* = 5.2993 \times 0.05/0.02 = 13.25\ \text{m}`$, so the pipe is not choked. The friction length used is $0.02 \times 8/0.05 = 3.2$, and $5.2993 - 3.2 = 2.0993$ is left, which belongs to $M_2 = 0.412$. Then

|  | entry | exit |
| --- | --: | --: |
| Mach number | $0.300$ | $0.412$ |
| speed | $104.2\ \text{m/s}$ | $142.0\ \text{m/s}$ |
| temperature | $300.0\ \text{K}$ | $295.4\ \text{K}$ |
| pressure | $200.0\ \text{kPa}$ | $144.5\ \text{kPa}$ |
| total pressure | $212.9\ \text{kPa}$ | $162.4\ \text{kPa}$ |

The mass flow, $\rho V A$, is $0.475\ \text{kg/s}$ at both ends. Had we ignored compressibility, the Darcy–Weisbach formula would give a pressure drop of $3.2 \times 12.6\ \text{kPa} = 40\ \text{kPa}$ instead of $55.5$.

![Speed and pressure of air in a pipe with and without density changes](../../../scripts/plots/compressible_vs_incompressible/compressible_vs_incompressible.png)

The figure compares the two models for a pipe of $13\ \text{m}$, almost the choking length. Over the first two metres the speeds differ by less than 7%. At the end the real air is two and a half times faster, and its pressure has fallen nearly twice as far.

### When the Pipe Is Too Long

Now connect a pipe of $20\ \text{m}$ to the same reservoir, which has $p_{01} = 212.9\ \text{kPa}$ and $T_{01} = 305.4\ \text{K}$. It needs $f_D L/D = 8$, more than the $5.3$ available at $M_1 = 0.3$. The flow cannot pass through $M = 1$ inside the pipe, because friction pushes it back toward one from either side. So the entry adjusts. Pressure waves run upstream until the entry Mach number has dropped to the value whose choking length is exactly $20\ \text{m}$: $M_1 = 0.256$. The mass flow falls to $`86.6\%`$.

![Mach number and pressure along pipes of 8, 13.25 and 20 metres](../../../scripts/plots/fanno_rayleigh_flow/fanno_pipe.png)

The gas leaves the two longer pipes at $M = 1$, whatever the pressure outside, provided that it is below the exit pressures of $55$ and $48\ \text{kPa}$. If it is higher, as in ordinary surroundings, the pipe is not choked at all, and the outside pressure fixes the exit instead. Notice how the pressure plunges in the last metre. An explicit simulation with uniform cells resolves this badly.

A supersonic stream reacts differently, since it receives no warning from downstream. If the duct is longer than $L^*$, a [normal shock](shock_waves.md) appears inside it. A shock leaves the total temperature and the mass flow alone, so the flow stays on the same Fanno line but on its subsonic side, where the remaining length is larger. At $M_1 = 3$ the limit without a shock is $f_D L/D = 0.522$. With a shock right at the entry, $M$ becomes $0.475$ and $1.292$ is possible. For lengths in between, the shock stands somewhere inside. For greater lengths it moves into the nozzle that feeds the duct.

## Heat: Rayleigh Flow

Remove the friction and add the heat $dq$ to each kilogram as it passes. Momentum is now simply $`dp = -\rho V\,dV`$, or $`dp/p = -\gamma M^2\,dV/V`$. With $`d\rho/\rho = -dV/V`$ as before, the gas law gives

$$
\frac{dT}{T} = \left(1 - \gamma M^2\right) \frac{dV}{V}
$$

The heat goes into temperature and kinetic energy, $`dq = c_p\,dT + V\,dV`$. Divide by $c_p T$ and insert $dT$:

```math
\frac{dV}{V} = \frac{1}{1 - M^2}\, \frac{dq}{c_p T}
```

The same factor as before: heating accelerates a subsonic stream and slows a supersonic one. Combining the two results,

```math
\frac{dT}{T} = \frac{1 - \gamma M^2}{1 - M^2}\, \frac{dq}{c_p T}
```

Between $M = 1/\sqrt{\gamma} = 0.845$ and $M = 1$ the numerator is negative while the denominator is positive. There **heating cools the gas**. The stream accelerates so strongly that the heat supplied does not cover the bill, and the gas pays the rest from its own thermal energy.

Heating also costs total pressure, even without friction. The entropy rises by $dq/T$, with the heat entering at the static temperature $T$, while the total temperature rises by $`dT_0 = dq/c_p`$. Put both in the entropy formula written with total quantities:

```math
\frac{dp_0}{p_0} = -\frac{\gamma M^2}{2}\, \frac{dT_0}{T_0}
```

The loss grows with $M^2$. This is why the air in a jet engine is slowed down before fuel is burned in it.

### The Finite Relations

For finite amounts of heat, integrate, or go back to the balances. Since $p + \rho V^2 = p(1 + \gamma M^2)$ is constant,

```math
\frac{p}{p^*} = \frac{1 + \gamma}{1 + \gamma M^2},
\qquad \frac{T}{T^*} = M^2 \left(\frac{1 + \gamma}{1 + \gamma M^2}\right)^2,
\qquad \frac{T_0}{T_0^*} = \frac{(\gamma + 1) M^2 \left[2 + (\gamma - 1) M^2\right]}{\left(1 + \gamma M^2\right)^2}
```

```math
\frac{p_0}{p_0^*} = \frac{1 + \gamma}{1 + \gamma M^2}\left[\frac{2 + (\gamma - 1) M^2}{\gamma + 1}\right]^{\gamma/(\gamma - 1)}
```

The heat enters through the total temperature alone: $q = c_p(T_{02} - T_{01})$.

| $M$ | $T_0/T_0^*$ | $T/T^*$ | $p/p^*$ | $p_0/p_0^*$ |
| --: | --: | --: | --: | --: |
| $0.2$ | $0.1736$ | $0.2066$ | $2.2727$ | $1.2346$ |
| $0.3$ | $0.3469$ | $0.4089$ | $2.1314$ | $1.1985$ |
| $0.5$ | $0.6914$ | $0.7901$ | $1.7778$ | $1.1141$ |
| $0.845$ | $0.9796$ | $1.0286$ | $1.2000$ | $1.0116$ |
| $1$ | $1$ | $1$ | $1$ | $1$ |
| $2$ | $0.7934$ | $0.5289$ | $0.3636$ | $1.5031$ |
| $3$ | $0.6540$ | $0.2803$ | $0.1765$ | $3.4245$ |

$`T_0/T_0^*`$ never exceeds one. The stream can take only the heat that brings it to $M = 1$:

```math
q_\text{max} = c_p \left(T_0^* - T_{01}\right)
```

### Example: a Combustor

Air enters a constant-area combustor at $M_1 = 0.2$, $400\ \text{K}$ and $150\ \text{kPa}$, and the flame adds $800\ \text{kJ/kg}$. Treat the gas as air throughout.

The total temperature rises from $T_{01} = 400 \times 1.008 = 403.2\ \text{K}$ to $`T_{02} = 403.2 + 800\,000/1004.5 = 1199.6\ \text{K}`$. The limit for this stream is $`T_0^* = 403.2/0.17355 = 2323\ \text{K}`$. So $`T_{02}/T_0^* = 0.5164`$, which belongs to $M_2 = 0.393$. The ratios of the table then give

|  | entry | exit |
| --- | --: | --: |
| Mach number | $0.200$ | $0.393$ |
| speed | $80.2\ \text{m/s}$ | $268.6\ \text{m/s}$ |
| temperature | $400\ \text{K}$ | $1164\ \text{K}$ |
| pressure | $150.0\ \text{kPa}$ | $130.3\ \text{kPa}$ |
| total pressure | $154.2\ \text{kPa}$ | $144.9\ \text{kPa}$ |

As a check, $p + \rho V^2 = 158.4\ \text{kPa}$ at both ends. Six percent of the total pressure is lost although no friction was included.

![Temperatures, Mach number and total pressure as the combustor is heated until it chokes](../../../scripts/plots/fanno_rayleigh_flow/rayleigh_heating.png)

Keep adding heat. The total temperature rises in a straight line, since it only counts the energy supplied. The static temperature falls behind as more goes into speed. It peaks at $1991\ \text{K}$ and has dropped by $55\ \text{K}$ when the stream chokes at $1929\ \text{kJ/kg}$. By then 19% of the total pressure has gone.

### Too Much Heat

If the burner supplies $2500\ \text{kJ/kg}$ anyway, a subsonic stream reacts like the pipe that was too long. It takes in less air. The exit total temperature is now $2892\ \text{K}$, and this must equal $`T_0^*`$. So $`T_{01}/T_0^* = 0.1394`$, the entry Mach number drops to $0.177$, and the mass flow falls to $`89\%`$ (with the same upstream total pressure).

A supersonic stream has no such mild way out. In Fanno flow a shock in the duct gained some length. Here it gains nothing: a shock changes neither $T_0$ nor $\rho V$ nor $p + \rho V^2$, so the choking temperature $`T_0^*`$ is the same on both sides of it. The shock has to move out of the duct, into the intake, and the engine swallows less air. For a ramjet this *unstart* is a violent event.

## Both Flows on One Diagram

The two processes become easy to remember on a plot of temperature against entropy. Each curve collects all states with the same mass flux and either the same total enthalpy (Fanno) or the same $p + \rho V^2$ (Rayleigh).

![Fanno and Rayleigh lines on a temperature-entropy diagram with the direction of friction and heating](../../../scripts/plots/fanno_rayleigh_flow/fanno_rayleigh_ts.png)

Friction and heating both raise the entropy, so both move the state to the right. The curves end at a nose where $M = 1$ and the entropy is greatest. There is no way to go on, and that is choking. The arrows also show the differences. Friction cools a subsonic stream slightly, while heating mostly warms it and cools it only past the red dot. Cooling a stream lowers its entropy and moves it back along the Rayleigh line, away from $M = 1$. Friction has no such reverse.

A normal shock conserves the mass flux, the total enthalpy *and* $p + \rho V^2$. Its two end states must therefore lie on both curves at once.

![Fanno and Rayleigh lines through a Mach 2 state, crossing again at the state behind a normal shock](../../../scripts/plots/fanno_rayleigh_flow/shock_on_both_lines.png)

Drawn through the same Mach 2 state, the curves cross at one other point, $M = 0.577$. That is the state behind the shock. The jump goes to the right, toward higher entropy, and never back. In numbers, the Fanno ratios give $p_2/p_1 = 1.8371/0.4082 = 4.50$ and the Rayleigh ratios $1.6364/0.3636 = 4.50$, the value of the [normal-shock formula](shock_waves.md).

|  | friction, $M < 1$ | friction, $M > 1$ | heating, $M < 1$ | heating, $M > 1$ |
| --- | --- | --- | --- | --- |
| $M$, $V$ | rise | fall | rise | fall |
| $p$, $\rho$ | fall | rise | fall | rise |
| $T$ | falls | rises | rises, falls above $M = 0.845$ | rises |
| $T_0$ | same | same | rises | rises |
| $p_0$ | falls | falls | falls | falls |

## What the Models Leave Out

Real ducts have both friction and heat transfer. In a long buried gas pipeline the gas has time to take up heat from the ground, and its temperature stays constant instead of its total temperature. Such *isothermal* flow is limited at $M = 1/\sqrt{\gamma} = 0.845$, not at one. This is the same number as the temperature peak of Rayleigh flow, and the two are easily confused.

A flame also changes the gas. Combustion products have other values of $\gamma$ and $R$, and at $2000\ \text{K}$ the heat capacity of air is about [23% higher](thermodynamics.md) than assumed here, so temperatures come out too high. And most combustors widen along the way, precisely to avoid choking. Engine designers add all these influences in one differential equation, as Shapiro shows. The two limiting cases remain the way to understand the answer.

## Related Scripts

- [Fanno and Rayleigh Flow](../../../scripts/plots/fanno_rayleigh_flow/): computes both flows, their inverse relations, and the pipe and combustor of this note.
- [compressible_vs_incompressible](../../../scripts/plots/compressible_vs_incompressible/): compares Fanno flow in a long pipe with the constant-density (Darcy–Weisbach) solution from the same inlet state.

## Exercises

**Exercise 1.** Air enters a duct of $2\ \text{cm}$ diameter with $f_D = 0.016$ at $M_1 = 3$ and flows through $0.5\ \text{m}$. Find $M_2$ and the ratios of temperature, pressure and total pressure.

<details>
<summary>Answer</summary>

$f_D L/D = 0.4$, which leaves $0.5222 - 0.4 = 0.1222$. The supersonic root is $M_2 = 1.462$. Then $T_2/T_1 = 1.96$, $p_2/p_1 = 2.87$ and $p_{02}/p_{01} = 0.272$. Nearly three quarters of the total pressure are gone after 25 diameters. This is one reason why the test sections of supersonic wind tunnels are kept short.

</details>

**Exercise 2.** A subsonic stream enters a frictionless heated duct at $M_1 = 0.3$ with $T_{01} = 400\ \text{K}$. How much heat can it take before it chokes?

<details>
<summary>Answer</summary>

$`T_0^* = 400/0.34686 = 1153\ \text{K}`$ and $q_\text{max} = 1004.5 \times 753.2 = 757\ \text{kJ/kg}$. At $M_1 = 0.2$ the example allowed $1929\ \text{kJ/kg}$: slowing the air first makes a large difference.

</details>

**Exercise 3.** A stream at $M_1 = 3$ and $T_1 = 300\ \text{K}$ receives $300\ \text{kJ/kg}$. Find $M_2$, $T_2$ and the total-pressure ratio. How much more heat would choke it?

<details>
<summary>Answer</summary>

$T_{01} = 840\ \text{K}$, $T_{02} = 1138.7\ \text{K}$ and $`T_0^* = 840/0.65398 = 1284.4\ \text{K}`$. The ratio $0.8865$ has the supersonic root $M_2 = 1.591$. Then $T_2 = 756\ \text{K}$ and $p_{02}/p_{01} = 0.342$. The limit is $446\ \text{kJ/kg}$, so $146$ more. Burning fuel in a supersonic stream is possible but leaves little margin.

</details>

**Exercise 4.** Air flows at $M_1 = 0.05$ through a smooth line with $f_D L/D = 30$, and through a longer one with $f_D L/D = 150$. Compare the exit pressure from Fanno flow with that from the constant-density formula. The Mach number is far below $0.3$. Why is the second result still wrong?

<details>
<summary>Answer</summary>

The constant-density formula gives $`p_2/p_1 = 1 - \frac{\gamma}{2}M_1^2\,(f_D L/D)`$, that is $0.948$ and $0.738$. Fanno flow gives $0.946$ and $0.687$, at exit Mach numbers of $0.053$ and $0.073$. The rule $M < 0.3$ is about density changes caused by *speed*. In the long line the density falls by 31% because *friction* lowers the pressure.

</details>

**Exercise 5.** Use $`dp_0/p_0 = -\frac{\gamma M^2}{2}\,dT_0/T_0`$ to estimate the total-pressure loss in the combustor example, taking the Mach number as constant at the mean value $0.3$. Compare with the exact result.

<details>
<summary>Answer</summary>

$`\ln(p_{02}/p_{01}) \approx -0.7 \times 0.09 \times \ln(1199.6/403.2) = -0.0687`$, so $p_{02}/p_{01} \approx 0.934$. The exact value is $0.939$.

</details>

## References

- Shapiro, A. H., *The Dynamics and Thermodynamics of Compressible Fluid Flow*, Vol. 1, Ronald Press, 1953. Includes the classic treatment of generalised one-dimensional flow with friction and heat transfer.
- Zucker, R. D., and Biblarz, O., *Fundamentals of Gas Dynamics*, 2nd ed., Wiley, 2002.
- Anderson, J. D., *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003. Chapter 3 covers flow with heat addition and with friction.
