# Isentropic Flow

To speed water up, squeeze the hose. The same trick works for air, but only up to a point: at the speed of sound it stops working, and to go faster the passage has to *widen*. A rocket nozzle narrows to a throat and then opens into a bell for exactly this reason. And once the flow in the throat has reached the speed of sound, no amount of suction at the far end will draw a single gram more through it.

Both facts come out of one simple model. Gas flows steadily through a duct whose cross-section $A(x)$ changes slowly. Speed, pressure and temperature are taken as uniform over each cross-section, and friction and heat exchange are neglected, so the [entropy](thermodynamics.md) is the same everywhere. This *quasi-one-dimensional isentropic* model predicts the pressures, exit speed and mass flow of a well-made nozzle to within a few percent.

Numbers are for air with $\gamma = 1.4$ and $R = 287\ \text{J/(kg K)}$.

## One Number Fixes Everything

The gas comes from a large tank, where it is practically at rest at the pressure $p_0$ and temperature $T_0$. Without heat, work or losses, these stay the *total* values at every point of the duct. The local state then depends only on the Mach number:

$$
\frac{T}{T_0} = \left(1 + \frac{\gamma - 1}{2} M^2\right)^{-1},
\qquad \frac{p}{p_0} = \left(\frac{T}{T_0}\right)^{\gamma/(\gamma - 1)},
\qquad \frac{\rho}{\rho_0} = \left(\frac{T}{T_0}\right)^{1/(\gamma - 1)}
$$

One state deserves its own symbol. Where $M = 1$, quantities carry an asterisk:

```math
\frac{T^*}{T_0} = \frac{2}{\gamma + 1} = 0.8333,
\qquad
\frac{p^*}{p_0} = 0.5283,
\qquad
\frac{\rho^*}{\rho_0} = 0.6339
```

Remember $0.53$. If the pressure outside a tank is less than about half the pressure inside, the gas leaves at the speed of sound or faster.

| $M$ | $T/T_0$ | $p/p_0$ | $\rho/\rho_0$ | $A/A^*$ |
| --: | --: | --: | --: | --: |
| $0.3$ | $0.9823$ | $0.9395$ | $0.9564$ | $2.0351$ |
| $0.5$ | $0.9524$ | $0.8430$ | $0.8852$ | $1.3398$ |
| $0.8$ | $0.8865$ | $0.6560$ | $0.7400$ | $1.0382$ |
| $1$ | $0.8333$ | $0.5283$ | $0.6339$ | $1$ |
| $1.5$ | $0.6897$ | $0.2724$ | $0.3950$ | $1.1762$ |
| $2$ | $0.5556$ | $0.1278$ | $0.2300$ | $1.6875$ |
| $3$ | $0.3571$ | $0.0272$ | $0.0762$ | $4.2346$ |

The values agree with the tables of NACA Report 1135. The last column is explained next.

## Why a Supersonic Stream Needs a Wider Duct

The same mass passes every section each second, so $\rho V A$ is constant. Compare two sections close together:

$$
\frac{d\rho}{\rho} + \frac{dV}{V} + \frac{dA}{A} = 0
$$

As shown in [the previous note](speed_of_sound.md), $`d\rho/\rho = -M^2\,dV/V`$ along a streamline without friction. Hence

$$
\frac{dA}{A} = \left(M^2 - 1\right) \frac{dV}{V}
$$

Read it as a contest. When the gas speeds up it needs less room because it moves faster, and more room because it has expanded. Below $M = 1$ the first effect wins and the duct must narrow. Above $M = 1$ the gas expands faster than it accelerates, and the duct must widen. A 1% larger area slows a stream at $M = 0.5$ by $`1.33\%`$, but speeds one at $M = 2$ up by $`0.33\%`$.

![Speed, density and mass flux against Mach number, and the area ratio with its two solutions](../../../scripts/plots/nozzle_flow/nozzle_area_mach.png)

The left panel shows the contest directly. The speed rises, the density falls, and their product, the mass carried per unit area, peaks at $M = 1$. At $M = 1$ the relation above requires $dA = 0$. **A steady flow can pass through the speed of sound only at a throat.** The reverse is not true. If the flow in a throat is still subsonic, $dV = 0$ there, and the speed merely has a maximum, as in a Venturi meter.

### The Area–Mach Relation

To turn this into numbers, write the mass flow in terms of the tank. With $\rho = p/(RT)$ and $V = M\sqrt{\gamma R T}$,

```math
\dot m = \rho V A = \frac{p_0 A}{\sqrt{T_0}}
\sqrt{\frac{\gamma}{R}}\, M
\left(1 + \frac{\gamma - 1}{2} M^2\right)^{-\frac{\gamma + 1}{2(\gamma - 1)}}
```

The mass flow is the same at every section. Compare a section of area $A$ with the one where $M = 1$, whose area is $`A^*`$. The tank values cancel:

$$
\frac{A}{A^*} = \frac{1}{M}\left[\frac{2}{\gamma + 1}\left(1 + \frac{\gamma - 1}{2}
M^2\right)\right]^{\frac{\gamma + 1}{2(\gamma - 1)}}
$$

This is the curve in the right panel. For every area ratio above one there are two answers. A section twice as large as the throat can carry the flow at $M = 0.306$ or at $M = 2.197$. The geometry does not say which; the pressure at the exit will. The relation cannot be solved for $M$ by hand, so programs bracket the root on one side of $M = 1$ and close in on it.

If the flow is nowhere sonic, $`A^*`$ is simply the size a throat would need to have. It is a property of the flow, not necessarily a place.

![Mach number in a converging-diverging nozzle at the design condition](../../../scripts/plots/nozzle_flow/nozzle_flow.png)

In this nozzle, inlet and exit are both twice as large as the throat. The white streamlines divide the flow into eight equal shares. The two halves look the same, but the gas enters at $M = 0.31$ and leaves at $M = 2.20$.

## Choking

The largest possible mass flow through an area is reached with $M = 1$ in it:

```math
\dot m_\text{max} = \frac{p_0 A^*}{\sqrt{T_0}} \sqrt{\frac{\gamma}{R}}
\left(\frac{2}{\gamma + 1}\right)^{\frac{\gamma + 1}{2(\gamma - 1)}} = 0.04042\,
\frac{p_0 A^*}{\sqrt{T_0}} \quad \text{(air, SI units)}
```

A nozzle that carries this much is **choked**. Lowering the pressure at the exit does not help any more, and there is a simple reason. The news that the pressure has dropped travels upstream at the speed of sound relative to the gas. In the throat the gas comes the other way at the same speed. The message never arrives, and the tank keeps delivering as before.

To push more through, raise $p_0$ or enlarge the throat. Engineers turn this into a virtue: a choked orifice is a cheap and accurate flow controller, because the flow depends only on the upstream side.

![Mass flow against back pressure for a converging and a converging-diverging nozzle](../../../scripts/plots/nozzle_flow/nozzle_mass_flow.png)

The blue curve is a *converging* nozzle, whose smallest section is its exit. Follow it from right to left. At $p_b = p_0$ nothing flows. As the outside pressure (the *back pressure* $p_b$) is lowered, the flow rises steeply, then flattens, and at $p_b/p_0 = 0.528$ it stops rising. The approach is gentle: at $p_b/p_0 = 0.6$ it is already at $`98.9\%`$. Beyond the critical point the gas leaves at $M = 1$ and $`p^* > p_b`$, and it finishes its expansion outside, in the free jet.

The orange curve shows a nozzle with a widening part behind the throat. It chokes already at $p_b/p_0 = 0.937$. The diverging part slows the gas down again and recovers most of its pressure, so a small pressure difference is enough to reach the speed of sound in the throat.

## A Nozzle at the Wrong Pressure

What does the flow do when the back pressure of a converging–diverging nozzle does not match its shape? Take the nozzle above, with $A_e/A_t = 2$, and lower $p_b$ step by step.

![Mach number and pressure along the nozzle for four back pressures](../../../scripts/plots/nozzle_flow/nozzle_regimes.png)

**Down to $p_b/p_0 = 0.937$** the flow is subsonic throughout (gray). It speeds up to the throat and slows down again. At $0.937$ the throat just reaches $M = 1$. From here on the mass flow is fixed.

**Between $0.937$ and $0.513$** the gas behind the throat follows the supersonic branch (blue) for a while. But that branch leads to a very low pressure, and the gas has to come out at $p_b$. No smooth isentropic flow can do this, since the area ratio allows only two exit states. The way out is a jump: a **normal shock**, treated in the [next note](shock_waves.md). Behind it the flow is subsonic and slows down until it meets the back pressure. The lower $p_b$, the farther downstream the shock stands and the stronger it is.

**At $0.513$** the shock has reached the exit. Below that value nothing inside the nozzle changes any more.

**Between $0.513$ and $0.094$** the gas leaves the nozzle at a pressure *below* its surroundings. The nozzle is **over-expanded**, and oblique shocks at the lip raise the pressure of the jet.

**At $0.094$** the exit pressure equals the back pressure. This is the *design* condition.

**Below $0.094$** the nozzle is **under-expanded**. The jet leaves with pressure to spare and bulges out through expansion fans at the lip.

In both mismatched cases the waves are reflected back and forth between the edges of the jet, which gives the chain of bright "shock diamonds" behind a rocket or a jet engine with its afterburner lit.

### Worked Example

A nozzle has a throat of $10\ \text{cm}^2$ and an exit of $20\ \text{cm}^2$. The tank holds air at $1\ \text{MPa}$ and $500\ \text{K}$.

*Mass flow.* If the nozzle is choked,

$$
\dot m = 0.04042 \times \frac{10^6 \times 10^{-3}}{\sqrt{500}} = 1.808\ \text{kg/s}
$$

As a check, compute the throat itself: $`T^* = 416.7\ \text{K}`$, $`V^* = \sqrt{1.4 \times 287 \times 416.7} = 409.2\ \text{m/s}`$, $`\rho^* = 528.3\times10^3/(287 \times 416.7) = 4.418\ \text{kg/m}^3`$. The product $`\rho^* V^* A_t`$ is again $1.808\ \text{kg/s}$.

*Design exit.* The supersonic root for $A/A^* = 2$ is $M_e = 2.197$. Then $T_e = 254.4\ \text{K}$, $p_e = 93.9\ \text{kPa}$ and $V_e = 2.197 \times 319.7 = 702.5\ \text{m/s}$. The energy balance agrees: $V_e^2/2 = 246.7\ \text{kJ/kg}$ is what $c_p(T_0 - T_e)$ gives.

*At sea level*, $p_b = 101.3\ \text{kPa}$ is slightly above $p_e$, so the jet is a little over-expanded. A weak shock at the lip, at $28^\circ$ to the flow, turns the edge of the jet inward by $1.3^\circ$ and makes up the difference.

*Thrust.* The force on the nozzle and its tank is the momentum leaving per second plus the pressure left over at the exit:

$$
F = \dot m V_e + (p_e - p_b)A_e = 1270 - 15 = 1255\ \text{N}
$$

Cut off the diverging part and the same mass leaves at $409.2\ \text{m/s}$ and $528.3\ \text{kPa}$, with a thrust of $740 + 427 = 1167\ \text{N}$. The bell adds 7.6%. At this modest pressure ratio that is all it can do. In a vacuum with a large bell the gain is much greater.

*With a back pressure of $`800\ \text{kPa}`$*, where does the shock stand? It lowers the total pressure from $p_{01}$ to an unknown $p_{02}$. Mass conservation helps. The flow is sonic in the throat, and behind the shock it could be made sonic again in some area $`A_2^*`$. Both would carry the same mass at the same $T_0$, so $`p_{01}A_t = p_{02}A_2^*`$. Therefore

$$
\frac{p_e}{p_{02}} \frac{A_e}{A_2^*} = \frac{p_b}{p_{01}} \frac{A_e}{A_t} = 0.8 \times
2 = 1.6
$$

The left side depends only on $M_e$, and solving gives $M_e = 0.357$. At this Mach number $p_e/p_{02} = 0.9156$, so $p_{02} = 873.7\ \text{kPa}$. A shock that leaves $`87.4\%`$ of the total pressure stands at $M_1 = 1.656$ (from the shock relations), and this Mach number occurs where $A/A_t = 1.297$. The orange curve in the figure jumps there.

## Where the Model Ends

Real walls carry a [boundary layer](../viscous_flow/boundary_layers.md), which takes up part of the area. Nozzle makers express this as a *discharge coefficient*, the true mass flow divided by the ideal one. It is about $0.98$ to $0.99$ for a smooth contoured nozzle, and closer to $0.6$ for a sharp-edged hole, where the jet contracts behind the edge.

The boundary layer matters most when a shock stands inside. The sudden pressure rise lifts it off the wall, and the clean normal shock of the model becomes a branched pattern with separated flow behind it. Strongly over-expanded nozzles separate in the same way, sometimes on one side first. This is one reason why engines with bells designed for vacuum are not normally run at sea level.

Finally, the model assumes a constant $\gamma$ and gas that stays gas. In a hypersonic wind tunnel the air may get cold enough to condense. Expanding from $300\ \text{K}$ to $M = 5$ would cool it to $50\ \text{K}$, which is why such tunnels heat their air first.

## Related Scripts

- [nozzle_flow](../../../scripts/plots/nozzle_flow/): computes the figures and the worked example of this note, including the position of the normal shock for a given back pressure.

## Exercises

**Exercise 1.** Air at $500\ \text{kPa}$ and $300\ \text{K}$ in a large tank escapes through a well-rounded hole of $2\ \text{cm}$ diameter. Find the exit Mach number and the mass flow for a back pressure of (a) $300\ \text{kPa}$ and (b) $200\ \text{kPa}$.

<details>
<summary>Answer</summary>

(a) $p_b/p_0 = 0.6$ is above $0.528$, so $p_e = p_b$ and $`M_e = \sqrt{5(0.6^{-0.2857} - 1)} = 0.886`$. Then $T_e = 259.3\ \text{K}$, $V_e = 286.1\ \text{m/s}$, $\rho_e = 4.032\ \text{kg/m}^3$, and with $A = 3.142\times10^{-4}\ \text{m}^2$, $\dot m = 0.362\ \text{kg/s}$.

(b) $0.4$ is below $0.528$: choked, $M_e = 1$, and $`\dot m = 0.04042 \times 5\times10^5 \times 3.142\times10^{-4}/\sqrt{300} = 0.367\ \text{kg/s}`$. Another $100\ \text{kPa}$ of pressure difference has added 1.2%.

</details>

**Exercise 2.** A rocket nozzle has $A_e/A_t = 4$. Treat the gas as air. (a) Find the design Mach number and $p_e/p_0$. (b) Which chamber pressure gives a perfectly expanded jet at sea level? (c) For which $p_b/p_0$ does a normal shock stand inside?

<details>
<summary>Answer</summary>

(a) $M_e = 2.940$ and $p_e/p_0 = 0.0298$. (b) $101.3/0.02979 = 3.40\ \text{MPa}$. (c) The subsonic root is $M = 0.147$ with $p/p_0 = 0.985$. A normal shock at $M = 2.940$ multiplies the pressure by $9.92$, which gives $0.295$. A shock stands inside for $0.295 < p_b/p_0 < 0.985$.

</details>

**Exercise 3.** The tank of Exercise 1 has a volume of $1\ \text{m}^3$. Estimate how long it takes to lose half its pressure through the hole into the atmosphere, assuming that the air in the tank stays at $300\ \text{K}$.

<details>
<summary>Answer</summary>

The hole stays choked throughout, since $101/250 = 0.41 < 0.528$. The mass in the tank is $m = p_0 \mathcal{V}/(RT_0)$ and the outflow is $`0.04042\,p_0 A/\sqrt{T_0}`$, both proportional to $p_0$. The pressure therefore decays exponentially with the time constant

```math
\tau = \frac{\mathcal{V}}{0.04042\,R\sqrt{T_0}\,A}
= \frac{1}{0.04042 \times 287 \times 17.32 \times 3.142\times10^{-4}} = 15.8\ \text{s}
```

and halves in $\tau\ln 2 = 11\ \text{s}$. In reality the remaining air cools as it expands, which changes the result somewhat.

</details>

**Exercise 4.** Show from $`dA/A = (M^2 - 1)\,dV/V`$ that a smooth throat with $A \approx A_t(1 + cx^2)$ lets the Mach number pass through one with a finite slope, although $dA = 0$ there. Find $dM/dx$ at the throat.

<details>
<summary>Answer</summary>

Near $M = 1$ the area–Mach relation is itself a parabola. With $V$ and $M$ related by $`dV/V = dM/[M(1 + \frac{\gamma - 1}{2}M^2)]`$, set $M = 1 + \epsilon$: $M^2 - 1 \approx 2\epsilon$ and $`dV/V \approx \frac{2}{\gamma + 1}\,d\epsilon`$, so $`A/A^* \approx 1 + \frac{2}{\gamma + 1}\epsilon^2`$. Setting this equal to $1 + cx^2$ gives $`\epsilon = \pm x\sqrt{(\gamma + 1)c/2}`$. The slope is $\sqrt{1.2c}$ for air. The plus sign is the accelerating flow, and the minus sign a supersonic stream slowed to subsonic speed. In the nozzle of the figures $c = 1$ and the slope is $1.095$.

</details>

## References

- Anderson, J. D., *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003. Chapter 5 covers quasi-one-dimensional flow and nozzles.
- Ames Research Staff, *Equations, Tables, and Charts for Compressible Flow*, NACA Report 1135, 1953.
- Zucker, R. D., and Biblarz, O., *Fundamentals of Gas Dynamics*, 2nd ed., Wiley, 2002.
- Shapiro, A. H., *The Dynamics and Thermodynamics of Compressible Fluid Flow*, Vol. 1, Ronald Press, 1953.
