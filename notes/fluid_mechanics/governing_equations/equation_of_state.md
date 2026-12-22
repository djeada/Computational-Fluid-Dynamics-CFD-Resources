# Equation of State

Conservation of mass, momentum and energy give five equations for a flowing fluid. Count the unknowns and there are more: three velocity components, pressure, density, temperature and internal energy. What is missing is not another law of motion. It is information about the substance itself: how much does it push back when it is squeezed or heated?

An **equation of state** supplies this. It is a relation between pressure $p$, density $\rho$ and temperature $T$, together with one for the internal energy $e$. It is where air, water and carbon dioxide differ from one another. This note starts with the ideal gas, asks what it leaves out, and shows with numbers when that matters.

## The Ideal Gas

Picture a gas as molecules that fly about freely and rarely meet. They press on a wall because they bounce off it. Twice as many molecules in the same volume hit it twice as often. If the absolute temperature doubles, the average kinetic energy doubles, and so does the momentum delivered per second, since molecules arrive both faster and harder. So the pressure is proportional to density and to temperature:

$$
p = \rho R T,
\qquad R = \frac{R_u}{M}
$$

Here $R_u = 8.3145\ \text{J/(mol K)}$ is the same for all gases, and dividing by the molar mass $M$ gives the **specific gas constant** $R$.

| Gas | $M$ \[g/mol\] | $R$ \[J/(kg K)\] | $\gamma$ | $\rho$ at $15\ ^\circ\text{C}$, $101.325\ \text{kPa}$ |
| --- | --: | --: | --: | --: |
| air | $28.97$ | $287$ | $1.40$ | $1.225\ \text{kg/m}^3$ |
| helium | $4.00$ | $2077$ | $1.67$ | $0.169\ \text{kg/m}^3$ |

Pressure and temperature must be absolute. A tyre "at 2.2 bar" on the gauge holds air at $3.2$ bar.

**Example.** How much does a balloon of $1000\ \text{m}^3$ lift? Filled with helium at $15\ ^\circ\text{C}$ it displaces $1225\ \text{kg}$ of air and contains $169\ \text{kg}$ of helium, which leaves $1056\ \text{kg}$. If it is filled with air heated to $100\ ^\circ\text{C}$ instead, the density inside is $101325/(287 \times 373.15) = 0.946\ \text{kg/m}^3$ and the lift is only $279\ \text{kg}$. This is why hot-air balloons are so large.

### Energy of an Ideal Gas

Molecules that do not attract each other do not care how far apart they are. So the internal energy depends on temperature alone, and with constant specific heats

$$
e = c_vT,
\qquad h = e + \frac{p}{\rho} = c_vT + RT = c_pT,
\qquad c_p - c_v = R
$$

At constant pressure the gas does work as it expands, so warming it takes more heat, by exactly $R$ per kilogram and kelvin. The ratio $\gamma = c_p/c_v$ is $5/3$ for single atoms and $7/5$ for two-atom molecules at ordinary temperatures, because these can also rotate and store energy that way. In terms of $\gamma$, $c_p = \gamma R/(\gamma - 1)$, which is $1005\ \text{J/(kg K)}$ for air.

Combining both relations gives the form that a compressible flow solver evaluates in every cell and every step. It carries $\rho$, $\rho\mathbf{v}$ and $\rho E$, and gets the pressure from

```math
p = (\gamma - 1)\,\rho\left(E - \tfrac12V^2\right)
```

### Compression Without Heat

Compress a gas fast enough that no heat escapes, but smoothly enough that no energy is dissipated. The first law says $`c_v\,dT = -p\,d(1/\rho) = RT\,d\rho/\rho`$. Dividing by $c_vT$ and using $R/c_v = \gamma - 1$ gives $`dT/T = (\gamma - 1)\,d\rho/\rho`$, hence the **isentropic relations**

$$
\frac{T_2}{T_1} = \left(\frac{\rho_2}{\rho_1}\right)^{\gamma-1},
\qquad \frac{p_2}{p_1} = \left(\frac{\rho_2}{\rho_1}\right)^{\gamma},
\qquad \frac{T_2}{T_1} = \left(\frac{p_2}{p_1}\right)^{(\gamma-1)/\gamma}
$$

A compressor with a pressure ratio of $8$ takes air from $300\ \text{K}$ to at least $300 \times 8^{0.2857} = 543\ \text{K}$. The density rises from $1.161$ to $5.13\ \text{kg/m}^3$, a factor of $4.4$ rather than $8$, because the gas got hot.

Sound is a small compression of this kind. Its speed is $c = \sqrt{(\partial p/\partial\rho)_s}$, with the subscript for constant entropy, and the relation $p \propto \rho^\gamma$ gives

$$
c = \sqrt{\frac{\gamma p}{\rho}} = \sqrt{\gamma RT}
$$

which is $340\ \text{m/s}$ in air at $15\ ^\circ\text{C}$. It depends on temperature only. The [speed of sound](../compressible_flow/speed_of_sound.md) has a note of its own.

### The Atmosphere

The ideal gas law together with [hydrostatic balance](../fluid_statics/hydrostatics.md), $dp/dz = -\rho g$, is enough to build a model of the atmosphere. In its lowest $11\ \text{km}$ the standard atmosphere has $T = T_0 - \Lambda z$ with $T_0 = 288.15\ \text{K}$ and $\Lambda = 0.0065\ \text{K/m}$. Insert $\rho = p/(RT)$, separate, and integrate:

```math
\frac{dp}{p} = -\frac{g\,dz}{R(T_0 - \Lambda z)}
\qquad\Longrightarrow
\qquad p = p_0\left(1 - \frac{\Lambda z}{T_0}\right)^{g/(R\Lambda)}
```

The exponent is $9.81/(287 \times 0.0065) = 5.26$.

![Temperature, density and pressure as fractions of their sea-level values up to eleven kilometres](../../../scripts/algorithms/real_gas_equation_of_state/state_atmosphere.png)

At $5\ \text{km}$ the pressure is $54.0\ \text{kPa}$, about half that at the ground. At $11\ \text{km}$ the density is $0.364\ \text{kg/m}^3$, or $`30\%`$. An airliner flies there because drag is proportional to density. To carry its weight in such thin air it has to fly fast.

## What the Ideal Gas Leaves Out

Real molecules occupy space, and they attract each other when they are close. In 1873 van der Waals added one correction for each. Let $v$ be the volume of one mole. If the molecules themselves take up a volume $b$, only $v - b$ is left to move in. And a molecule about to hit the wall is pulled back by those behind it. The number doing the pulling and the number arriving are both proportional to the density, so the pressure drops by $a/v^2$:

$$
p = \frac{R_uT}{v - b} - \frac{a}{v^2}
$$

For carbon dioxide $a = 0.366\ \text{Pa m}^6/\text{mol}^2$ and $b = 4.29\times10^{-5}\ \text{m}^3/\text{mol}$.

**Example.** One mole of carbon dioxide at $300\ \text{K}$ in half a litre, $v = 5.0\times10^{-4}\ \text{m}^3$, has a density of $88\ \text{kg/m}^3$. The ideal gas law gives $8.3145 \times 300/(5\times10^{-4}) = 4.99\ \text{MPa}$. Van der Waals gives

$$
p = \frac{2494.3}{4.571\times10^{-4}} -
\frac{0.3657}{2.5\times10^{-7}} = 5.46\ \text{MPa} - 1.46\ \text{MPa} = 3.99\ \text{MPa}
$$

The crowding raises the pressure by nine percent and the attraction lowers it by three times as much. The ideal gas law is wrong by $`25\%`$, and in the direction that matters for someone sizing a gas cylinder: at a given pressure, the bottle holds more.

![Van der Waals isotherms of carbon dioxide with the region where liquid and vapour coexist](../../../scripts/algorithms/real_gas_equation_of_state/state_isotherms.png)

The simple formula contains a surprise. At $340\ \text{K}$ the curve falls smoothly, below the dashed ideal one. At $280\ \text{K}$ it has a wiggle, dotted here, in which the pressure would *rise* as the volume grows. No substance can be stable like that. It separates instead into two phases, liquid on the left and vapour on the right, and the pressure stays constant while one turns into the other. Maxwell found the height of this plateau from the condition that the two areas between it and the wiggle are equal. The curve at $304\ \text{K}$ divides the two cases. Its flat point is the **critical point**, and above that temperature there is no longer any boundary between liquid and gas.

The picture is right in kind, not in detail. The plateau at $280\ \text{K}$ comes out at $5.3\ \text{MPa}$, while the measured vapour pressure is $4.2\ \text{MPa}$.

### How Far from Ideal?

The **compressibility factor** $Z = p/(\rho RT)$ measures the deviation in one number: $Z = 1$ is ideal, $Z < 1$ means that attraction wins and the gas is denser than expected, $Z > 1$ that the size of the molecules wins. Engineers compute it from refinements of van der Waals. The best known is the Peng–Robinson equation,

```math
p = \frac{R_uT}{v - b} - \frac{a\,\alpha(T)}{v(v + b) + b(v - b)}
```

in which $a$, $b$ and the function $\alpha(T)$ follow from the critical point and one more number for the shape of the molecule. An older relative, Redlich–Kwong, has $`a/[\sqrt{T}\,v(v + b)]`$ as its second term.

![Compressibility factor of nitrogen, methane and carbon dioxide at 320 K](../../../scripts/algorithms/real_gas_equation_of_state/state_compressibility.png)

All curves start at $1$: every gas is ideal when it is dilute. At $5\ \text{MPa}$ nitrogen, and therefore air, is still within one percent of ideal. Methane is off by $`8\%`$, which matters to anyone selling natural gas by volume. Carbon dioxide is off by $`25\%`$, and at $10\ \text{MPa}$ by more than $`60\%`$. The difference lies in the critical temperature: $126\ \text{K}$ for nitrogen, $191\ \text{K}$ for methane, $304\ \text{K}$ for carbon dioxide. What counts is the *reduced* state $T/T_c$ and $p/p_c$. Gases at equal reduced states have nearly equal $Z$, a rule known as the **principle of corresponding states**.

At low density $Z$ can be expanded as $1 + B(T)\rho + \dots$, the virial series. Van der Waals gives $B \propto b - a/(R_uT)$. This changes sign at the *Boyle temperature*, above which even moderate compression makes $Z > 1$.

## Which One to Use

| Situation | Suitable model |
| --- | --- |
| air below about $5\ \text{MPa}$, $250$ to $600\ \text{K}$ | ideal gas, constant $c_p$ |
| air from about $600$ to $2000\ \text{K}$ | ideal gas, $c_p(T)$ from polynomials |
| air above about $2500\ \text{K}$ (hypersonic flight) | reacting mixture: oxygen dissociates |
| natural gas, refrigerants, supercritical fluids | Peng–Robinson, or tabulated data |
| steam, and anything that changes phase | tables or reference equations (CoolProp, REFPROP) |
| liquid water in most flows | $\rho$ constant |
| water hammer, underwater sound | $p - p_0 = c^2(\rho - \rho_0)$ with $c \approx 1480\ \text{m/s}$ |

At high temperature the ideal law $p = \rho RT$ still holds well. What fails is the constant specific heat, because the molecules begin to vibrate and later to break apart. These are two separate assumptions, and it helps to keep them apart.

Water is at the other extreme. To raise its density by one percent takes $c^2\Delta\rho = 1480^2 \times 10 = 22\ \text{MPa}$, more than two hundred atmospheres. When a liquid's density is constant, the pressure no longer has anything to do with an equation of state. It becomes whatever is needed to keep the flow divergence-free, as described under [continuity](./continuity.md). A solver built for compressible gases therefore struggles at very low Mach numbers, where tiny density differences must carry the entire pressure field.

In a boiling flow, the mixture of liquid and vapour at the same pressure has a density that depends on the **quality** $x$, the fraction of the *mass* that is vapour. Volumes add, not densities:

$$
\frac{1}{\rho} = \frac{x}{\rho_g} + \frac{1 - x}{\rho_l}
$$

How the boiling pressure changes with temperature follows from the **Clausius–Clapeyron equation**, with $L$ the latent heat and $v_g$, $v_l$ the volumes per unit mass:

$$
\frac{dp_{sat}}{dT} = \frac{L}{T(v_g - v_l)}
$$

## Related Scripts

- [Ideal and Real Gases](../../../scripts/algorithms/real_gas_equation_of_state/): Compares the ideal gas law with the van der Waals and Peng–Robinson equations and computes the density of the standard atmosphere.

## Exercises

**Exercise 1.** A diving cylinder of 12 litres is filled to 200 bar (absolute) with air at 293 K. How much air does it hold if air is ideal? How much is that at 1 bar? In fact $Z \approx 1.04$ for this state. In which direction does the answer change?

<details>
<summary>Answer</summary>

$m = pV/(RT) = 2\times10^7 \times 0.012/(287 \times 293) = 2.85$ kg, or 2400 litres at 1 bar and the same temperature. With $Z = 1.03$ the true mass is $2.85/1.03 = 2.77$ kg, 3% less. At this pressure the molecules' own volume begins to win.

</details>

**Exercise 2.** The city of Denver lies at 1600 m. Using the standard atmosphere, find the air density there and compare the drag of a baseball at the same speed with that at sea level.

<details>
<summary>Answer</summary>

$T = 288.15 - 10.4 = 277.75$ K, $p = 101325 \times (277.75/288.15)^{5.26} = 83.5$ kPa and $\rho = 83500/(287 \times 277.75) = 1.048$ kg/m³. That is 86% of 1.225, so the drag is about 14% lower and well-hit balls fly farther.

</details>

**Exercise 3.** A water–steam mixture at 100 °C has quality $x = 0.1$. With $v_l = 0.001043$ and $v_g = 1.672$ m³/kg, find its density. What volume fraction is steam? What would averaging the densities by mass have given?

<details>
<summary>Answer</summary>

$v = 0.1 \times 1.672 + 0.9 \times 0.001043 = 0.1681$ m³/kg, so $\rho = 5.95$ kg/m³. The steam fills $`0.1672/0.1681 = 99.4\%`$ of the volume. Averaging densities gives $0.1 \times 0.598 + 0.9 \times 958.8 = 863$ kg/m³, wrong by a factor of 145.

</details>

**Exercise 4.** Show from the van der Waals equation that $B \propto b - a/(R_uT)$ and find the Boyle temperature of carbon dioxide in terms of its critical temperature $T_c = 8a/(27R_ub)$.

<details>
<summary>Answer</summary>

Multiply by $v/(R_uT)$: $Z = \frac{1}{1 - b/v} - \frac{a}{R_uTv} \approx 1 + \frac{1}{v}\left(b - \frac{a}{R_uT}\right)$ for large $v$. The bracket vanishes at $`T_B = a/(R_ub) = \frac{27}{8}T_c = 3.375\,T_c`$, which is 1026 K for carbon dioxide. Real gases have $T_B$ nearer $`2.5\,T_c`$, one more sign that van der Waals gets the trend but not the numbers.

</details>

## References

- H. B. Callen, *Thermodynamics and an Introduction to Thermostatistics*, 2nd ed., Wiley, 1985.
- B. E. Poling, J. M. Prausnitz, J. P. O'Connell, *The Properties of Gases and Liquids*, 5th ed., McGraw-Hill, 2001.
- D.-Y. Peng, D. B. Robinson, "A new two-constant equation of state", *Industrial & Engineering Chemistry Fundamentals* 15(1), 59–64, 1976.
- J. D. Anderson, *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003.
