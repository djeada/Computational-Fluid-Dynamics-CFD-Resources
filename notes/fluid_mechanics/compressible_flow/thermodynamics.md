# Thermodynamics of Compressible Flow

Hold a hand out of the window of a moving car and the air that hits it is brought to rest. The air's kinetic energy cannot vanish, so it turns into heat. At $30\ \text{m/s}$ the air warms by less than half a degree and nobody notices. On an airliner at $250\ \text{m/s}$ the nose is $31\ \text{K}$ warmer than the surrounding air, and at three times the speed of sound the rise is hundreds of kelvin.

This is what separates compressible flow from the rest of fluid mechanics. Speed, temperature, pressure and density all change together, and a velocity can no longer be found without keeping an account of energy. The accounting needs only a few tools: a model of the gas, the first law for a moving stream, and entropy, which tells reversible changes from wasteful ones. This note builds them and arrives at the two quantities that the rest of the section relies on, the **total temperature** and the **total pressure**.

Numbers are for air with $\gamma = 1.4$ and $R = 287\ \text{J/(kg K)}$. All energies are per kilogram.

## The Gas

Air at ordinary pressures obeys the [ideal-gas law](../governing_equations/equation_of_state.md)

$$
p = \rho R T
$$

Its molecules are far enough apart that they hardly attract each other. The energy stored in the gas is then the energy of the individual molecules, and it depends on the temperature alone. Call it the **internal energy** $e$. A gas with these two properties is *thermally perfect*.

How much energy does it take to warm the gas by one kelvin? At constant volume the answer is $c_v = de/dT$. When gas flows, though, something else travels with it. To push a kilogram of gas, which occupies the volume $1/\rho$, into a region at pressure $p$ takes the work $p/\rho$. It is convenient to add this *flow work* to the internal energy once and for all:

$$
h = e + \frac{p}{\rho} = e + RT
$$

This is the **enthalpy**, and $c_p = dh/dT$ is the corresponding specific heat. Differentiating $h = e + RT$ gives $c_p - c_v = R$. With the ratio $\gamma = c_p/c_v$,

$$
c_v = \frac{R}{\gamma - 1} = 717.5\ \text{J/(kg K)},
\qquad c_p = \frac{\gamma R}{\gamma - 1} = 1004.5\ \text{J/(kg K)}
$$

If $c_v$ and $c_p$ do not change with temperature, the gas is also *calorically perfect*. Then simply $e = c_v T$ and $h = c_p T$. Every closed formula in this section rests on that assumption.

### Where 1.4 Comes From

In thermal equilibrium, each independent way in which a molecule can move holds on average the energy $\frac12 RT$ per kilogram of gas. With $f$ such degrees of freedom, $c_v = \frac{f}{2}R$ and

$$
\gamma = \frac{f + 2}{f}
$$

A single atom of helium or argon can only fly in three directions, so $f = 3$ and $\gamma = 5/3$. A nitrogen or oxygen molecule can also tumble about two axes. That makes $f = 5$ and $\gamma = 1.4$.

The two atoms of such a molecule can also vibrate against each other, but quantum mechanics hands out vibration only in lumps, too large for a collision at room temperature to provide. As the gas gets hotter, more collisions are violent enough, and $c_p$ rises.

![Specific heat of air rising with temperature and gamma falling below 1.4](../../../scripts/plots/gas_thermodynamics/specific_heats.png)

The blue curves treat each molecule as a quantum oscillator. Compared with the constant value, $c_p$ is 1% higher at $400\ \text{K}$, 5% at $600\ \text{K}$ and 13% at $1000\ \text{K}$, where $\gamma$ has dropped to $1.34$. So constant specific heats are excellent for wind tunnels and airliners, tolerable for a compressor, and poor for a combustion chamber. From about $2000\ \text{K}$ at atmospheric pressure, oxygen molecules begin to break apart as well, and nitrogen follows from about $4000\ \text{K}$. Behind the bow shock of a returning spacecraft the air is a reacting mixture, and none of the formulas below apply unchanged.

## Energy in a Moving Stream

For a fixed lump of gas the first law says that its energy changes by the heat it receives minus the work it does. For a small reversible expansion the work is the pressure times the change in volume, so with $v = 1/\rho$

```math
de = \delta q - p\, dv
```

A stream passing through a machine needs a slightly different form. Draw a boundary around the machine and follow one kilogram of gas from the inlet (1) to the outlet (2). It arrives carrying internal, kinetic and potential energy, and the gas behind it pushes it in with the work $p_1/\rho_1$. At the outlet it must in turn push the gas ahead. Together with the heat $q$ supplied and the shaft work $w_s$ taken out on the way,

$$
q - w_s = \left(h_2 + \frac{V_2^2}{2} + g z_2\right) -
\left(h_1 + \frac{V_1^2}{2} + g z_1\right)
$$

The two flow-work terms have disappeared into $h$, which is why enthalpy was worth defining. The height term is almost always negligible in a gas: climbing one metre costs $9.81\ \text{J/kg}$, warming by one kelvin $1004.5\ \text{J/kg}$.

Now take a duct with insulated walls and no machine in it. Then

$$
h + \frac{V^2}{2} = \text{constant}
$$

This holds **even if there is friction, and even across a shock wave**. Friction turns ordered motion into random motion, but both kinds of energy are already in the sum. A wall at rest does no work on the gas, so nothing leaves. What friction destroys is not energy but something else, and to measure it we need entropy.

## Entropy: What Was Wasted

Entropy is defined through heat exchanged reversibly, $ds = \delta q_\text{rev}/T$. The second law states that in any real process

$$
ds \ge \frac{\delta q}{T}
$$

With no heat exchange this reads $ds \ge 0$. In an insulated flow entropy can stay the same or rise, but never fall, which later rules out one half of the solutions for shock waves.

To compute it, put the reversible heat $`T\,ds`$ into the first law, and then use $h = e + pv$:

```math
T\, ds = de + p\, dv,
\qquad T\, ds = dh - v\, dp
```

These *Gibbs relations* were derived for a reversible path. But every symbol in them describes the state of the gas and not its history, so they hold between any two neighbouring states, however the gas got from one to the other. Insert $`dh = c_p\,dT`$ and $v = RT/p$ in the second one, divide by $T$ and integrate:

$$
s_2 - s_1 = c_p \ln \frac{T_2}{T_1} - R \ln \frac{p_2}{p_1}
$$

Heating raises the entropy, compression lowers it. The first Gibbs relation gives the same result in terms of density, $`s_2 - s_1 = c_v \ln(T_2/T_1) - R\ln(\rho_2/\rho_1)`$.

### No Heat, No Waste

A process that is adiabatic and reversible leaves the entropy unchanged. Setting $s_2 = s_1$ and using $R/c_p = (\gamma - 1)/\gamma$ gives the **isentropic relations**

$$
\frac{T_2}{T_1} = \left(\frac{p_2}{p_1}\right)^{(\gamma - 1)/\gamma},
\qquad \frac{p_2}{p_1} = \left(\frac{\rho_2}{\rho_1}\right)^{\gamma}
$$

They describe gas outside boundary layers and shock waves: the core of a nozzle, the flow around the front of a wing, an expansion fan. Inside a shock or close to a wall, viscosity and heat conduction are at work and the relations fail.

### Example: an Ideal and a Real Compressor

A compressor takes in air at $288.15\ \text{K}$ and $101.325\ \text{kPa}$ and delivers it at ten times the pressure. The speeds at both ends are small and the casing loses no heat. What is the least work it needs?

The least work belongs to the process that wastes nothing. With $(\gamma - 1)/\gamma = 0.2857$,

$$
T_{2s} = 288.15 \times 10^{0.2857} = 556.3\ \text{K},
\qquad - w_s = c_p(T_{2s} - T_1) = 1004.5 \times 268.2 = 269.4\ \text{kJ/kg}
$$

Suppose the thermometer at the real machine's outlet shows $600\ \text{K}$. The work was then $1004.5 \times 311.85 = 313.3\ \text{kJ/kg}$, and the *isentropic efficiency* is $268.2/311.85 = 0.860$. The entropy rise is

$$
s_2 - s_1 = 1004.5 \ln \frac{600}{288.15} - 287 \ln 10 = 736.8 -
660.8 = 75.9\ \text{J/(kg K)}
$$

It is positive, as it must be.

![Ideal and real compression between two lines of constant pressure on a temperature-entropy diagram](../../../scripts/plots/gas_thermodynamics/compressor_ts.png)

On this diagram an ideal machine goes straight up. A real one drifts to the right and meets the upper pressure line at a higher point, and since enthalpy is $c_p T$, the extra height is the extra work, $43.9\ \text{kJ/kg}$. How good is the constant $c_p$ here? With the vibrating molecules of the previous section, the ideal outlet temperature is $551.6\ \text{K}$ instead of $556.3\ \text{K}$, and the real work $319\ \text{kJ/kg}$ instead of $313$. For a first design the simple model is good enough.

## Total Temperature and Total Pressure

Pick a point in a stream and imagine bringing the gas there to rest without adding heat or work. Its temperature rises to the **total** (or *stagnation*) **temperature** $T_0$. From the energy equation,

$$
c_p T_0 = c_p T + \frac{V^2}{2}
\qquad \text{so}
\qquad T_0 = T + \frac{V^2}{2 c_p}
$$

The gas need not actually stop. $T_0$ is a property of the moving gas, a measure of its total energy. To express it in the natural unit of speed, use $c_p = \gamma R/(\gamma - 1)$ and the speed of sound $a = \sqrt{\gamma R T}$, derived in the [next note](speed_of_sound.md). With the Mach number $M = V/a$,

$$
\frac{T_0}{T} = 1 + \frac{\gamma - 1}{2} M^2
$$

![Share of thermal and kinetic energy in the total enthalpy against Mach number](../../../scripts/plots/gas_thermodynamics/energy_split.png)

The figure shows the same formula as a budget. At $M = 0.3$ the kinetic share is under 2%. At $M = 1$ it is a sixth, and at $M = 2.24$ the two shares are equal. Since a stream cannot spend more than it has, there is a top speed, $V_\text{max} = \sqrt{2 c_p T_0}$, reached when all the heat has been used up. From a tank at $300\ \text{K}$ air can never flow faster than $776\ \text{m/s}$, whatever the pressure. Rockets burn their propellant hot for this reason.

The **total pressure** $p_0$ needs one more condition: the imagined stop must be isentropic. Then

$$
\frac{p_0}{p} = \left(1 + \frac{\gamma - 1}{2} M^2\right)^{\gamma/(\gamma - 1)},
\qquad \frac{\rho_0}{\rho} = \left(1 + \frac{\gamma - 1}{2} M^2\right)^{1/(\gamma - 1)}
$$

For slow flow this must reduce to [Bernoulli's equation](../inviscid_flow/bernoulli.md), and it does. Expanding for small $M$ and using $\frac{\gamma}{2} p M^2 = \frac12\rho V^2$,

$$
p_0 = p + \frac12\rho V^2 \left(1 + \frac{M^2}{4} + \cdots\right)
$$

### Example: Air Meeting an Airliner

Air at $250\ \text{K}$ and $50\ \text{kPa}$ meets an aircraft flying at $250\ \text{m/s}$. The speed of sound is $\sqrt{1.4 \times 287 \times 250} = 316.9\ \text{m/s}$, so $M = 0.789$. At the nose,

$$
T_0 = 250 + \frac{250^2}{2 \times 1004.5} = 281.1\ \text{K},
\qquad p_0 = 50 \left(\frac{281.1}{250}\right)^{3.5} = 75.4\ \text{kPa}
$$

Bernoulli's equation with the density of the free stream, $0.697\ \text{kg/m}^3$, would give $50 + 21.8 = 71.8\ \text{kPa}$. That is $3.6\ \text{kPa}$ too low, or a seventh of the pressure rise that an airspeed indicator works with.

### Total Pressure Keeps the Score

A state and its total state have the same entropy by construction. The entropy formula can therefore be used with total quantities, and in an insulated flow without shaft work $T_{02} = T_{01}$. Only the pressure term is left:

$$
s_2 - s_1 = -R \ln \frac{p_{02}}{p_{01}}
$$

This is the most useful line in the note. In such a flow **a fall in total pressure is a rise in entropy**, and total pressure can be measured with a tube. Friction and shocks leave $T_0$ alone and lower $p_0$. A loss of 10% corresponds to $30.2\ \text{J/(kg K)}$.

| Process | $T_0$ | $p_0$ |
| --- | --- | --- |
| Ideal nozzle, expansion fan | same | same |
| Insulated duct with friction, shock wave | same | falls |
| Heating a stream | rises by $q/c_p$ | falls |
| Compressor | rises | rises |
| Turbine | falls | falls |

That heating lowers the total pressure even without friction is not obvious. It is derived in [Fanno and Rayleigh Flow](rayleigh_fanno.md).

## Related Scripts

- [Thermodynamics of a Flowing Gas](../../../scripts/plots/gas_thermodynamics/): computes the specific heats of air from vibrating molecules, the energy split of a fast stream and the compressor of this note.
- [probability_distribution_function_of_nitrogen_molecules](../../../scripts/plots/probability_distribution_function_of_nitrogen_molecules/): plots the Maxwell–Boltzmann speed distribution of $\mathrm{N_2}$ at several temperatures. It shows temperature as a measure of random molecular kinetic energy, which is the physical content of $e = c_v T$.
- [Sound Waves and the Mach Number](../../../scripts/plots/sound_and_mach_number/): Draws the wavefronts of a source moving at different Mach numbers, the geometry of a sonic boom, and the errors made by treating air as incompressible.

## Exercises

**Exercise 1.** Helium has $R = 2077\ \text{J/(kg K)}$ and $\gamma = 5/3$. Compute $c_v$ and $c_p$. What is the highest speed helium can reach when it flows out of a tank at $300\ \text{K}$, and why is it so much higher than for air?

<details>
<summary>Answer</summary>

$c_v = 2077/(2/3) = 3115.5\ \text{J/(kg K)}$ and $c_p = c_v + R = 5192.5\ \text{J/(kg K)}$. The top speed is $`V_\text{max} = \sqrt{2 \times 5192.5 \times 300} = 1765\ \text{m/s}`$, against $776\ \text{m/s}$ for air. At a given temperature a helium atom and an air molecule carry energies of similar size. Helium atoms are seven times lighter, so a kilogram holds seven times as many of them and much more energy.

</details>

**Exercise 2.** Air is heated from $300$ to $900\ \text{K}$, once at constant pressure and once at constant volume. Find the entropy change in both cases, taking $c_p$ as constant. Where does the difference come from?

<details>
<summary>Answer</summary>

At constant pressure $\Delta s = 1004.5 \ln 3 = 1103.6\ \text{J/(kg K)}$. At constant volume $\Delta s = 717.5 \ln 3 = 788.3\ \text{J/(kg K)}$. The difference, $315.3\ \text{J/(kg K)} = R\ln 3$, comes from the gas expanding to three times its volume in the first case.

</details>

**Exercise 3.** Combustion gas (treat it as air) enters a turbine at $T_{01} = 1400\ \text{K}$ and leaves at one eighth of the total pressure and $T_{02} = 850\ \text{K}$. Find the work delivered, the isentropic efficiency, and the entropy produced. Would you trust the numbers?

<details>
<summary>Answer</summary>

The ideal exit temperature is $1400 \times 8^{-0.2857} = 772.9\ \text{K}$. The work is $1004.5 \times 550 = 552.5\ \text{kJ/kg}$ and the efficiency $550/627.1 = 0.877$. The entropy rise is $1004.5\ln(850/1400) + 287\ln 8 = -501.2 + 596.8 = 95.6\ \text{J/(kg K)}$.

Not beyond one digit or so: at these temperatures $c_p$ is about 10 to 20% higher than the value used, which changes the work by the same percentage.

</details>

**Exercise 4.** Dry air rises along a mountain without exchanging heat. By how much does it cool per kilometre? Neglect the kinetic energy and use the steady-flow energy equation.

<details>
<summary>Answer</summary>

With $q = w_s = 0$, $c_p T + gz$ is constant, so $`dT/dz = -g/c_p = -9.81/1004.5 = -9.77\times10^{-3}\ \text{K/m}`$: just under ten kelvin per kilometre. This is the dry adiabatic lapse rate of meteorology.

</details>

## References

- Anderson, J. D., *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003. Chapter 1 reviews thermodynamics for gas dynamics.
- Liepmann, H. W., and Roshko, A., *Elements of Gasdynamics*, Wiley, 1957 (reprinted by Dover).
- Zucker, R. D., and Biblarz, O., *Fundamentals of Gas Dynamics*, 2nd ed., Wiley, 2002.
