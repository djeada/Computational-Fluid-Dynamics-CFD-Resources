# Wind Loading on Structures

On the top floor of a tower in a storm, the lamps swing. The building leans away from the wind by a hand's breadth, and around this position it sways, once every five seconds, now more and now less. The wind outside blows with an average of $35\ \text{m/s}$. The largest sway of the night will be nearly three times what this average would cause.

This note follows the storm from the ground it blows over to the sway at the top. The tower we use is square, $180\ \text{m}$ high and $30\ \text{m}$ wide, with a first natural frequency of $0.2\ \text{Hz}$ and a damping ratio of $`1.5\%`$. On the way we stop at a low hall, where the wind is dangerous in a different manner. Building codes contain the same steps, condensed into tables and factors. They, and not this note, are the basis of a real design.

## The Wind Near the Ground

The ground slows the air. In a storm the lowest few hundred metres of the atmosphere are a turbulent [boundary layer](../../fluid_mechanics/viscous_flow/boundary_layers.md), and in its lower part the mean speed grows with the logarithm of the height:

$$
U(z) = \frac{u_*}{\kappa}\ln \frac{z}{z_0}
$$

Here $\kappa = 0.41$, and $u_*$ is the friction velocity, which measures the drag of the ground on the wind. The length $z_0$ describes the terrain. It is the roughness length, much smaller than the obstacles themselves: 0.2 mm for the open sea, 3 cm for grassland, 30 cm for suburbs, a metre or more for a city.

Our tower stands in a suburb. If the wind at its top is $35\ \text{m/s}$, then

$$
u_* = \frac{0.41 \times 35}{\ln(180/0.3)} = 2.24\ \text{m/s},
\qquad U(10\ \text{m}) = \frac{2.24}{0.41}\ln \frac{10}{0.3} = 19.2\ \text{m/s}
$$

Engineers often use a power law instead, $U = U_{\text{ref}}(z/z_{\text{ref}})^\alpha$. It is a fit, without theory behind it. Setting the slopes of the two laws equal at a height $z_m$ gives $\alpha = 1/\ln(z_m/z_0)$, so $\alpha$ grows with the roughness: about 0.08 over the sea, 0.14 over grassland, 0.20 in suburbs and 0.27 in a city, fitted from 10 to 200 m.

![Mean wind speed, mean velocity pressure and peak velocity pressure against height over sea, open country, suburbs and city](../../../scripts/plots/fluid_loading_wind_profile/fluid_loading_wind_profile.png)

For the figure the same storm blows over four terrains, with equal wind at 300 m. (That is a simplification; strictly it is the wind above the whole boundary layer that would be the same.) At 10 m it is $30\ \text{m/s}$ over the sea and $16\ \text{m/s}$ in the city. The dashed lines are the power laws, and they fit well where they were fitted.

What presses on a wall is the velocity pressure $q = \frac12\rho U^2$, in the middle panel. With $\rho = 1.225\ \text{kg/m}^3$ it is $0.38\ \text{kPa}$ at $25\ \text{m/s}$ and $1.53\ \text{kPa}$ at $50\ \text{m/s}$. A person standing on a square metre weighs about half of the latter.

Is a city then a sheltered place to build? Less than it seems. The obstacles that slow the wind also stir it.

## Gusts

At any point the speed fluctuates about its mean with a standard deviation $\sigma_u$, which is about $2.5u_*$. Divided by the mean this is the **turbulence intensity**

$$
I_u = \frac{\sigma_u}{U} \approx \frac{1}{\ln(z/z_0)}
$$

At 10 m it is 0.09 over the sea, 0.17 over grassland and 0.43 in the city. A gust of a few seconds reaches three to three and a half standard deviations above the mean, and since the pressure goes with the square of the speed, its peak is, to first order,

```math
\hat{q} = q\,(1 + 2g_uI_u),
\qquad g_u \approx 3.5
```

The right panel shows the result. The curves of the four terrains have moved together. Close to the ground the sea still has the strongest gusts, but above 50 m the order is reversed. The mean force on a building face of 100 m by 30 m differs by 70% between sea and city; with the peak pressures the difference is about 5%.

A wind speed without its averaging time is therefore not a complete statement. Over grassland the gust of three seconds is about one and a half times the mean of ten minutes. The American standard ASCE 7 is based on 3-second gusts, the European EN 1991-1-4 on 10-minute means. The same storm has different numbers in the two.

## The Pressure on Walls and Roofs

The pressure on a surface is $`p = C_p\,q`$. The coefficient depends on the shape of the building, on the direction of the wind and on the place. These are typical mean values for box-shaped buildings.

| Surface | $C_p$ |
| --- | --- |
| windward wall | $+0.7$ to $+0.8$ |
| leeward wall | $-0.3$ to $-0.5$ |
| side walls | $-0.6$ to $-0.7$ |
| flat roof, middle | $-0.4$ to $-0.7$ |
| flat roof, windward edge and corners | $-1.0$ to $-2.0$, locally more |

Only one of the surfaces is pushed. The others are pulled outward, because the flow separates at the sharp edges and leaves them in a region of low pressure. It is worst at the edge of the roof, right under the point where the flow separates. That is where storms begin to peel roofs off.

The pressure inside counts as well. Through gaps and open doors the inside takes on some average of the pressures outside. If the large door is on the windward side, the wind blows the hall up like a balloon; if it is on the leeward side, it sucks it empty. The panels between feel the difference:

```math
p_{\text{net}} = (C_{p,\text{ext}} - C_{p,\text{int}})\, q
```

![Net pressures on walls and roof of a hall, for pressure inside and for suction inside](../../../scripts/plots/fluid_loading_wind_profile/hall_pressures.png)

The hall in the figure stands in a wind with $q = 1.5\ \text{kPa}$. With $C_{p,\text{int}} = +0.3$ the edge of the roof is lifted with $(-2.0 - 0.3) \times 1.5 = -3.45\ \text{kPa}$. That is 350 kg on every square metre, several times what a light steel roof weighs. The windward wall gets only $0.75\ \text{kPa}$. With suction inside the wall gets $1.65\ \text{kPa}$, more than twice as much, and the roof is better off. **No single case is the worst for all parts of the building**, so each part has to be checked for both.

## The Mean Force on the Tower

Adding front and back, a square tower has a drag coefficient of about $C_D = 1.3$ on its face. (Per metre of an infinitely long square bar it would be about 2. Air that escapes over the top and the shear of the wind reduce it.) The force and the moment at the base are

```math
F = \int_0^H C_DB\, q(z)\, dz = 3.88\ \text{MN},
\qquad M = \int_0^H C_DB\, q(z)\, z\, dz = 406\ \text{MN m}
```

As a check, at the top $q = \frac12 \times 1.225 \times 35^2 = 750\ \text{Pa}$, and $750 \times 1.3 \times 30 \times 180 = 5.3\ \text{MN}$ would be the force if this pressure acted all the way down. The average is 74% of it, and the resultant acts at $406/3.88 = 105\ \text{m}$, a little above the middle.

How far does the top move? Let the first mode be a straight line from the base. A building weighs about $200\ \text{kg}$ per cubic metre of its volume, so the tower has $180\ \text{t}$ per metre of height. The mean load bends it by $132\ \text{mm}$ at the top.

## The Sway

Now the wind gusts. Write the speed as $U + u'$. For small $u'$ the force fluctuates by the fraction $2u'/U$ of the mean. If the tower had no inertia and all of its face felt the same gust, its sway would fluctuate by $2I_u$ with $I_u = 1/\ln 600 = 0.156$, that is by 31% in the standard deviation.

Two things change this. **First, gusts have a size.** A gust that lasts a second is some tens of metres long. It hits one part of the face while another part has a lull. The faster the fluctuation, the less of it arrives as a total force. This reduction is called the aerodynamic admittance $\chi^2(f)$. An empirical formula by Vickery, for a face of area $A$, is

$$
\chi^2(f) = \left[1 + \left(\frac{2f\sqrt{A}}{U}\right)^{4/3}\right]^{-2}
$$

**Second, the tower has a natural frequency**, and the wind contains some energy at every frequency. The amount is described by the spectrum $S_u(f)$. A common form is due to von Kármán, with a length $L_u$ of about 150 m for the size of the main gusts:

```math
\frac{f\,S_u(f)}{\sigma_u^2} = \frac{4n}{(1 + 70.8\,n^2)^{5/6}},
\qquad n = \frac{fL_u}{U}
```

![Spectra of the gusts, of the force and of the sway, and a synthetic ten-minute record of the sway with and without inertia](../../../scripts/plots/fluid_loading_wind_profile/gust_response.png)

In the left panel, the step from the gray to the blue curve is the first effect, and the step from blue to orange the second. The main gusts come once or twice a minute, much too slowly to excite the tower. At 0.2 Hz not much is left of the force. But the tower amplifies this remainder by $1/(2\zeta) = 33$, and the narrow peak at $0.2\ \text{Hz}$ contains more of the motion than everything else together.

Davenport cast this into a formula in 1961. The variance of the sway is the sum of a background part $B_g$, the area under the blue curve, and a resonant part $R$, the area of the peak. The area under the squared resonance curve of a lightly damped mode is $\pi f_1/(4\zeta)$, and the load hardly changes across the narrow peak, so

```math
R = \frac{\pi}{4\zeta}\,\chi^2(f_1)\, \frac{f_1S_u(f_1)}{\sigma_u^2}
```

The largest value in the time $T$ lies $g$ standard deviations above the mean, with $g \approx \sqrt{2\ln f_1T} + 0.577/\sqrt{2\ln f_1T}$. Peak over mean is the **gust factor**

$$
G = 1 + 2gI_u \sqrt{B_g + R}
$$

For our tower $n = 0.2 \times 150/35 = 0.857$. The spectrum gives $f_1S_u/\sigma_u^2 = 0.125$ and the admittance $\chi^2 = 0.311$, so

$$
R = \frac{\pi}{4 \times 0.015} \times 0.311 \times 0.125 = 2.04,
\qquad B_g = 0.68
$$

In ten minutes the tower sways 120 times, which makes $g = 3.28$. Finally

$$
G = 1 + 2 \times 3.28 \times 0.156 \sqrt{0.68 + 2.04} = 2.69
$$

The design moment at the base is $2.69 \times 406 = 1093\ \text{MN m}$, and the top moves by up to $356\ \text{mm}$.

Can we believe a formula with so many steps? The right panel tests it. The script makes a synthetic wind with this spectrum and lets the mode respond. The blue line is the sway of a tower without inertia. It never reaches 1.8 times the mean. The orange line is the real one. Its peak of 2.64 comes close to the predicted 2.69 (dashed). One record proves little; over 60 such records the peaks average 2.57 and scatter by 0.23.

What if one gets it wrong? Without the admittance the factor would be 3.8, which wastes material. With half the damping it would be 3.2. Damping is the number that is known least before a tower is built, and the resonant part is inversely proportional to it.

### Comfort

People do not feel the lean, but they feel the acceleration. The resonant part alone gives a standard deviation of $`2I_u\sqrt{R}\,(2\pi f_1)^2`$ times the mean sway, $0.093\ \text{m/s}^2$, and a peak of $0.31\ \text{m/s}^2$, about 3% of $g$. Criteria for occupied buildings are usually of the order of one to a few percent of $g$, in winds that come every year to every ten years. Many tall towers are safe long before they are comfortable, and it is for comfort that they get a [tuned mass damper](../dynamics/vibrations.md).

## Sideways

Wind also moves a tower across its direction. Vortices leave the two sides alternately with the frequency $`f_s = St\,U/D`$, where $St$ is about 0.12 for a square and 0.2 for a circle. It meets the natural frequency at the critical speed

$$
U_{cr} = \frac{f_1D}{St} = \frac{0.2 \times 30}{0.12} = 50\ \text{m/s}
$$

At $35\ \text{m/s}$ there is a margin, but not a large one. If the design storm brought $50\ \text{m/s}$ to the top, the tower would need a wind-tunnel test. Tall buildings are given rounded or stepped corners, tapered, or pierced by openings, so that the vortices do not form in step along the height. For slender round chimneys the critical speed is often an everyday wind, and a [separate note](./flow_induced_vibrations.md) goes through that check, and through galloping, which a square section can also suffer.

## Loads from CFD

Three points decide whether a computed wind load can be used. The inflow must have the mean profile *and* the turbulence of the site, and must still have them when it arrives at the building; many simulations lose the gusts on the way through the empty domain. Steady RANS predicts the push on the windward wall fairly well, but not the suction where the flow separates, and it says nothing about peaks. For those one needs a simulation that resolves the large eddies ([turbulence modelling](../../numerical/cfd/turbulence_modeling.md)). And a peak is a statistical quantity. From the 60 records above one can see that a single ten-minute record misses the expected peak by some 10%, even if the flow is computed perfectly.

The formulas of this note have limits of their own. They assume a storm with neutral layering and steady mean wind over uniform terrain. They do not cover thunderstorm downbursts, whose wind is strongest near the ground, nor hills, nor a tower standing behind another. The gust factor treats gusts as small compared with the mean, which is doubtful near the ground in a city.

## Related Scripts

- [Wind Profiles and Velocity Pressure over Four Terrains](../../../scripts/plots/fluid_loading_wind_profile/): plots log-law mean wind profiles over open sea, open country, suburbs and a city centre, the power-law exponent that best fits each profile, and the resulting mean and peak velocity pressure with height.
- [Vortex-Induced Vibration with a Wake Oscillator](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/): models vortex-induced vibration of an elastically mounted cylinder with the coupled structure and van der Pol wake oscillators of Facchinetti, de Langre and Biolley (2004).
- [Lattice Boltzmann Cylinder Flow Simulation](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/): simulates 2D flow past a circular cylinder with the lattice Boltzmann method (D2Q9 lattice, BGK collision operator) and animates the velocity magnitude and the vorticity with Matplotlib.
- [Steady and Unsteady Pathlines Around a Cylinder with Vortex Shedding](../../../scripts/simulations/steady_and_unsteady_pathlines_with_vortex_shedding/): compares streamlines and particle pathlines for steady potential flow past a cylinder with circulation and for an unsteady version of the same flow with a kinematic vortex-shedding model.

## Exercises

**Exercise 1.** The mean wind over a suburb is 30 m/s at 10 m. Find the speed at 100 m with the power law, $\alpha = 0.22$, and with the logarithmic law, $z_0 = 0.3$ m. What is the turbulence intensity at 10 m?

<details>
<summary>Answer</summary>

Power law: $30 \times 10^{0.22} = 49.8$ m/s. Logarithmic law: $u_* = 0.41 \times 30/\ln 33.3 = 3.51$ m/s and $U(100) = (3.51/0.41)\ln 333 = 49.7$ m/s. The velocity pressure at 100 m is 2.75 times that at 10 m. At 10 m, $I_u = 1/\ln 33.3 = 0.285$.

</details>

**Exercise 2.** A house is 20 m wide and 10 m high with $C_D = 1.3$. The mean speed at the height of its roof is 45 m/s. Estimate the mean force. Why is the estimate on the safe side?

<details>
<summary>Answer</summary>

$q = 0.5 \times 1.225 \times 45^2 = 1.24$ kPa and $F = 1.24 \times 1.3 \times 200 = 322$ kN. The pressure at roof height was used for the whole wall, although the wind is slower below. Note that it is only the mean; gusts come on top.

</details>

**Exercise 3.** A building 100 m tall and 30 m wide has $C_D = 1.3$. The mean wind is $U = 30(z/10)^{0.22}$ m/s. Find the base shear, the base moment and the height of the resultant by integration.

<details>
<summary>Answer</summary>

With $`q = 551\,(z/10)^{0.44}`$ Pa, where $z$ is in metres,

```math
F = 551 \times 39 \times \frac{100^{1.44}}{1.44 \times 10^{0.44}} = 4.11\ \text{MN},
\qquad M = 551 \times 39 \times \frac{100^{2.44}}{2.44 \times 10^{0.44}} = 243\ \text{MN m}
```

The resultant acts at $M/F = 100 \times 1.44/2.44 = 59$ m.

</details>

**Exercise 4.** A damper raises the damping ratio of the tower in this note from 1.5% to 4%. Find the new gust factor and the peak acceleration.

<details>
<summary>Answer</summary>

The resonant part falls in proportion, $R = 2.04 \times 1.5/4 = 0.766$, while the background part stays. $G = 1 + 1.026\sqrt{0.682 + 0.766} = 2.23$. The acceleration goes with $\sqrt{R}$, so its peak falls from 0.31 to $0.306\sqrt{0.375} = 0.19$ m/s². The base moment gains 17%, comfort gains 39%.

</details>

**Exercise 5.** A round steel chimney of 4 m diameter has its first two natural frequencies at 0.8 and 5 Hz. Find the critical wind speeds. The design wind is 35 m/s. Which mode is a concern?

<details>
<summary>Answer</summary>

$U_{cr} = 0.8 \times 4/0.2 = 16$ m/s and $5 \times 4/0.2 = 100$ m/s. The first occurs in many ordinary storms, so the chimney will collect cycles there and needs strakes or a damper. The second lies far above the design wind.

</details>

## References

- Simiu, E., and Yeo, D., *Wind Effects on Structures: Modern Structural Design for Wind*, 4th ed., Wiley-Blackwell, 2019.
- Holmes, J. D., *Wind Loading of Structures*, 3rd ed., CRC Press, 2015.
- Dyrbye, C., and Hansen, S. O., *Wind Loads on Structures*, Wiley, 1997.
- Davenport, A. G., "The application of statistical concepts to the wind loading of structures", *Proceedings of the Institution of Civil Engineers* 19(4), 449–472, 1961.
- Blevins, R. D., *Flow-Induced Vibration*, 2nd ed., Van Nostrand Reinhold, 1990.
- Den Hartog, J. P., *Mechanical Vibrations*, 4th ed., McGraw-Hill, 1956.
- CEN, *EN 1991-1-4: Eurocode 1: Actions on Structures, Part 1-4: General Actions, Wind Actions*, European Committee for Standardization, 2005.
- American Society of Civil Engineers, *Minimum Design Loads and Associated Criteria for Buildings and Other Structures*, ASCE/SEI 7-22, ASCE, 2022.
