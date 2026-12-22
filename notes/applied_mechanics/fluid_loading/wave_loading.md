# Wave Loading on Offshore Structures

A steel pile of 2 m diameter stands in 20 m of water, and a wave 6 m high rolls past it every ten seconds. One would expect the hardest push when the crest arrives. In fact it comes two and a half seconds earlier, when the water at the pile has just risen to its normal level and, for an instant, does not move forward at all.

To see why, one has to know how water moves under a wave and what force moving water exerts on a pile. Then comes a question that no single wave can answer: the sea consists of waves of all sizes, so which of them should one design for?

## How Long Is the Wave?

Let the wave have the height $H$ from trough to crest, the period $T$, and the length $L$, in water of depth $h$. Its surface is $\eta = a\cos(kx - \omega t)$ with the amplitude $a = H/2$, $\omega = 2\pi/T$ and the wave number $k = 2\pi/L$.

If the wave is not steep, water may be treated as [irrotational](../../fluid_mechanics/inviscid_flow/potential_flow.md), and the boundary conditions simplified. The water must not pass through the bed. The particles at the surface must stay there, and the pressure there must be that of the air. A velocity potential $\phi \propto \cosh k(z + h)\sin(kx - \omega t)$, with $z$ measured upward from still water, satisfies the condition at the bed. The two at the surface read $\partial\eta/\partial t = \partial\phi/\partial z$ and $\partial\phi/\partial t + g\eta = 0$. Eliminating $\eta$ leaves

$$
\omega^2 = gk\tanh(kh)
$$

This is the **dispersion relation**. The period is a property of the storm that made the wave; the length then follows from the depth. The equation has to be solved for $k$ by iteration. For our wave $\omega = 0.6283\ \text{rad/s}$. In deep water we would have $k_0 = \omega^2/g = 0.0402\ \text{m}^{-1}$. A good first guess is

$$
k = \frac{k_0}{\sqrt{\tanh k_0h}} = \frac{0.0402}{\sqrt{0.667}} = 0.0493
$$

One step of Newton's method gives $0.05184$ and the next $0.05183$. The wave is $L = 2\pi/0.05183 = 121\ \text{m}$ long and travels at $L/T = 12.1\ \text{m/s}$.

![Velocities and particle orbits under a six-metre wave, and wavelength against period for several depths](../../../scripts/algorithms/fluid_loading_morison_wave_force/wave_kinematics.png)

The right panel shows the length for other periods and depths. Two limits are worth knowing. If the water is deeper than half a wavelength, the wave does not feel the bed and $L = gT^2/(2\pi)$, which is 156 m for ten seconds. If it is shallower than about a twentieth, all waves travel at the same speed $\sqrt{gh}$. Our wave lies between, as most waves at the coast do, and either formula would be off by 15 to 30%.

## The Motion Below

The left panel shows the wave at the moment when a crest is at $x = 0$. It travels to the right. Under the crest the water moves forward, under the trough backward, and in between it rises in front of the crest and sinks behind it. Each particle runs around a closed path, the orange ellipses, which become smaller and flatter towards the bed. (The two axes have different scales; near the surface the paths are really wider than high.) Forward speed and acceleration are

```math
u = a\omega\, \frac{\cosh k(z + h)}{\sinh kh}\cos(kx - \omega t),
\qquad \dot u = a\omega^2\, \frac{\cosh k(z + h)}{\sinh kh}\sin(kx - \omega t)
```

For our wave the fraction is 1.29 at the surface and 0.81 at the bed. The speed has the amplitude $u_m = 3 \times 0.628 \times 1.29 = 2.43\ \text{m/s}$ above and $1.53\ \text{m/s}$ below, and the acceleration $1.53\ \text{m/s}^2$ at the surface.

The important thing is the timing. Speed goes like a cosine, acceleration like a sine. When one is largest, the other is zero. The water at the pile accelerates most strongly a quarter of a period *before* the crest, that is, 2.5 seconds.

## Morison's Equation

A pile that is thin compared with the wave does not disturb it. All it feels is a stream that changes direction every few seconds. Morison and his colleagues proposed in 1950 that the force per metre is the sum of two parts:

```math
f = \rho C_m\, \frac{\pi D^2}{4}\,\dot u + \tfrac12\rho C_dD\,|u|\, u
```

The second part is ordinary [drag](../../fluid_mechanics/viscous_flow/drag.md), written with $|u|u$ so that it reverses with the flow.

The first part is new. Water that accelerates must have a pressure gradient in it, $-\partial p/\partial x = \rho\dot u$. This gradient acts on the pile as it would on the water in its place, with the force $\rho\dot u$ times the volume. In addition the water has to go around the pile, and this accelerates more water, the [added mass](./hydroelastic_applications.md). For a circular cylinder it is as large as the displaced mass. In an ideal fluid the two parts together give $C_m = 1 + 1 = 2$.

At the surface our pile feels an inertia force of $1025 \times 2 \times \pi \times 1.525 = 9.8\ \text{kN/m}$ and, with $C_d = 1$, a drag of $\frac12 \times 1025 \times 2 \times 2.43^2 = 6.0\ \text{kN/m}$. Not at the same time, however. **Adding the two maxima is the classic mistake.** Let the crest pass at the phase $\phi = \omega t = 0$. Then

$$
f = f_D|\cos\phi|\cos\phi - f_I\sin\phi
$$

For the largest value set the derivative to zero, on the side where $\cos\phi > 0$: $`\cos\phi\,(2f_D\sin\phi + f_I) = 0`$. The second factor vanishes at $\sin\phi = -f_I/(2f_D)$, which exists only if $f_D \ge f_I/2$. So

$$
f_{\max} = f_I \quad \text{if } f_D \le \tfrac12f_I,
\qquad f_{\max} = f_D + \frac{f_I^2}{4f_D} \quad \text{otherwise}
$$

Up to half the inertia force, drag does not add anything to the peak.

### The Whole Pile

Both parts can be integrated from the bed to still water. The profiles are $\cosh$ and $\cosh^2$, and

```math
F_I = \rho C_m\, \frac{\pi D^2}{4}\, \frac{a\omega^2}{k},
\qquad F_D = \tfrac12\rho C_dD\,(a\omega)^2\, \frac{\sinh(2kh)/(4k) + h/2}{\sinh^2kh}
```

which gives $F_I = 147\ \text{kN}$ and $F_D = 69\ \text{kN}$. Drag is less than half, so the peak is $147\ \text{kN}$, a quarter period before the crest. The moment at the bed is $1.59\ \text{MN m}$.

![Amplitudes of drag and inertia over the depth, the force on the pile during one period, and the shares of drag and inertia against the Keulegan–Carpenter number](../../../scripts/algorithms/fluid_loading_morison_wave_force/fluid_loading_morison_wave_force.png)

Follow the black curve in the middle panel. Its top is broad: after the inertia force has passed its maximum, the drag takes over and holds the force up for a while. In the left panel drag fades faster with depth, because it goes with the square of the speed.

### Which Part Wins?

The ratio of the amplitudes per metre is

```math
\frac{f_D}{f_I} = \frac{C_d}{\pi^2C_m}\, \text{KC},
\qquad \text{KC} = \frac{u_mT}{D}
```

The **Keulegan–Carpenter number** KC compares the path of the water with the diameter. In half a period the water covers a distance of $u_mT/\pi$. If that is less than a diameter or so, there is no time for a wake to form, and drag is weak. With $C_d = 1$ and $C_m = 2$, drag starts to raise the peak at $\text{KC} = 9.9$ and equals inertia at $19.7$. At the surface our pile has $2.43 \times 10/2 = 12.1$.

A brace of 0.5 m diameter in the same wave has 48.5, and everything is different. Then $F_D = 17.3\ \text{kN}$ and $F_I = 9.2\ \text{kN}$, the peak is $18.5\ \text{kN}$, and it comes $15^\circ$ before the crest.

The coefficients themselves depend on KC, on the Reynolds number and on roughness. For large smooth cylinders one usually finds $C_d$ of 0.6 to 0.7 and for rough ones 1.0 to 1.1, with $C_m$ between 1.2 and 2. After a few years in the sea every cylinder is rough. Mussels and weed also make it thicker, and both terms grow.

If the member itself moves with the velocity $\dot x$, drag depends on $u - \dot x$, and the added mass resists $\ddot x$. The first damps the motion of a platform, the second makes it heavier.

## Up to the Surface

There is a gap in the calculation. We stopped at still water, but at the crest the pile is wet for 3 m more, just where the water is fastest. Linear theory does not say what happens there. A common remedy is Wheeler's stretching: the profile between the bed and still water is spread over the real height of the water at each instant.

For the 2 m pile the peak rises from 147 to $156\ \text{kN}$, and the moment from 1.59 to $1.87\ \text{MN m}$. For the brace, whose peak falls near the crest, the moment rises by 31%. The higher and steeper the wave, the more this matters. Steep waves have sharper crests than a cosine, and are calculated with Stokes's fifth-order theory or with stream-function theory.

## Where Morison Stops

A wide body does disturb the wave. It scatters it, like a rock in a pond, and Morison's assumption fails when the diameter exceeds about a fifth of the wavelength.

![A map of the force regimes by wave height, diameter and wavelength, and the effective inertia coefficient of a wide cylinder](../../../scripts/algorithms/fluid_loading_morison_wave_force/force_regimes.png)

The map is drawn for deep water and a wave of 6 m and 10 s. (In deep water $\text{KC} = \pi H/D$ at the surface.) The brace lies in the range where drag adds to the peak, the pile on the border. The monopile of a wind turbine is pure inertia, and one can hardly go wrong with its drag coefficient. The caisson scatters. Above the gray line no waves exist, since they break when their height exceeds a seventh of their length.

For a vertical circular cylinder MacCamy and Fuchs solved the scattering problem exactly in 1954. The result can be written as an inertia force with a different coefficient,

```math
C_m = \frac{4}{\pi(ka)^2\,|H_1'(ka)|}
```

where $a$ is now the radius of the cylinder and $H_1'$ the derivative of a Hankel function, available in every numerical library.

| $ka = \pi D/L$ | 0.1 | 0.25 | 0.5 | 0.75 | 1.0 | 1.5 | 2.0 |
| --- | --: | --: | --: | --: | --: | --: | --: |
| $C_m$ | 2.02 | 2.06 | 2.01 | 1.73 | 1.37 | 0.84 | 0.56 |

Beyond 0.5 the coefficient falls quickly, because the wave pushes on one side of the body while it already pulls on the other. A cylinder of 40 m in 40 m of water and a 10 s wave has $ka = 0.86$ and $C_m = 1.57$; Morison's 2 would overestimate the load by 27%. Hulls and platforms of arbitrary shape are treated with panel methods, which solve the same linear problem numerically.

## A Real Sea

Look out from a platform and no two waves are alike. The surface is a sum of many waves of different frequency, and the **spectrum** $S(\omega)$ says how much each frequency contributes to the variance. If $`m_0 = \int S\,d\omega`$ is the total variance, the **significant wave height** is defined as

$$
H_s = 4 \sqrt{m_0}
$$

It is close to the average of the highest third of the waves, which is about what an experienced sailor would call the height of the sea. When the wind has blown long enough for the waves to stop growing, the spectrum has the form found by Pierson and Moskowitz, with its peak at $\omega_p = 2\pi/T_p$:

```math
S(\omega) = \frac{5}{16}H_s^2\,\omega_p^4\,\omega^{-5}\exp\left[-\frac54\left(\frac{\omega_p}{\omega}\right)^4\right]
```

A sea that is still growing has a sharper peak. The JONSWAP spectrum multiplies the formula by $\gamma^{r}$ with $r = \exp[-(\omega - \omega_p)^2/(2\sigma^2\omega_p^2)]$ and $\sigma = 0.07$ below and 0.09 above the peak, and by a constant that keeps $H_s$ the same. On average the measurements in the North Sea gave $\gamma = 3.3$.

![Three wave spectra with the same significant height, and five minutes of a synthetic sea](../../../scripts/plots/fluid_loading_wave_spectra/fluid_loading_wave_spectra.png)

The three seas on the left all have $H_s = 4\ \text{m}$ and $T_p = 9\ \text{s}$. The peak of the spectrum rises from 2.05 to $4.44\ \text{m}^2\text{s}$ with $\gamma = 3.3$. On the right is a sample of that sea, made from 400 cosines with random phases. High waves come in groups.

## The Largest Wave

If the spectrum is narrow, the heights of the waves follow Rayleigh's distribution: the share of waves higher than $H$ is $e^{-2(H/H_s)^2}$. In a storm of $N$ waves the largest is the one for which this share is $1/N$, and solving for $H$ gives

$$
H_{\max} \approx H_s \sqrt{\tfrac12\ln N}
$$

For $N = 1000$, about three hours, that is $1.86H_s$. This is the origin of the **design wave**: take one regular wave of this height, let it pass the structure, and find the largest load.

![The share of waves above a given height in synthetic storms compared with Rayleigh's distribution, and the largest wave of each storm](../../../scripts/plots/fluid_loading_wave_spectra/wave_heights.png)

The script counts the waves of twelve synthetic storms of three hours, with about 1500 waves each. The blue dots stay a little below Rayleigh's curve. The spectrum is not really narrow, so a crest and the following trough do not belong to quite the same wave, and 11% of the waves exceed $H_s$ instead of 13.5%. The formula is on the safe side here, by about half a metre. The right panel deserves more attention. The largest wave of the storm is anywhere between 6.4 and 8.2 m, in storms with identical statistics. Whoever simulates one storm with CFD has one draw from this lottery.

### From Spectrum to Force

If the force is proportional to the wave, as inertia is, each frequency can be treated by itself. A wave of unit amplitude causes a force $`H_F(\omega) = \rho C_m(\pi D^2/4)\,\omega^2/k`$, so the force has the spectrum $H_F^2S$. For the 2 m pile in the sea with $\gamma = 3.3$, integration gives a standard deviation $\sigma_F = 55.2\ \text{kN}$, and the force crosses zero upward $0.150$ times a second. In three hours it does so 1620 times. The most probable largest value is

$$
F_{\max} = \sigma_F \sqrt{2\ln 1620} = 55.2 \times 3.84 = 212\ \text{kN}
$$

Drag is not proportional to the wave and has to be linearised first, or the storm must be simulated in time.

## When to Use CFD

Morison's equation costs next to nothing and can be evaluated for thousands of sea states, which a fatigue analysis needs. CFD with a [free surface](../../numerical/cfd/intro.md) is for what it cannot do: a wave that breaks against the pile, water that hits the underside of a deck, a crest that runs up a wide column. Before the structure is put into such a computation, let the wave run through the empty tank. Numerical damping may have taken a tenth of its height by the time it arrives, and the load with it. Also check that the outlet does not reflect it ([verification and validation](../../numerical/cfd/verification_and_validation.md)).

## Related Scripts

- [Morison Wave Force on a Vertical Pile](../../../scripts/algorithms/fluid_loading_morison_wave_force/): computes the wave force on a vertical pile by integrating the Morison equation over the depth with linear (Airy) wave kinematics.
- [Pierson–Moskowitz and JONSWAP Wave Spectra](../../../scripts/plots/fluid_loading_wave_spectra/): plots the Pierson–Moskowitz and JONSWAP spectra of an irregular sea with the same significant wave height and peak period, and synthesises a random-phase time series of the surface elevation from the JONSWAP spectrum.
- [Raindrops on a Pond: Shallow-Water Ripples](../../../scripts/simulations/shallow_water_ripples/): simulates raindrops falling on a square basin of still water by solving the 2D shallow-water equations with a conservative finite-volume scheme, and animates the free surface as shaded relief.
- [Ship Hull in Water](../../../scripts/plots/ship_hull_in_water/): draws a side view of a ship hull and the waves it makes at three Froude numbers $Fr = U/\sqrt{gL}$.
- [Froude Number vs. Flow Velocity](../../../scripts/plots/froude_number/): plots the length-based Froude number of ships against speed, the collapse of the drag of four spheres onto one curve, and the size at which each force begins to matter.

## Exercises

**Exercise 1.** Find the length and speed of an 8 s wave in deep water. Is 60 m deep enough? How long is the wave in 15 m of water?

<details>
<summary>Answer</summary>

$L = 9.81 \times 64/(2\pi) = 99.9$ m and $L/T = 12.5$ m/s. The depth of 60 m exceeds half of that, so it counts as deep. In 15 m the dispersion relation gives $k = 0.0768$ m⁻¹ and $L = 81.8$ m. The deep-water formula would be 22% too long and the shallow-water formula, $T\sqrt{gh} = 97.0$ m, 19%.

</details>

**Exercise 2.** A deep-water wave has $H = 4$ m and $T = 8$ s. Find the speed of the water at the surface and the Keulegan–Carpenter numbers of a 1 m leg and a 0.3 m brace. Which force dominates ($C_d = 1$, $C_m = 2$)?

<details>
<summary>Answer</summary>

$u_m = \pi H/T = 1.57$ m/s. The leg has KC = 12.6, where inertia is the larger part and drag begins to add to the peak. The brace has KC = 41.9, and drag is $41.9/19.7 = 2.1$ times inertia.

</details>

**Exercise 3.** Find the peak force per metre on the leg of Exercise 2 at the still-water level, and when it occurs ($\rho = 1025$ kg/m³).

<details>
<summary>Answer</summary>

$\dot u_m = 2\pi^2H/T^2 = 1.234$ m/s², so $f_I = 1025 \times 2 \times 0.7854 \times 1.234 = 1986$ N/m, and $f_D = 0.5 \times 1025 \times 1.571^2 = 1265$ N/m. The peak is $1265 + 1986^2/(4 \times 1265) = 2045$ N/m, only 3% above the inertia force. It occurs at $\sin\phi = -0.785$, $52^\circ$ or 1.15 s before the crest. Adding the maxima would give 3251 N/m, 59% too much.

</details>

**Exercise 4.** A storm has $H_s = 6$ m and lasts 3 hours, with 1000 waves. What are the probable largest wave and the share of waves above 9 m according to Rayleigh? How does the largest wave change if the storm lasts 6 hours?

<details>
<summary>Answer</summary>

$H_{\max} = 6\sqrt{0.5\ln 1000} = 11.2$ m. The share is $`e^{-2 \times 1.5^2} = 1.1\%`$, about eleven waves. With 2000 waves, $H_{\max} = 11.7$ m. Doubling the duration adds only 5%.

</details>

**Exercise 5.** After ten years a brace of 0.5 m diameter carries 5 cm of marine growth all around, and its $C_d$ has risen from 0.7 to 1.05. By which factors do its drag and its inertia force grow, for unchanged $C_m$?

<details>
<summary>Answer</summary>

The diameter is now 0.6 m. Drag grows by $1.2 \times 1.5 = 1.8$, inertia by $1.2^2 = 1.44$. Growth is scraped off, or allowed for in the design.

</details>

## References

- Sarpkaya, T., and Isaacson, M., *Mechanics of Wave Forces on Offshore Structures*, Van Nostrand Reinhold, 1981.
- Chakrabarti, S. K., *Hydrodynamics of Offshore Structures*, Computational Mechanics Publications, 1987.
- Dean, R. G., and Dalrymple, R. A., *Water Wave Mechanics for Engineers and Scientists*, World Scientific, 1991.
- Faltinsen, O. M., *Sea Loads on Ships and Offshore Structures*, Cambridge University Press, 1990.
- Sumer, B. M., and Fredsøe, J., *Hydrodynamics Around Cylindrical Structures*, revised ed., World Scientific, 2006.
- Morison, J. R., O'Brien, M. P., Johnson, J. W., and Schaaf, S. A., "The force exerted by surface waves on piles", *Petroleum Transactions, AIME* 189, 149–154, 1950.
- MacCamy, R. C., and Fuchs, R. A., "Wave forces on piles: a diffraction theory", Technical Memorandum No. 69, Beach Erosion Board, U.S. Army Corps of Engineers, 1954.
- Longuet-Higgins, M. S., "On the statistical distribution of the heights of sea waves", *Journal of Marine Research* 11(3), 245–266, 1952.
- Pierson, W. J., and Moskowitz, L., "A proposed spectral form for fully developed wind seas based on the similarity theory of S. A. Kitaigorodskii", *Journal of Geophysical Research* 69(24), 5181–5190, 1964.
- Hasselmann, K., et al., "Measurements of wind-wave growth and swell decay during the Joint North Sea Wave Project (JONSWAP)", *Ergänzungsheft zur Deutschen Hydrographischen Zeitschrift*, Reihe A, Nr. 12, 1973.
