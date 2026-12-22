# Fatigue

In the first decades of the railways, axles broke. They were made of good iron, they had carried the same load for years, and the stress in them was far below the strength of the metal. Still, one day an axle would snap on level track, with a flat fracture and no sign of bending.

The clue is that an axle *turns*. The weight of the wagon bends it, and a fibre that is stretched at the top is compressed half a turn later. With a wheel of 1 m diameter that happens every 3.14 m, about 320 thousand times in 1000 km. August Wöhler, an engineer of the Prussian railways, tested axles in the 1860s and found what everyone knows from bending a paper clip back and forth: repeated load breaks metal at stresses that it would bear forever if they were steady. This is **fatigue**, and it is responsible for most mechanical failures in service.

What happens inside? Somewhere at the surface, at a scratch or a notch or an inclusion, a few grains slip back and forth until a tiny crack opens. With every cycle it grows a little. The part looks intact until the remaining section can no longer carry the load.

## Describing a Cycle

A stress that swings between $\sigma_{\min}$ and $\sigma_{\max}$ has an **amplitude** and a **mean**,

$$
\sigma_a = \frac{\sigma_{\max} - \sigma_{\min}}{2},
\qquad \sigma_m = \frac{\sigma_{\max} + \sigma_{\min}}{2}
$$

The **range** $\Delta\sigma = 2\sigma_a$ and the ratio $R = \sigma_{\min}/\sigma_{\max}$ are used too. The rotating axle has $\sigma_m = 0$ and $R = -1$, called fully reversed. A crane hook that is loaded and unloaded has $R = 0$. The amplitude does most of the damage. A tensile mean adds to it, since it holds cracks open.

## Counting Cycles to Failure

In Wöhler's test a polished specimen is bent and rotated until it breaks. Repeated at several amplitudes, this gives a curve of stress against the number of cycles, the **S–N curve**.

![S-N lines of a polished specimen and a machined shaft, and the Haigh diagram with four criteria](../../../scripts/plots/fatigue_sn_and_goodman/fatigue_sn_and_goodman.png)

Look at the left panel, in which both axes are logarithmic. Between $10^3$ and $10^6$ cycles the curve is nearly a straight line, so it is a power law, $S_f = aN^b$. After that, steel shows a remarkable feature. The line becomes horizontal. Below this **endurance limit** a specimen survives as long as anyone has the patience to test it. For steels a well-known estimate is

```math
S_e' \approx 0.5\, S_{ut} \quad \text{up to}\quad S_{ut} = 1400\ \text{MPa}
```

and 700 MPa for stronger steels. Aluminium has no such limit. Its curve goes on falling, and one uses the strength at, say, $5\times10^8$ cycles. Even in steel the limit vanishes in a corrosive environment.

### From the Specimen to the Part

A real shaft is not a small polished bar. Marin's formula multiplies the endurance limit by a factor for each difference:

```math
S_e = k_a\, k_b\, k_c\, k_d\, k_e\, S_e'
```

| Factor | For | Values |
| --- | --- | --- |
| $`k_a = cS_{ut}^{\,m}`$ | surface | ground $c = 1.58$, $m = -0.085$; machined 4.51, $-0.265$; hot-rolled 57.7, $-0.718$; forged 272, $-0.995$ |
| $k_b$ | size, in bending or torsion | $`1.24\,d^{-0.107}`$ from 2.79 to 51 mm, $`1.51\,d^{-0.157}`$ up to 254 mm |
| $k_c$ | kind of load | bending 1, axial 0.85, torsion 0.59 |
| $k_d$ | temperature | 1 near room temperature |
| $k_e$ | reliability | 50% 1.000, 90% 0.897, 99% 0.814, 99.9% 0.753 |

with $S_{ut}$ in MPa and $d$ in mm. The numbers are those of Shigley's textbook up to its tenth edition. The eleventh revised the surface factors; for a machined surface it gives $`3.04\,S_{ut}^{-0.217}`$, which makes $k_a$ about 8% lower in the following example. Differences of this size are small compared with the scatter of fatigue tests, but one should not mix the sets.

Notches come on top. The nominal stress is multiplied by $K_f = 1 + q(K_t - 1)$, where $K_t$ is the [stress concentration factor](./stress_strain.md#stress-concentration) and the notch sensitivity $q$, between 0 and 1, expresses that very small notches harm soft metals less than elasticity predicts.

**A machined shaft.** Take $S_{ut} = 600$ MPa, $S_y = 450$ MPa, a diameter of 30 mm, and require 90% reliability. The factors are

$$
k_a = 4.51\times600^{-0.265} = 0.828,
\qquad k_b = 1.24\times30^{-0.107} = 0.862,
\qquad k_e = 0.897
$$

and the endurance limit falls from 300 to 192 MPa. A third of the strength of the specimen has gone, mostly through things that do not appear on a stress plot.

For the sloping line two points are needed. At $10^6$ cycles it has the value $S_e$. At $10^3$ it has $fS_{ut}$, with $f = 0.863$ for this steel, that is 518 MPa. The line through them has $a = 518^2/192 = 1398$ MPa and $b = -\frac13\log_{10}(518/192) = -0.1437$. At an amplitude of 250 MPa the shaft lasts

$$
N = \left(\frac{250}{1398}\right)^{-1/0.1437} = 1.59\times10^5\ \text{cycles}
$$

At 1500 rpm this is less than two hours. The exponent $1/b \approx -7$ deserves attention: 10% more stress halves the life. So a calculated life is an estimate of the order of magnitude. Identical specimens at the same stress commonly differ by a factor of three to ten.

## When There Is a Mean Stress

A bolt or a spring is under tension already before the load begins to alternate. In the right panel of the figure, the mean is plotted horizontally and the amplitude vertically. Two points of the boundary are known: with no mean the amplitude may be $S_e$, and with no amplitude the mean may be $S_{ut}$. **Goodman** joined them by a straight line. With a factor of safety $n$ on both stresses,

$$
\frac{\sigma_a}{S_e} + \frac{\sigma_m}{S_{ut}} = \frac1n
$$

Gerber's parabola, $\sigma_a/S_e + (\sigma_m/S_{ut})^2 = 1$, follows the average of tests on ductile steels more closely; Soderberg's line ends at the yield strength and is safer still. In addition the part must not yield in the first cycle, $\sigma_a + \sigma_m < S_y$.

Our shaft with $\sigma_m = 150$ and $\sigma_a = 100$ MPa is the black point. Goodman gives $n = 1/(100/192 + 150/600) = 1.30$, Gerber 1.61, Soderberg 1.17, and the check for yielding 1.80. Fatigue decides.

A compressive mean lengthens the life. One usually does not count on it in the calculation, but one uses it in the workshop: shot peening hammers the surface so that it stays compressed, and cracks do not get started. Welds are the opposite case. They retain tensile stresses close to the yield strength, so the mean of the load hardly matters, and rules for welds use the range alone.

For a finite life, Goodman's line converts a cycle to a fully reversed one that does the same damage:

$$
\sigma_{ar} = \frac{\sigma_a}{1 - \sigma_m/S_{ut}}
$$

## Loads That Vary

A car on a road, or a wing in gusts, never sees the same cycle twice. The simplest assumption was made by Palmgren and by Miner. If the part would survive $N_i$ cycles of a certain amplitude, then $n_i$ of them use up the fraction $n_i/N_i$ of its life. It fails when the fractions add up to one:

$$
D = \sum_i \frac{n_i}{N_i} = 1
$$

Let the shaft go through blocks with three amplitudes:

| $\sigma_{ar}$ (MPa) | $n_i$ per block | $N_i$ | $n_i/N_i$ |
| --: | --: | --: | --: |
| 300 | 2000 | $4.48\times10^4$ | 0.045 |
| 250 | 10000 | $1.59\times10^5$ | 0.063 |
| 220 | 50000 | $3.87\times10^5$ | 0.129 |

The damage per block is 0.237, and the shaft lasts 4.2 blocks.

The rule ignores the order of the loads, although a few high loads at the beginning do more harm than at the end. Measured sums at failure lie mostly between about 0.7 and 2.2. More serious is that cycles below the endurance limit count as harmless. That is true only as long as no larger cycle has opened a crack. For variable loads one therefore often continues the S–N line below the limit with a flatter slope.

### What Is a Cycle?

In an irregular record it is not obvious what to count. A small ripple on a large swing should count as one small and one large cycle, not as two medium ones. The **rainflow** method does this. It works through the peaks and valleys and compares neighbouring ranges. Whenever a range is enclosed by the following, larger one, it is a complete cycle; it is counted, removed, and the outer swing continues as if it had not been there. This corresponds to the closed loops that stress and strain describe in the metal. The standard ASTM E1049 describes the procedure exactly.

![Part of a random stress history, the number of cycles against amplitude, and the damage against amplitude](../../../scripts/plots/fatigue_sn_and_goodman/fatigue_rainflow_damage.png)

The script applies it to a synthetic random history of 400 reversals with a mean of 60 MPa and converts each cycle with Goodman's formula. Compare the two histograms. Of the 200 cycles 91% lie below the endurance limit (red line) and do no damage in Miner's sum. A single cycle, the largest one, does 65% of it. The predicted life is about 3800 repetitions. It follows that a measurement has to be long enough to contain the rare large loads, for they decide.

## Growing Cracks

Wöhler's curve does not distinguish between starting a crack and growing it. For large structures the growth can be calculated separately. The stress around the tip of a crack of depth $a$ is governed by the **stress intensity factor**, whose range in one cycle is

$$
\Delta K = Y\Delta\sigma \sqrt{\pi a}
$$

with $Y = 1.12$ for a small crack at an edge. Paris and Erdogan found in 1963 that over a wide range the growth per cycle follows a power law,

```math
\frac{da}{dN} = C\,(\Delta K)^m
```

with $m \approx 3$ for steels. The deeper the crack, the faster it grows. The end comes when $K$ reaches the [fracture toughness](./material_properties.md#strong-stiff-and-tough-are-three-different-things) $K_{Ic}$, at the depth $a_f = (K_{Ic}/(Y\sigma_{\max}))^2/\pi$. Integration gives the life:

```math
N = \frac{a_f^{\,1 - m/2} - a_i^{\,1 - m/2}}{C\,(Y\Delta\sigma\sqrt\pi)^m\,(1 - m/2)}
```

![Crack depth against cycles for three initial depths, and growth per cycle over the life](../../../scripts/plots/fatigue_sn_and_goodman/fatigue_crack_growth.png)

The figure uses values for ferritic–pearlitic structural steel, $C = 6.9\times10^{-12}$ m per cycle with $\Delta K$ in MPa$`\sqrt{\text{m}}`$, and an illustrative $K_{Ic} = 60$ MPa$`\sqrt{\text{m}}`$. The stress varies between 0 and 200 MPa. A crack of 1 mm grows by 14 nanometres in its first cycle. After half of its life of 116000 cycles it is only 2.7 mm deep. Then it accelerates, and at 22.8 mm the plate breaks.

The initial size matters far more than the final one. A crack of 2 mm at the start leaves 73000 cycles, one of 0.5 mm 176000. This is the basis of **damage tolerance** in aviation. One assumes that a crack is present, just too small to be found, calculates how long it needs to become critical, and inspects several times within that period.

## Few but Large Cycles

If a part yields in every cycle, as in an earthquake or at a sharp notch, the stress hardly changes any more and the strain has to be used. The strain amplitude is the sum of an elastic and a plastic part:

```math
\varepsilon_a = \frac{\sigma_f'}{E}(2N)^b + \varepsilon_f'(2N)^c
```

The first term is Basquin's power law again, the second was found by Coffin and Manson, with $c$ between about $-0.5$ and $-0.7$. For an illustrative steel ($\sigma_f' = 1000$ MPa, $b = -0.09$, $\varepsilon_f' = 0.6$, $c = -0.6$, $E = 200$ GPa) both terms are equal at 6000 cycles. For shorter lives ductility counts, for longer ones strength. An amplitude of 0.5% gives 3900 cycles. A mean stress of 100 MPa, subtracted from $\sigma_f'$ as Morrow proposed, reduces this to 3500.

## Wind, Waves and Vibration

Structures in a flow collect cycles without a pause. A chimney that sways at 2 Hz completes 63 million cycles in a year. It is dangerous when the vortices it sheds lock on to its own frequency ([Flow-Induced Vibrations](../fluid_loading/flow_induced_vibrations.md)).

Suppose a welded joint in it belongs to the detail category 71 of Eurocode 3. This means that it survives $2\times10^6$ cycles of a stress range of 71 MPa, with a slope of 3 above the fatigue limit of 52 MPa. A vibration with a range of 60 MPa then gives

$$
N = 2\times10^6\left(\frac{71}{60}\right)^3 = 3.3\times10^6\ \text{cycles}
$$

or 19 days. Stronger steel would not help, since cracks at welds grow equally fast in all structural steels. What helps is to prevent the vibration, with helical strakes or a damper.

For [wind](../fluid_loading/wind_loading.md) and [waves](../fluid_loading/wave_loading.md) the stresses are random. They are either simulated in time and counted by rainflow, or treated statistically from the spectrum of the load.

## Limits of These Methods

The stress-life method holds for nominally elastic stresses and more than about a thousand cycles. All stresses in this note have one direction. For a shaft that is bent and twisted, one commonly forms the [von Mises stress](./combined_loading.md#when-does-metal-yield) of the amplitudes and of the means separately, which is acceptable if the loads are in phase. The Paris law fails for very small cracks and below a threshold of $\Delta K$, where cracks stop. And as long as no component test confirms a predicted life, it should be regarded as uncertain by a factor of several.

## Related Scripts

- [Fatigue: S–N Curve, Haigh Diagram and Miner's Rule](../../../scripts/plots/fatigue_sn_and_goodman/): builds the S–N curve of a machined steel shaft from Marin factors, draws the Goodman, Gerber and Soderberg lines with an operating point, and sums the Miner damage of a rainflow-counted random stress history.

## Exercises

**Exercise 1.** A bolt's stress varies between $-50$ MPa and 250 MPa. Find $\sigma_m$, $\sigma_a$, $\Delta\sigma$ and $R$.

<details>
<summary>Answer</summary>

```math
\sigma_m = \frac{250 + (-50)}{2} = 100 \ \mathrm{MPa}, \qquad
\sigma_a = \frac{250 - (-50)}{2} = 150 \ \mathrm{MPa}
```

so $\Delta\sigma = 300$ MPa and $R = -50/250 = -0.2$.

</details>

**Exercise 2.** Estimate the endurance limit of a hot-rolled steel bar with $S_{ut} = 500$ MPa and diameter 40 mm in rotating bending, for 99% reliability.

<details>
<summary>Answer</summary>

$S'_e = 0.5(500) = 250$ MPa. Then $k_a = 57.7(500)^{-0.718} = 0.666$, $k_b = 1.24(40)^{-0.107} = 0.836$, $k_c = k_d = 1$ and $k_e = 0.814$, so

```math
S_e = 0.666 \times 0.836 \times 0.814 \times 250 = 113 \ \mathrm{MPa}
```

Less than half the specimen value remains, mostly because of the rough hot-rolled surface.

</details>

**Exercise 3.** The machined shaft of the example ($S_{ut} = 600$ MPa, $S_e = 192$ MPa, $a = 1398$ MPa, $b = -0.1437$) carries $\sigma_m = 150$ MPa and $\sigma_a = 200$ MPa. Is its life infinite? If not, estimate it with the Goodman correction.

<details>
<summary>Answer</summary>

The Goodman safety factor is $(200/192 + 150/600)^{-1} = 0.77 < 1$, so the life is finite. The equivalent fully reversed amplitude is

```math
\sigma_{ar} = \frac{200}{1 - 150/600} = 266.7 \ \mathrm{MPa}, \qquad N = \left(\frac{266.7}{1398}\right)^{1/(-0.1437)} = 1.02 \times 10^5 \ \mathrm{cycles}
```

The first-cycle yield check gives $S_y/(\sigma_a + \sigma_m) = 450/350 = 1.29$, so the part does not yield.

</details>

**Exercise 4.** For the block loading of the example (2000, 10 000 and 50 000 cycles at 300, 250 and 220 MPa per block), by what factor must all stresses be reduced to bring the life to 20 blocks?

<details>
<summary>Answer</summary>

On the Basquin line, $N \propto \sigma^{1/b}$, so scaling all amplitudes by $s$ multiplies every $N_i$ by $s^{1/b}$ and the damage by $s^{-1/b} = s^{6.96}$, provided every level stays above $S_e$. The life must rise from 4.23 to 20 blocks, so $s^{-6.96} = 4.23/20$, giving $s = (0.211)^{1/6.96} = 0.80$. The levels become 240, 200 and 176 MPa; the last is below $S_e = 192$ MPa, so it does no damage and the life is actually longer, about 44 blocks. A 20% reduction in stress multiplies the life by almost five on the Basquin line alone, and by ten here once the lowest level drops below the endurance limit, which is why small changes in stress concentration matter so much in fatigue.

</details>

**Exercise 5.** For the cracked plate of the fracture-mechanics section ($C = 6.9 \times 10^{-12}$, $m = 3$, $Y = 1.12$, $K_{Ic} = 60$ MPa$`\sqrt{\mathrm{m}}`$, $a_i = 1$ mm, $\Delta\sigma = 200$ MPa at $R = 0$), find the life if the stress range is halved. Why is the factor larger than $2^3 = 8$?

<details>
<summary>Answer</summary>

With $\sigma_{\max} = 100$ MPa, the critical depth is $a_f = (1/\pi)(60/112)^2 = 91.4$ mm (assuming the plate is large enough), and

```math
N_f = \frac{a_f^{-1/2} - a_i^{-1/2}}{C(1.12 \times 100\sqrt{\pi})^3(-1/2)} = 1.05 \times 10^6 \ \mathrm{cycles}
```

against $1.16 \times 10^5$ at 200 MPa, a factor of 9.1. The Paris law alone gives a factor of $2^m = 8$ for the same crack-size interval, and the lower maximum stress also raises the critical crack size, adding cycles at the end of the life. The extra cycles are few because the crack grows fast once it is large.

</details>

## References

- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
- Stephens, R. I., Fatemi, A., Stephens, R. R., and Fuchs, H. O., *Metal Fatigue in Engineering*, 2nd ed., Wiley, 2000.
- Dowling, N. E., *Mechanical Behavior of Materials*, 4th ed., Pearson, 2013.
- Paris, P., and Erdogan, F., "A critical analysis of crack propagation laws", *Journal of Basic Engineering*, 85(4), 528–533, 1963.
- Miner, M. A., "Cumulative damage in fatigue", *Journal of Applied Mechanics*, 12(3), A159–A164, 1945.
- ASTM E1049-85 (Reapproved 2017), *Standard Practices for Cycle Counting in Fatigue Analysis*, ASTM International.
- Barsom, J. M., and Rolfe, S. T., *Fracture and Fatigue Control in Structures*, 3rd ed., ASTM, 1999.
- CEN, *Eurocode 3: Design of Steel Structures, Part 1-9: Fatigue*, EN 1993-1-9:2005.
- Blevins, R. D., *Flow-Induced Vibration*, 2nd ed., Van Nostrand Reinhold, 1990.
