# Mechanical Properties of Materials

Bend a paper clip a little and it springs back. Bend it further and it stays bent. Bend the same spot again and you will notice that it has become harder. Do the same with a glass rod, and it breaks without any warning.

These few experiments contain most of what an engineer has to know about a material: how stiff it is, when it begins to deform for good, how much deformation it survives, and how much it can take before it breaks. The rest of this note turns them into numbers that can be put into a calculation, and shows how to choose a material with them. Stress and strain themselves are introduced in [Stress and Strain](./stress_strain.md).

## The Tensile Test

A round bar with a thinner middle part is clamped into a machine and slowly pulled apart. The machine records the force $P$, and a gauge records the change $\Delta L$ of a marked length $L_0$. Divide by the original dimensions and the size of the bar drops out:

$$
\sigma_e = \frac{P}{A_0},
\qquad \varepsilon_e = \frac{\Delta L}{L_0}
$$

These are the **engineering** stress and strain.

![Stress-strain curves of a ductile and a brittle model material, for the whole test and for the first 0.8 percent](../../../scripts/plots/materials_stress_strain_curves/materials_stress_strain_curves.png)

The curves are computed from a model, not measured, with values typical of a structural steel (blue) and a brittle material (violet). Begin with the right panel, which magnifies the start of the test.

**Elastic.** At first the stress is proportional to the strain, $\sigma = E\varepsilon$, and everything springs back when the load is removed. The slope is **Young's modulus** $E$, here 200 GPa.

**Yielding.** Then the curve bends over. Beyond this point part of the strain remains. Where exactly does it happen? In most metals the transition is gradual, so one agrees on a convention: the **yield strength** is the stress that leaves a permanent strain of 0.2%. Shift the elastic line by $0.002$ and read off where it meets the curve, here at 350 MPa. Only annealed low-carbon steels show a distinct yield point, followed by a plateau.

**Hardening.** The stress continues to rise, although much more slowly. Deformation makes the metal stronger, as in the paper clip.

**Necking.** The curve reaches a maximum, the **ultimate tensile strength**, 516 MPa in the model. After that the bar no longer stretches evenly. One spot becomes thinner, a neck forms, and the bar breaks there.

The violet material does none of this. It follows its straight line to 300 MPa and breaks at a strain of 0.25%. Glass, ceramics, concrete and grey cast iron are brittle in tension. In compression, where cracks are pressed shut, they are many times stronger.

The model for the blue curve is that of Ramberg and Osgood. It adds an elastic and a plastic strain,

$$
\varepsilon = \frac{\sigma}{E} + 0.002\left(\frac{\sigma}{\sigma_{0.2}}\right)^n
$$

with $n = 8$. At $\sigma = \sigma_{0.2}$ the plastic part is exactly 0.002, as the convention demands.

### Why a Neck Forms

The engineering stress falls near the end. Does the material become weaker? No. The force was divided by the original area, but the bar has become thinner. The **true stress** and **true strain** use the current dimensions:

$$
\sigma_t = \frac{P}{A},
\qquad \varepsilon_t = \int_{L_0}^{L} \frac{dL}{L} = \ln \frac{L}{L_0}
$$

Plastic deformation leaves the volume unchanged, $AL = A_0L_0$. As long as the bar deforms evenly this gives

$$
\sigma_t = \sigma_e(1 + \varepsilon_e),
\qquad \varepsilon_t = \ln(1 + \varepsilon_e)
$$

At 1% strain the difference is 1%, and for elastic calculations it can be forgotten. The orange curve in the first figure shows it at larger strains: the true stress never stops rising.

Now the neck can be explained. The force $P = \sigma_tA$ is a product in which one factor grows and the other shrinks. By constant volume, $dA/A = -d\varepsilon_t$, so the force stops growing when

```math
dP = A\, d\sigma_t + \sigma_t\, dA = 0 \quad\Longrightarrow\quad
\frac{d\sigma_t}{d\varepsilon_t} = \sigma_t
```

This is the condition of Considère. Before it is met, a spot that happens to be thinner hardens enough to carry the load, and its neighbours have to stretch instead. After it, the thin spot loses area faster than it gains strength. It gets all further deformation, and the neck runs away.

![Force as the product of rising true stress and shrinking area, and the crossing of true stress and hardening rate](../../../scripts/plots/materials_stress_strain_curves/materials_necking.png)

For the model the two curves in the right panel cross at a true strain of 0.128 (an engineering strain of 0.136) and a true stress of 587 MPa. Hardening is therefore not only about strength. A metal that hardens strongly can be drawn into deep shapes without tearing, because the necks come late. For the common fit of Hollomon, $`\sigma_t = K\varepsilon_t^{\,n_H}`$ the condition gives a strikingly simple result: the neck begins at $\varepsilon_t = n_H$.

In the neck itself the formulas above no longer hold. The stress there is three-dimensional, and $P/A$ overestimates the resistance of the metal.

### An Evaluation

A steel bar with $d_0 = 12.5$ mm and $L_0 = 50$ mm yields at 38 kN, carries at most 58 kN, and after breaking has a length of 63 mm and a neck of 8.5 mm diameter.

- Initial area: $A_0 = \pi(12.5)^2/4 = 122.7$ mm².
- Yield strength: $38000/122.7 = 310$ MPa. Ultimate strength: $58000/122.7 = 473$ MPa.
- Elongation: $`13/50 = 26\%`$.
- Area of the neck: $56.7$ mm², a reduction by $`53.8\%`$.

The last two measure **ductility**. The elongation mixes the even stretching with the local neck, so it depends on the length $L_0$ and must be quoted with it. The reduction of area does not. It tells what the metal endured at the break, a true strain of $\ln(122.7/56.7) = 0.77$, three times the elongation.

Ductility is not used in any stress formula, and yet nobody builds a bridge without it. A ductile part yields locally where the calculation missed something, warns by visible deformation, and absorbs energy in an accident.

## Strong, Stiff and Tough Are Three Different Things

**Stiffness** comes from the bonds between the atoms. Alloying and heat treatment hardly change it: all steels lie at about 200 to 210 GPa. If a steel beam sags too much, a stronger and more expensive steel will not help.

**Strength** depends on how easily the crystal planes slip, and this can be hindered by alloying, cold work and heat treatment. The yield strength of steels ranges from below 200 to above 1500 MPa.

**Toughness** is the energy needed to break the material. In the tensile test it is the area under the curve. The model steel absorbs 145 MJ per cubic metre, the brittle material $\frac12(300)(0.0025) = 0.375$ MJ, nearly 400 times less, at more than half the strength. The recoverable part of the energy is the small triangle in the right panel, the **resilience**

$$
u_r = \frac{\sigma_Y^2}{2E} = \frac{350^2}{2\times200000} = 0.31\ \text{MJ/m}^3
$$

It decides how much energy a spring can store.

Real parts contain cracks, and for them a different measure is needed. The **fracture toughness** $K_{Ic}$ gives the stress at which a crack of depth $a$ begins to run: $\sigma = K_{Ic}/(Y\sqrt{\pi a})$, where $Y \approx 1.1$ for a small crack at an edge. Typical values are 50 to 150 MPa$`\sqrt{\text{m}}`$ for structural steels and below 1 for window glass. With a scratch of 0.1 mm, glass of $`K_{Ic} = 0.75`$ MPa$`\sqrt{\text{m}}`$ breaks at $0.75/(1.12\sqrt{\pi\times10^{-4}}) = 38$ MPa. In the same steel plate a scratch of this size would not matter at all.

**Hardness** is the resistance to a small ball or diamond pressed into the surface. It takes a minute, leaves only a small mark and correlates with strength, because the indentation is plastic flow. For steels the ultimate strength in MPa is about 3.45 times the Brinell hardness, so a reading of 200 suggests 690 MPa.

## Typical Values

| Material | $E$ (GPa) | $\nu$ | Yield (MPa) | Ultimate (MPa) | Elongation (%) | Density (kg/m³) | $\alpha$ ($10^{-6}$/K) |
| --- | --: | --: | --: | --: | --: | --: | --: |
| Structural steel S355 | 210 | 0.30 | 355 | 470–630 | ≥ 22 | 7850 | 12 |
| Aluminium 6061-T6 | 69 | 0.33 | 276 | 310 | 12 | 2700 | 23.6 |
| Titanium Ti-6Al-4V, annealed | 114 | 0.34 | 830 | 900 | 14 | 4430 | 8.6 |
| Concrete C30/37 | 33 | 0.2 | 30 in compression | 2.9 in tension | – | 2400 | 10 |
| Carbon–epoxy, along the fibres | 130–180 | 0.3 | – | 1500–2000 | 1–1.5 | 1550–1600 | about 0 |

These are typical values at room temperature, for orientation and exercises. A design needs the minimum values guaranteed for the actual product and thickness. For S355 the table lists such a minimum, valid up to 16 mm; thicker plates have less. The concrete values are the characteristic compressive strength and the mean tensile strength and modulus of Eurocode 2. Across its fibres, carbon–epoxy has less than a tenth of the stiffness and strength listed.

## The Lightest Material for the Job

Which material makes the lightest part? Not simply the strongest, nor the lightest. Take a rod of given length $L$ that must not stretch more than a given amount, so its stiffness $k = EA/L$ is fixed. The required area is $A = kL/E$ and the mass

```math
m = \rho AL = kL^2\, \frac{\rho}{E}
```

The first factors are given by the task, the last belongs to the material. The best one has the largest $E/\rho$.

For a beam the answer changes. A square section of side $b$ has the bending stiffness $EI = Eb^4/12$. If $EI$ is fixed, the area is $`b^2 = \sqrt{12\,EI/E}`$, and the mass is proportional to $\rho/\sqrt E$. For a wide plate, where only the thickness is free, it is $\rho/E^{1/3}$. A light material may be made thicker, and thickness counts more in bending than modulus.

![Young's modulus against density with lines of equal tie, beam and panel mass through steel](../../../scripts/plots/materials_stress_strain_curves/materials_ashby_chart.png)

Ashby's idea was to plot this on logarithmic axes, where materials of equal merit lie on straight lines, of slope 1 for the tie, 2 for the beam and 3 for the plate. The three lines are drawn through steel. Whatever lies to the left of a line gives a lighter part than steel.

|  | $E/\rho$ (tie) | $E^{1/2}/\rho$ (beam) | $E^{1/3}/\rho$ (plate) |
| --- | --: | --: | --: |
| Steel | 26.8 | 1.85 | 0.76 |
| Aluminium | 25.6 | 3.08 | 1.52 |
| Titanium | 25.7 | 2.41 | 1.09 |
| Carbon–epoxy | 84.4 | 7.26 | 3.21 |
| Softwood, along the grain | 26.2 | 7.90 | 5.30 |

(GPa and t/m³; 135 GPa for carbon–epoxy, and 11 GPa and 0.42 t/m³ for softwood of class C24.) As ties, steel, aluminium, titanium and wood are practically equal, which is a remarkable coincidence. As beams, they are not. An aluminium beam as stiff as a steel one has 60% of its mass, and a wooden one 23%. This is why floors are made of joists and why early aircraft were made of spruce.

If the strength is prescribed instead of the stiffness, the same reasoning gives $\sigma_Y/\rho$ for ties, $\sigma_Y^{2/3}/\rho$ for beams and $\sigma_Y^{1/2}/\rho$ for plates. And if the price per kilogram $c$ counts, $\rho$ is replaced by $c\rho$, which brings steel and concrete back.

## When the Table Is Not Enough

The values above hold for slow loading at room temperature. Three things can change them.

**Cold.** Below a certain temperature the ferritic steels used for buildings and ships lose their toughness and break almost like glass. The transition is found by breaking notched bars with a pendulum (the Charpy test) at several temperatures. The steel S355J2 is guaranteed to absorb 27 J at $-20$ °C. Aluminium, copper and austenitic stainless steel have no such transition, so tanks for liquid gases are made of them.

**Speed.** Metals resist more when they are deformed fast. For mild steel the formula of Cowper and Symonds,

$$
\frac{\sigma_{dyn}}{\sigma_{stat}} = 1 + \left(\frac{\dot\varepsilon}{D}\right)^{1/q},
\qquad D = 40.4\ \text{s}^{-1},
\qquad q = 5
$$

doubles the yield stress at a strain rate of 40 per second, which occurs in a car crash. Even an ordinary tensile test at $10^{-3}$ per second reads 12% more than infinitely slow loading would (left panel below).

![Rate factor of mild steel, and stress relaxation at constant strain for three creep exponents](../../../scripts/plots/materials_stress_strain_curves/materials_rate_and_relaxation.png)

**Heat and time.** Above roughly 0.3 to 0.4 of the melting temperature, in kelvin, a metal under constant stress keeps deforming. This is **creep**. After a short start it settles to a steady rate that grows with stress and temperature,

$$
\dot\varepsilon = A\sigma^n e^{-Q/(RT)}
$$

where $n$ is typically 3 to 8, $Q$ is an activation energy and $R = 8.314$ J/(mol K). For aluminium the range begins at about 100 °C, for lead at room temperature, and turbine blades live in it permanently.

Creep ends in rupture. Larson and Miller found that rupture times $t_r$ measured at different temperatures $T$ but the same stress fall together if plotted against the parameter $\mathrm{LMP} = T(C + \log_{10}t_r)$, with $t_r$ in hours and $C \approx 20$. A hot test of a few hundred hours can thus stand in for years at a lower temperature, within limits.

A bolt in a hot flange shows another consequence. Its length is fixed, so the total strain is constant. As creep strain accumulates, elastic strain must disappear, and with it the stress. With the law $\dot\varepsilon = B\sigma^n$, the condition $\dot\sigma/E + B\sigma^n = 0$ integrates to

```math
\frac{\sigma}{\sigma_0} = \left[1 + (n - 1)\,EB\sigma_0^{\,n-1}\,t\right]^{-1/(n-1)}
```

The right panel shows the result. A high exponent makes the loss fast at the beginning and very slow later, because creep nearly stops once the stress has dropped. In practice this means that a hot bolt should be tightened again after the first hours.

## Related Scripts

- [Stress-Strain Curves](../../../scripts/plots/materials_stress_strain_curves/): draws model engineering and true stress–strain curves of a ductile and a brittle material.

## Exercises

**Exercise 1.** In the tensile test above, the engineering strain at maximum load is 0.18. Find the true stress and true strain at that point. Using the Considère condition for a Hollomon material, estimate the hardening exponent.

<details>
<summary>Answer</summary>

```math
\sigma_t = \sigma_e(1 + \varepsilon_e) = 472.6 \times 1.18 = 558 \text{ MPa},
\quad \varepsilon_t = \ln 1.18 = 0.166
```

Necking starts at maximum load, where $\varepsilon_t = n_H$, so $n_H \approx 0.17$, within the typical range.

</details>

**Exercise 2.** Compare the modulus of resilience of S355 steel and of 6061-T6 aluminium from the property table, per unit volume and per unit mass. Which makes the lighter spring of the two?

<details>
<summary>Answer</summary>

- Steel: $`u_r = 355^2/(2 \times 210\,000) = 0.300`$ MPa $= 300$ kJ/m³, or 38 J/kg.
- Aluminium: $`u_r = 276^2/(2 \times 69\,000) = 0.552`$ MPa $= 552$ kJ/m³, or 204 J/kg.

The aluminium stores 1.8 times more elastic energy per volume and 5.3 times more per mass, because of its lower modulus and density. Real springs use spring steels with $\sigma_Y$ above 1000 MPa, since the yield strength enters squared.

</details>

**Exercise 3.** A plate of steel is to be replaced by an aluminium plate of the same width, length and bending stiffness. By what factor must the thickness grow, and how does the mass change?

<details>
<summary>Answer</summary>

The bending stiffness is proportional to $Et^3$, so $t_{al}/t_{st} = (210/69)^{1/3} = 1.45$. The mass ratio is $1.45\times2.70/7.85 = 0.50$, the ratio of the indices $0.76/1.52$. Half the mass, for 45% more thickness.

</details>

**Exercise 4.** For an alloy at 100 MPa the Larson–Miller parameter at rupture is $\mathrm{LMP} = 2.0 \times 10^4$ (with $T$ in K, $t_r$ in hours and $C = 20$). Estimate the rupture life at 900 K and at 850 K.

<details>
<summary>Answer</summary>

$\log_{10} t_r = \mathrm{LMP}/T - C$.

- At 900 K: $\log_{10} t_r = 22.22 - 20 = 2.22$, so $t_r \approx 170$ h.
- At 850 K: $\log_{10} t_r = 23.53 - 20 = 3.53$, so $t_r \approx 3400$ h.

A 50 K reduction in temperature extends the life twenty times.

</details>

**Exercise 5.** A steel creeps with activation energy $Q = 250$ kJ/mol and stress exponent $n = 5$. By what factor does the secondary creep rate increase if (a) the temperature rises from 800 K to 850 K, or (b) the stress rises by 20%?

<details>
<summary>Answer</summary>

(a)

```math
\frac{\dot{\varepsilon}_{850}}{\dot{\varepsilon}_{800}} = \exp\left[\frac{Q}{R}\left(\frac{1}{800} - \frac{1}{850}\right)\right] = \exp\left[\frac{250\,000}{8.314} \times 7.35 \times 10^{-5}\right] = 9.1
```

(b) $1.2^5 = 2.49$.

A 50 K rise matters more than a 20% stress increase, which is why creep design is dominated by temperature control.

</details>

## References

- Callister, W. D., and Rethwisch, D. G., *Materials Science and Engineering: An Introduction*, 10th ed., Wiley, 2018.
- Ashby, M. F., *Materials Selection in Mechanical Design*, 5th ed., Butterworth-Heinemann, 2017.
- Dowling, N. E., *Mechanical Behavior of Materials*, 4th ed., Pearson, 2013.
- Jones, N., *Structural Impact*, 2nd ed., Cambridge University Press, 2012.
- Ramberg, W., and Osgood, W. R., "Description of stress–strain curves by three parameters", NACA Technical Note 902, 1943.
- EN 1992-1-1:2004, *Eurocode 2: Design of concrete structures, Part 1-1: General rules and rules for buildings*, CEN, 2004.
- EN 1993-1-1:2005, *Eurocode 3: Design of steel structures, Part 1-1: General rules and rules for buildings*, CEN, 2005.
- ISO 6892-1:2019, *Metallic materials: Tensile testing, Part 1: Method of test at room temperature*, ISO, 2019.
