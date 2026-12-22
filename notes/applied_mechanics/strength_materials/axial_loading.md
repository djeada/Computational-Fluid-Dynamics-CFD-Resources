# Axial Loading

A steel cable hangs a thousand metres down a mine shaft. Nothing is attached to it yet. How far has it stretched under its own weight, and how close is it to breaking?

A cable, a tie rod, a bolt, a truss member and a short column have in common that the force acts along their axis. This is the simplest way to load a body, and it already shows the three ideas on which all of structural mechanics rests: equilibrium gives forces, the material turns forces into stretch, and the stretches of the parts have to fit together. The third idea allows us to solve problems for which equilibrium alone is not enough.

## Force, Stress, Stretch

Cut the cable at a depth $y$. The part below, of length $L - y$, hangs on the cut, so the force there is the weight below it, $N = \rho gA(L - y)$. Dividing by the area removes $A$:

$$
\sigma = \frac{N}{A} = \rho g(L - y)
$$

The stress is zero at the lower end and largest at the winch. For steel with $\rho = 7850$ kg/m³ it is $7850\times9.81\times1000 = 77$ MPa. A thicker cable has the same stress, since it is heavier in proportion.

In general the internal force $N(x)$ of a bar, positive in tension, is found by cutting it and balancing one of the parts. It jumps wherever a force is applied and changes gradually where weight or friction acts along the bar.

Now the stretch. By [Hooke's law](./stress_strain.md#hookes-law) a piece of length $dx$ becomes longer by $`\sigma\,dx/E`$, and the changes add up:

```math
\delta = \int_0^L \frac{N}{EA}\, dx
```

For the cable with $E = 200$ GPa,

```math
\delta = \int_0^L \frac{\rho g(L - y)}{E}\,
dy = \frac{\rho gL^2}{2E} = \frac{7850\times9.81\times10^6}{4\times10^{11}} = 0.19\ \text{m}
```

![Stress and displacement along a hanging cable, empty and with a load at the end](../../../scripts/algorithms/materials_axial_bar_fem/materials_hanging_cable.png)

The orange lines show the same cable, with 500 mm² of steel, carrying 40 kN at its end. The payload adds 80 MPa everywhere, and the stretch grows to 0.59 m. This softness is noticeable. When twenty miners of 80 kg leave the cage at the bottom, the load falls by 15.7 kN and the cage rises by 16 cm. (Real wire ropes are softer than solid steel because their strands tighten; their effective modulus is given by the manufacturer.)

If the bar consists of pieces with constant force and section, the integral is a sum:

$$
\delta = \sum_i \frac{N_iL_i}{E_iA_i}
$$

Each piece behaves as a spring. Its **stiffness** is $k = EA/L$, its **flexibility** $f = L/(EA)$. Pieces in a row add their flexibilities, pieces side by side their stiffnesses.

### A Tapered Bar

A flat steel bar is 1 m long and 10 mm thick. Its width falls from $w_0 = 60$ mm to $w_1 = 20$ mm at the end, where 20 kN pull. The average width is 40 mm. May we calculate with it? The integral gives

$$
\delta = \frac{PL}{Et(w_0 - w_1)}\ln
\frac{w_0}{w_1} = \frac{20000\times1000}{200000\times10\times40}\ln 3 = 0.275\ \text{mm}
$$

A bar of the average width stretches by 0.250 mm, 9% less. The thin end contributes more than the thick end saves. If the bar is divided into four straight pieces, each with its own average width, the sum is 0.272 mm, and the error has dropped below 1%. This is a [finite element](../../numerical/fem/intro.md) calculation in its simplest form.

## Statically Indeterminate Bars

Now fix the bar at both ends. A steel piece (0.4 m, 600 mm²) and an aluminium piece (0.3 m, 900 mm²) are joined at B and held between two walls. A force $P = 60$ kN pushes the joint towards the aluminium. How much of it does each wall take?

Equilibrium says that the wall forces add up to 60 kN, and nothing more. There are two unknowns and one equation. A structure with this property is called **statically indeterminate**. The missing equation is geometric: the walls do not move, so whatever the steel gains in length the aluminium has to lose.

Let $N_1$ be the force in the steel. Behind the joint it is $N_2 = N_1 - P$. The flexibilities are

$$
f_1 = \frac{0.4}{200\times10^9\times600\times10^{-6}} = 3.33\times10^{-9}\ \text{m/N},
\qquad
f_2 = \frac{0.3}{70\times10^9\times900\times10^{-6}} = 4.76\times10^{-9}\ \text{m/N}
$$

Zero total stretch means $N_1f_1 + (N_1 - P)f_2 = 0$, hence

```math
N_1 = P\, \frac{f_2}{f_1 + f_2} = 60\times \frac{4.76}{8.10} = 35.3\ \text{kN},
\qquad N_2 = -24.7\ \text{kN}
```

The steel is pulled and carries more than half of the load, because it is stiffer. This is the general rule for indeterminate structures: **stiffness attracts force**. Strengthening a member by making it thicker also makes it stiffer, so it receives more load than before.

### And If It Gets Warm?

Heat the bar by 30 K. Unrestrained, the steel would grow by $12\times10^{-6}\times30\times0.4 = 0.144$ mm and the aluminium by $23\times10^{-6}\times30\times0.3 = 0.207$ mm. The walls do not allow it, and a compressive force must take back the sum of 0.351 mm:

$$
N_T = -\frac{0.351\times10^{-3}}{8.10\times10^{-9}} = -43.4\ \text{kN}
$$

Since everything is linear, the two effects are simply added: $N_1 = 35.3 - 43.4 = -8.1$ kN and $N_2 = -24.7 - 43.4 = -68.1$ kN. The stresses are $-13.4$ MPa in the steel and $-75.6$ MPa in the aluminium.

![The bar between walls with the stresses and displacements from force, heating and both, and the error for the tapered bar](../../../scripts/algorithms/materials_axial_bar_fem/materials_axial_bar_fem.png)

Look at the lower left panel. Heating changes the forces more than the 60 kN load does in either piece, but it hardly moves the joint, only by half a micrometre. Large stress without visible deformation is typical of temperature, and it is why such stresses are easily overlooked.

The recipe is the same for all indeterminate structures. Write equilibrium with the unknown forces. Express the stretch of each part, $`N_iL_i/(E_iA_i) + \alpha_i\,\Delta T\,L_i`$. Demand that the parts fit. Solve.

For a bar of one material between rigid walls the length and area drop out, and $`\sigma = -E\alpha\,\Delta T`$. For steel this is 2.4 MPa per kelvin. Continuously welded rails live with it. They are laid at a moderate temperature, so that on hot days the compression stays small enough for the track not to [buckle](./buckling.md) sideways, and on cold days the tension does not break them. Bridges and pipelines instead get a gap or a bend that takes up the motion.

### Side by Side

A steel tube (60 mm outside, 50 mm inside) is filled with concrete and compressed by 200 kN through stiff end plates. Both materials are shortened by the same amount, so each takes a share in proportion to $EA$. With $E_s = 200$ GPa and $E_c = 25$ GPa:

- steel: $EA = 200\times863.9 = 172.8\times10^3$ kN, which gets $172.8/221.9 \times 200 = 155.8$ kN, or 180 MPa;
- concrete: $EA = 25\times1963.5 = 49.1\times10^3$ kN, which gets 44.2 kN, or 22.5 MPa.

The concrete fills two thirds of the section and carries a fifth of the load. The stresses are in the ratio of the moduli, 8 to 1. Reinforced concrete columns are calculated in the same way, with one complication. Concrete creeps, so over the years the load migrates to the steel.

## How Local Is Local?

The formula $\sigma = N/A$ assumes that the stress is spread evenly over the section. Near a bolt, a clamp or a sudden step it is not. How far does the disturbance reach?

**Saint-Venant's principle** answers: about as far as the body is wide. If one way of applying a force is replaced by another with the same resultant, the stresses change only within roughly one width of the place. The plate with a hole in [Stress and Strain](./stress_strain.md#stress-concentration) shows the decay. The stress next to the hole is three times the distant one, one radius further it is 22% above it, and four radii from the edge 2%.

This is a licence to be careless in the right places. A model of a bridge member needs no bolts if the question is how much the member stretches. It also says where to glue a strain gauge: a few widths away from the grips. There is a warning attached, too. Thin-walled open sections and strongly anisotropic materials carry disturbances much further.

### Stress Concentration in a Finite Plate

At the disturbance itself the peak has to be known. It is expressed through a factor $K_t$ on the **net** stress, the force divided by the area that remains beside the hole. For a central hole of diameter $d$ in a plate of width $w$, a convenient fit due to Heywood is

$$
K_t = 2 + \left(1 - \frac{d}{w}\right)^3
$$

It gives Kirsch's 3 for a very small hole and tends to 2 for a very large one.

A plate 50 mm wide and 10 mm thick with a 10 mm hole carries 20 kN. The net area is $40\times10 = 400$ mm² and the net stress 50 MPa. With $d/w = 0.2$ the factor is $2 + 0.8^3 = 2.51$, and the peak 126 MPa. Charts always say whether $K_t$ refers to the net or to the full section. Confusing them here would be an error of 25%.

## Energy, and a Falling Weight

Stretching a bar slowly from zero to $\delta$ takes the work $\frac12P\delta$, half the product because the force grows with the stretch. It is stored as **strain energy**

```math
U = \int_0^L \frac{N^2}{2EA}\, dx
```

In the bar between the walls (force alone) this is 3.53 J, and $\frac12\times60000\times0.1176\times10^{-3}$ gives the same. Castigliano's theorem, $\delta = \partial U/\partial P$, turns the energy into a method for finding displacements in trusses and frames.

Energy also gives an estimate for impact. A mass of 10 kg slides down a steel rod, 2 m long and 20 mm thick, falls through $h = 50$ mm and hits a collar at its lower end. If the rod had no mass, all of the potential energy would go into stretching it:

```math
mg(h + \delta) = \frac12k\delta^2
\quad\Longrightarrow\quad
\delta = \delta_{st}\left(1 + \sqrt{1 + \frac{2h}{\delta_{st}}}\right),
\qquad \delta_{st} = \frac{mg}{k}
```

At rest the weight stretches the rod by $`\delta_{st} = 3.1\ \mu`$m, with a stress of 0.31 MPa. The bracket is 180, so the impact produces 56 MPa. Even with $h = 0$, a weight placed on the collar and suddenly released, the bracket is 2: sudden loads count double.

Is the estimate safe? It is often said to be, because the rod's own mass takes up some of the energy. A calculation with the mass of the rod included shows the opposite.

![Stress at the upper end of the rod after the impact, with jumps when the wave arrives, against the energy estimate](../../../scripts/algorithms/materials_axial_bar_fem/materials_rod_impact.png)

The rod does not notice the impact everywhere at once. A stress wave of $`v\sqrt{E\rho} = 0.99\times\sqrt{200\times10^9\times7850} = 39`$ MPa travels upward at 5000 m/s. At the fixed end it is reflected and doubles. After another round trip the reflections pile up to 108 MPa, nearly twice the energy estimate. The simple formula is good if the falling mass is many times heavier than the rod. Here the ratio is only 2. In practice a rubber washer or a yielding collar blunts the wave, but one should not rely on the formula being conservative.

## What Was Assumed

The bar is straight, the force passes through the centroid of the section, and the stress stays below the yield strength. An eccentric force also bends the bar ([Combined Loading](./combined_loading.md)). In compression the bar must be short: if its length exceeds some twenty times its radius of gyration, buckling has to be checked. Walls are never perfectly rigid, so thermal stresses calculated with rigid walls are upper limits.

## Related Scripts

- [Axial Bar Finite Elements](../../../scripts/algorithms/materials_axial_bar_fem/): solves statically indeterminate axial bars with two-node finite elements and checks them against the hand solution from equilibrium and compatibility.
- [Kirsch Stress Field Around a Hole](../../../scripts/plots/materials_kirsch_hole/): plots the closed-form Kirsch stress field around a circular hole in a plate under uniaxial tension and shows the stress concentration factor of 3 at the hole edge.

## Exercises

**Exercise 1.** A steel bar ($E = 200$ GPa) is fixed at A. Segment AB is 1 m long with $A = 400$ mm²; segment BC is 0.5 m long with $A = 200$ mm². A 50 kN force pulls to the right (away from A) at B, and a 20 kN force pushes to the left at C. Find the internal force in each segment and the displacement of C.

<details>
<summary>Answer</summary>

Cutting each segment and keeping the part towards the free end:

- BC carries only the load at C: $N_{BC} = -20$ kN (compression).
- AB carries both loads: $N_{AB} = 50 - 20 = 30$ kN (tension).

```math
\delta_C = \frac{30\,000 \times 1000}{400 \times 200\,000} + \frac{-20\,000 \times 500}{200 \times 200\,000} = 0.375 - 0.250 = 0.125 \text{ mm}
```

C moves 0.125 mm to the right.

</details>

**Exercise 2.** An aluminium bar 0.5 m long ($E = 70$ GPa, $`\alpha = 23\times10^{-6}`$ per kelvin) lies between two rigid walls and is heated by 60 K. Find the stress if it fits exactly, and if there was a gap of 0.2 mm.

<details>
<summary>Answer</summary>

Exact fit: $\sigma = -70000\times23\times10^{-6}\times60 = -96.6$ MPa. With the gap, the free expansion of $23\times10^{-6}\times60\times500 = 0.69$ mm is hindered by only 0.49 mm, and $\sigma = -70000\times0.49/500 = -68.6$ MPa. A gap of the thickness of two sheets of paper removes 29% of the stress.

</details>

**Exercise 3.** For the concrete-filled steel tube above, what axial load makes the steel reach its yield stress of 250 MPa? What is the concrete stress at that load, and is it likely to be acceptable?

<details>
<summary>Answer</summary>

Both materials share the strain $\varepsilon = \sigma_s/E_s = 1.25 \times 10^{-3}$, so

```math
P = \varepsilon\,(A_sE_s + A_cE_c) = 1.25 \times 10^{-3} \times (863.9 \times 200\,000 + 1963.5 \times 25\,000) = 277 \text{ kN}
```

The concrete stress is $\sigma_c = E_c\varepsilon = 31.3$ MPa, close to or above the compressive strength of ordinary concrete (see [Mechanical Properties of Materials](material_properties.md)), so the concrete may govern before the steel yields. Confinement by the tube raises the concrete's effective strength, which is one reason such columns perform well.

</details>

**Exercise 4.** The plate with a hole above ($w = 50$ mm, $t = 10$ mm, $d = 10$ mm) is made of a steel whose allowable peak stress is 180 MPa. What is the largest axial load? Why do designers often ignore $K_t$ for a single static load on a ductile plate, but never for fatigue?

<details>
<summary>Answer</summary>

With $K_t = 2.51$,

```math
P_{\max} = \frac{\sigma_{\mathrm{allow}}A_{\mathrm{net}}}{K_t} = \frac{180 \times 400}{2.51} = 28.7 \text{ kN}
```

Under a single static load a ductile material yields locally at the hole edge and redistributes the stress across the net section, so the net-section stress $P/A_{\mathrm{net}}$ governs failure. Under cyclic loading, fatigue cracks start at the stress peak, so the concentration (through the fatigue factor $K_f$) directly shortens the life; see [Fatigue](fatigue.md).

</details>

**Exercise 5.** How long may a steel cable be before it breaks under its own weight, if its strength is 1770 MPa? Would a thicker cable help? What shape would?

<details>
<summary>Answer</summary>

$L = \sigma/(\rho g) = 1770\times10^6/(7850\times9.81) = 23.0$ km, whatever the thickness. This breaking length measures the strength of a material against its own weight. A cable that is thicker at the top does better. For equal stress everywhere, the area must satisfy $dA/dy = -\rho gA/\sigma$ with $y$ measured downward, so it grows exponentially towards the top. Very deep hoists and deep-sea cables use stepped versions of this.

</details>

## References

- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Hibbeler, R. C., *Mechanics of Materials*, 10th ed., Pearson, 2017.
- Beer, F. P., Johnston, E. R., DeWolf, J. T., and Mazurek, D. F., *Mechanics of Materials*, 7th ed., McGraw-Hill Education, 2015.
- Timoshenko, S. P., and Goodier, J. N., *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970.
- Pilkey, W. D., and Pilkey, D. F., *Peterson's Stress Concentration Factors*, 3rd ed., Wiley, 2008.
- Heywood, R. B., *Designing by Photoelasticity*, Chapman and Hall, 1952.
