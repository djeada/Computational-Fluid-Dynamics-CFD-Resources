# Torsion

Take the cardboard tube from a roll of kitchen paper and try to twist it. It hardly gives. Now cut it open along its length with scissors, from end to end, and twist again. It offers no resistance at all.

Nothing was removed. The length, the thickness and the amount of cardboard are the same as before. What did the cut change? The answer lies in how the shear stresses run through a cross-section, and it is the reason why drive shafts, aircraft wings and car bodies are closed tubes. We start with the round shaft, where the stresses can be found with elementary geometry, and come back to the slit tube at the end.

## The Round Shaft

Hold one end of a round bar and turn the other by an angle $\phi$. Draw a straight line along the surface beforehand and it becomes a helix. What happens inside?

Symmetry helps. Every direction from the axis is like every other, so a cross-section can only turn as a whole, like a coin in a stack, and radii stay straight. Look at a slice of length $dx$ whose far face has turned by $d\phi$ more than its near face. A fibre at the distance $\rho$ from the axis is displaced sideways by $`\rho\,d\phi`$ over the length $dx$, so it is tilted by the angle

```math
\gamma = \rho\, \frac{d\phi}{dx}
```

This is the shear strain. It is zero on the axis and grows in proportion to the radius. With the shear modulus $G$, the shear stress is $`\tau = G\gamma = G\rho\,\phi'`$.

The stresses on the cross-section must add up to the internal torque $T$. A small area $dA$ contributes the force $`\tau\,dA`$ with the lever arm $\rho$:

```math
T = \int_A \rho\,\tau\,dA = G\phi'\int_A \rho^2\,dA = GJ\phi',
\qquad J = \frac{\pi}{32}\left(d_o^4 - d_i^4\right)
```

$J$ is the **polar second moment of area**, here for a tube with outer and inner diameters $d_o$ and $d_i$. For a solid bar $d_i = 0$. Eliminating $G\phi'$ leaves the torsion formula, and integrating the twist rate gives the angle:

```math
\tau = \frac{T\rho}{J},
\qquad \phi = \int_0^L \frac{T}{GJ}\, dx
```

For a solid shaft the largest stress is $\tau_{\max} = 16T/(\pi d^3)$. The diameter enters with the third power in the strength and the fourth in the stiffness. A shaft that is 10% thicker is a third stronger and almost half as stiff again.

**By hand.** A steel shaft with $G = 80$ GPa has two parts. AB is 600 mm long and 40 mm thick and transmits 500 N m; BC is 400 mm long and 30 mm thick and transmits 200 N m. In newtons and millimetres,

```math
\phi = \frac{500\times10^3\times600}{80000\times2.513\times10^5} + \frac{200\times10^3\times400}{80000\times7.952\times10^4} = 0.0149 + 0.0126 = 0.0275\ \text{rad} = 1.58^\circ
```

The torques had to be converted to N mm. Mixing N m with millimetres is the usual way to be wrong by a factor of a thousand.

### Where the Material Works

![Shear stress in a solid shaft and a tube under the same torque, over the section and against the radius](../../../scripts/plots/materials_torsion_shear_distribution/materials_torsion_shear_distribution.png)

Both shafts in the figure carry 3 kN m. The solid one has a diameter of 60 mm, the tube 70 mm outside and 50 mm inside. In the right panel, compare the end points: the tube is less stressed, 60 against 71 MPa, although it has a third less material, 1885 against 2827 mm². The core of the solid shaft is nearly idle. It has little stress and a short lever arm, so its contribution shrinks with the square of the radius. A tube puts the same metal where it works.

This cannot be carried on forever. If the wall becomes very thin it wrinkles before it yields, as an empty drink can shows when twisted. That is a form of [buckling](./buckling.md).

### How Shafts Break

Shear stresses come in pairs: the stress that acts on the cross-section also acts on planes along the axis. Turned by $45^\circ$, this pure shear is a tension $\tau$ in one direction and a compression $\tau$ in the other ([Stress and Strain](./stress_strain.md#any-state-of-stress)).

Each material breaks where it is weakest. Mild steel is weak in shear and breaks straight across, leaving a flat face. Chalk is weak in tension and breaks along a $45^\circ$ helix. Try it with a piece of chalk. Wood is weak in shear along the grain and splits lengthwise. The three broken pieces show the state of stress without any calculation.

## Power

A shaft that turns with the angular velocity $\omega$ and transmits the torque $T$ transmits the power

$$
P = T\omega = \frac{2\pi nT}{60}
$$

with $n$ in revolutions per minute. A motor of 50 kW at 1500 rpm therefore delivers $T = 50000/157.1 = 318$ N m. With an allowable stress of 80 MPa (an assumed value; keyways and fatigue are to be covered by it) the diameter must be at least

$$
d = \left(\frac{16T}{\pi\tau_{allow}}\right)^{1/3} = \left(\frac{16\times318300}{\pi\times80}\right)^{1/3} = 27.3\ \text{mm}
$$

so 30 mm is chosen. The same power at a tenth of the speed needs ten times the torque and a shaft more than twice as thick. This is why speed is reduced as close to the driven machine as possible, and why the wheel axle of a truck is thicker than its drive shaft.

The strength is only one half of the check. Long shafts are often limited by their twist, as Exercise 2 shows. And a real shaft has keyways and shoulders with [stress concentrations](./stress_strain.md#stress-concentration) of about 1.5 to 3, and is bent by the forces on its gears. Bending and torsion together are treated in [Combined Loading](./combined_loading.md).

## Shafts Held at Both Ends

If both ends are fixed, two unknown reactions stand against one equation of equilibrium. As with [axial bars](./axial_loading.md#statically-indeterminate-bars), the geometry supplies the other: the total twist is zero.

Let a torque $T_0$ act at the distance $L_1$ from end A and $L_2$ from end B. The loaded section turns by the same angle seen from either side, $T_AL_1/(GJ) = T_BL_2/(GJ)$, and the reactions add up to $T_0$:

```math
T_A = T_0\, \frac{L_2}{L_1 + L_2},
\qquad T_B = T_0\, \frac{L_1}{L_1 + L_2}
```

The shorter part is stiffer and takes more. The same reasoning applies to a tube shrunk on a core. Both turn together, so they share the torque in proportion to $GJ$.

## Sections That Are Not Round

Twist a square eraser on which you have drawn a grid. The lines on its sides bend, and the ends bulge: some corners come forward, others go back. The cross-section does not stay plane, it **warps**. The argument of symmetry is gone, and with it the formula $\tau = T\rho/J$.

That formula would predict the largest stress at the corners, farthest from the axis. In truth the corner stress is zero. The reason is simple. A stress at the corner would have a component perpendicular to one of the free sides, and its partner would have to act on that side, where nothing touches the bar.

![Shear stress in a 50 by 25 mm bar with the lines along which it runs, and its growth from the centre toward both sides](../../../scripts/plots/materials_torsion_shear_distribution/materials_torsion_rectangle.png)

The figure shows the exact solution, due to Saint-Venant, for a bar of 50 by 25 mm under 500 N m. The stress runs round the section parallel to the edges and dies out at the corners. Its peak, 65 MPa, sits at the middle of the *long* sides, the points of the boundary nearest to the axis. At the middle of the short sides it is 52 MPa. The round formula would have given 43 MPa, in the wrong place.

For a rectangle with long side $a$ and short side $b$ the results are collected in two coefficients:

$$
\tau_{\max} = \frac{T}{\alpha ab^2},
\qquad \frac{d\phi}{dx} = \frac{T}{\beta Gab^3}
$$

| $a/b$ | 1 | 1.5 | 2 | 3 | 4 | 6 | 10 | $\infty$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $\alpha$ | 0.208 | 0.231 | 0.246 | 0.267 | 0.282 | 0.298 | 0.312 | 1/3 |
| $\beta$ | 0.141 | 0.196 | 0.229 | 0.263 | 0.281 | 0.298 | 0.312 | 1/3 |

The bar in the figure has $a/b = 2$, so $\tau_{\max} = 500000/(0.246\times50\times25^2) = 65$ MPa, and with $G = 80$ GPa it twists by $2.0^\circ$ per metre. A round bar with the same area would be stressed to only 40 MPa. For torsion the circle is the best solid section.

Prandtl found a picture that lets one guess the stresses without solving anything. Stretch a soap film over a hole of the shape of the section and blow gently. The slope of the film at each point is proportional to the shear stress, and the volume under it to the torque. Over a rectangle the film is steepest at the middle of the long sides and flat in the corners. (Mathematically both obey Poisson's equation with zero on the boundary.)

## Thin Tubes of Any Shape

Now to the kitchen roll. In a thin closed wall the shear stress runs along the wall and is almost constant through its thickness $t$. The product $q = \tau t$ is called **shear flow**.

Why flow? Cut a small piece out of the wall by two planes along the axis, one where the wall is thin and one where it is thick. On these planes act longitudinal forces $`q_1\,dx`$ and $`q_2\,dx`$, and nothing else acts in that direction. So $q_1 = q_2$: the shear flow is the same all round the tube, like water in a closed channel that runs faster where the channel is narrow.

Take moments about any point inside. A wall element $ds$ with lever arm $r$ contributes $`q\,r\,ds`$, and $`r\,ds`$ is twice the area of the triangle between the element and the point. Summed around the tube this gives twice the area $A_m$ enclosed by the middle line of the wall. Hence the formula of Bredt:

$$
\tau = \frac{q}{t} = \frac{T}{2A_mt},
\qquad \frac{d\phi}{dx} = \frac{T}{4A_m^2G}\oint \frac{ds}{t}
$$

The twist rate follows from equating the work of the torque to the strain energy in the wall.

As an example, a rectangular tube has a middle line of 100 by 50 mm. Its long walls are 3 mm thick, the short ones 5 and 2 mm. Under 1 kN m the shear flow is $10^6/(2\times5000) = 100$ N/mm. The stresses are 33.3, 20 and 50 MPa: the thinnest wall is stressed most. With $\oint ds/t = 100/3 + 100/3 + 50/5 + 50/2 = 101.7$ the tube twists by $0.73^\circ$ per metre.

What counts is the enclosed area. A flat tube with the same amount of metal is worse than a round one.

### The Slit

Cut the tube open. The shear flow would have to pass the slit, and there it cannot. The flow must turn back inside the wall, one way along the outer face and the other way along the inner face. The lever arm is no longer the diameter of the tube but the thickness of the wall.

![Shear stress across the wall of a closed ring and a slit ring under the same torque](../../../scripts/plots/materials_torsion_shear_distribution/materials_torsion_open_closed.png)

An open thin-walled section behaves like a narrow rectangle that has been bent into shape, with $\alpha = \beta = \frac13$. Sections made of several strips, such as an I-beam or a channel, add their parts:

```math
J_t = \frac13\sum_i b_it_i^3,
\qquad \tau_{\max} = \frac{T\,t_{\max}}{J_t}
```

For a ring with middle radius $r = 50$ mm and $t = 2$ mm under 1 kN m, the closed tube has $\tau = T/(2\pi r^2t) = 32$ MPa. The slit one would have 2390 MPa, which no steel survives. The ratio is $3r/t = 75$ for the stress and $3(r/t)^2 = 1875$ for the twist. Kitchen rolls have an even larger $r/t$.

The practical rule is short. Members that are twisted should be closed. If a wing needs an opening for the undercarriage, or a ship deck a hatch, the edges have to be reinforced with great care. Open beams should be loaded so that they are not twisted at all.

## Where the Formulas Stop

The derivations assume elastic material, small shear strains and sections that are free to warp. Where warping is prevented, as at the welded end of an I-beam, additional stresses along the axis appear and make it stiffer near that end. For open sections this matters over a considerable length, and the simple $J_t$ then overestimates the twist. For closed tubes and solid bars the effect is mostly confined to about one diameter. The thin-wall formulas become inaccurate when $t$ exceeds about a tenth of the radius: at $t/r = 0.1$, Bredt's stress is 5% below the exact peak in a round tube.

## Related Scripts

- [Torsional Shear Stress Distribution](../../../scripts/plots/materials_torsion_shear_distribution/): plots torsional shear stress in solid, hollow, rectangular and thin-walled closed sections.

## Exercises

**Exercise 1.** Check that a hollow shaft with $d_i/d_o = 0.8$ has 59% of the polar moment of a solid shaft with the same outer diameter but 36% of its mass. For the same torque, how do the maximum stresses compare, and what is the gain in torque capacity per unit mass?

<details>
<summary>Answer</summary>

$J_h/J_s = 1 - 0.8^4 = 0.590$ and $A_h/A_s = 1 - 0.8^2 = 0.360$.

For the same torque and outer radius $\tau \propto 1/J$, so the hollow shaft is stressed $1/0.590 = 1.69$ times more. For the same allowable stress its torque capacity per unit mass is $0.590/0.360 = 1.64$ times that of the solid shaft.

</details>

**Exercise 2.** The 30 mm shaft of the motor example ($T = 318.3$ N m, $G = 80$ GPa) is 1.2 m long. Find its angle of twist. If the twist must not exceed $1^\circ$ per metre, what diameter is needed?

<details>
<summary>Answer</summary>

$J = \pi(0.030)^4/32 = 7.95 \times 10^{-8}$ m⁴:

```math
\phi = \frac{TL}{GJ} = \frac{318.3 \times 1.2}{80 \times 10^9 \times 7.95 \times 10^{-8}} = 0.0600 \text{ rad} = 3.44^\circ
```

That is $2.87^\circ$ per metre, too much. For $1^\circ$ per metre $= 0.01745$ rad/m:

```math
J \ge \frac{318.3}{80 \times 10^9 \times 0.01745} = 2.28 \times 10^{-7} \text{ m}^4
\implies d \ge \left(\frac{32J}{\pi}\right)^{1/4} = 39.0 \text{ mm}
```

Stiffness, not strength, governs: use a 40 mm shaft.

</details>

**Exercise 3.** A solid 50 mm steel shaft ($G = 80$ GPa) is fixed at both ends. A torque $T_0 = 1.5$ kN m is applied 0.3 m from end A; the total length is 1.0 m. Find the end torques, the maximum shear stress in each segment and the rotation of the loaded section.

<details>
<summary>Answer</summary>

$T_A = T_0L_2/L = 1500 \times 0.7 = 1050$ N m and $T_B = 450$ N m.

With $16T/(\pi d^3)$ the stresses are 42.8 MPa in AC and 18.3 MPa in CB. With $J = 6.14 \times 10^{-7}$ m⁴,

```math
\phi_C = \frac{T_AL_1}{GJ} = \frac{1050 \times 0.3}{80 \times 10^9 \times 6.14 \times 10^{-7}} = 6.42 \times 10^{-3} \text{ rad} = 0.37^\circ
```

</details>

**Exercise 4.** A thin-walled square tube has a median-line side of 100 mm and a uniform wall of 4 mm. Find the shear stress under 3 kN m with the Bredt–Batho formula, and the twist rate for $G = 80$ GPa. By how much would the stress rise if one wall were only 2 mm thick?

<details>
<summary>Answer</summary>

$A_m = 0.1^2 = 0.01$ m² and $q = T/(2A_m) = 150$ kN/m:

```math
\tau = \frac{q}{t} = \frac{150\,000}{0.004} = 37.5 \text{ MPa},
\qquad
\frac{d\phi}{dx} = \frac{3000}{4 \times 0.01^2 \times 80 \times 10^9} \times \frac{0.4}{0.004} = 0.0094 \text{ rad/m} = 0.54^\circ/\text{m}
```

The shear flow is unchanged by the thin wall, so the stress there doubles to 75 MPa while the other three walls stay at 37.5 MPa.

</details>

**Exercise 5.** A shaft transmits 20 kW with an allowable shear stress of 60 MPa. Find the required solid diameter at 300 rpm and at 3000 rpm, and the required outer diameter at 300 rpm for a hollow shaft with $d_i/d_o = 0.75$. Compare the masses of the two 300 rpm shafts.

<details>
<summary>Answer</summary>

At 300 rpm, $`T = 20\,000/31.42 = 636.6`$ N m and $d = (16T/(\pi\tau))^{1/3} = 37.8$ mm. At 3000 rpm, $T = 63.7$ N m and $d = 17.5$ mm: ten times the speed, $10^{-1/3}$ times the diameter.

Hollow: $\tau_{\max} = 16T/[\pi d_o^3(1 - k^4)]$ with $k = 0.75$, $1 - k^4 = 0.684$, so $d_o = 37.8/0.684^{1/3} = 42.9$ mm and $d_i = 32.2$ mm. The area ratio is $42.9^2(1 - 0.5625)/37.8^2 = 0.56$: the hollow shaft weighs 44% less.

</details>

## References

- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Hibbeler, R. C., *Mechanics of Materials*, 10th ed., Pearson, 2017.
- Timoshenko, S. P., and Goodier, J. N., *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970.
- Young, W. C., and Budynas, R. G., *Roark's Formulas for Stress and Strain*, 7th ed., McGraw-Hill, 2002.
- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
- Megson, T. H. G., *Aircraft Structures for Engineering Students*, 6th ed., Butterworth-Heinemann, 2017.
