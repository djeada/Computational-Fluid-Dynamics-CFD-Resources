# Bending of Beams

Hold a plastic ruler flat at both ends and press on its middle. It bends easily. Turn it on edge and press again, and it does not seem to move at all. The material and the amount of it are the same, and so is your force. Only the direction in which the cross-section lies has changed.

Why does this matter so much? With a width of 30 mm and a thickness of 2 mm, the ruler on edge is 225 times stiffer than flat. This note explains the number. It derives how a bending moment is carried by stresses inside a beam, how far the beam deflects, and how the deflection helps to find the reactions of beams with too many supports. The moments themselves come from the diagrams in [Shear Force and Bending Moment Diagrams](./shear_moment.md).

## Stress in a Bent Beam

Draw a grid of lines on the side of a rubber beam and bend it. The lines along the beam become arcs, and the lines across it stay straight and remain perpendicular to the arcs. The upper fibres are squeezed, the lower ones stretched, and somewhere in between there is a layer that keeps its length, the **neutral surface**.

Let the neutral surface have the radius of curvature $\rho$, and count $y$ upward from it. A fibre at height $y$ lies on an arc of radius $\rho - y$, so its length changes in the ratio $(\rho - y)/\rho$. With the **curvature** $\kappa = 1/\rho$ its strain and stress are

$$
\varepsilon = -\kappa y,
\qquad \sigma = -E\kappa y
$$

The stress varies in a straight line over the depth. Two things are still unknown: where the neutral surface lies, and how the curvature depends on the moment. Equilibrium answers both.

There is no axial force, so the stresses must cancel: $`\int\sigma\,dA = -E\kappa\int y\,dA = 0`$. This means that the neutral axis passes through the **centroid** of the section.

And the stresses must produce the moment. A stress $\sigma$ at height $y$ has the lever arm $y$, and

```math
M = -\int_A y\,\sigma\,dA = E\kappa\int_A y^2\,dA = EI\kappa,
\qquad I = \int_A y^2\,dA
```

The quantity $I$ is the **second moment of area**. The product $EI$ is the bending stiffness, and it is the only property of a beam that enters its curvature. Eliminating $\kappa$ gives the flexure formula

$$
\sigma = -\frac{My}{I},
\qquad |\sigma|_{\max} = \frac{|M|}{S},
\qquad S = \frac{I}{c}
$$

where $c$ is the distance of the farthest fibre and $S$ the **section modulus**.

For a rectangle, $I = bh^3/12$. The depth enters with the third power, because deeper fibres are strained more, have a longer lever arm, and there are more of them. For the ruler, turning it exchanges $b$ and $h$, and the stiffness changes by $(30/2)^2 = 225$.

| Section | $I$ | $S$ |
| --- | --- | --- |
| Rectangle, width $b$, depth $h$ | $bh^3/12$ | $bh^2/6$ |
| Solid circle | $\pi d^4/64$ | $\pi d^3/32$ |
| Tube | $\pi(d_o^4 - d_i^4)/64$ | $\pi(d_o^4 - d_i^4)/(32d_o)$ |
| Thin tube, radius $r$, wall $t$ | $\pi r^3t$ | $\pi r^2t$ |

Fibres near the neutral axis contribute almost nothing. An I-beam leaves most of them out and puts the metal into two flanges, as far apart as possible. The web between them only has to keep the distance and to carry the shear.

### A Section That Is Not Symmetric

A T-section consists of a flange, 200 by 30 mm, on top of a web, 30 by 170 mm. Where is the neutral axis? The areas are 6000 and 5100 mm², and their centres lie 185 and 85 mm above the lower edge:

$$
\bar y = \frac{6000\times185 + 5100\times85}{11100} = 139.1\ \text{mm}
$$

For the second moment, each part has its own $bh^3/12$ about its own centre. Shifting the axis by a distance $d$ adds $Ad^2$ (the **parallel-axis theorem**):

```math
I = \frac{200\times30^3}{12} + 6000\times45.9^2 + \frac{30\times170^3}{12} + 5100\times54.1^2 = 40.3\times10^6\ \text{mm}^4
```

Under a sagging moment of 10 kN m the upper edge, 60.9 mm from the axis, is compressed by 15.1 MPa, and the lower edge, 139.1 mm away, is stretched by 34.5 MPa.

![A T-section, its bending stress and its shear stress over the height](../../../scripts/algorithms/beams_shear_moment_diagrams/beams_section_stress.png)

The two edges are stressed very differently. For cast iron or concrete, which are weak in tension, one would turn the T so that the flange lies on the stretched side. Concrete floors go another way: the slab is the compressed flange, and steel bars at the bottom of the web take the tension.

## Shear Stress

Put a stack of loose boards over two supports and load it. The boards slide on each other, and the stack is weak. Glue them together, and the stack is much stiffer. The glue is sheared. So there must be a shear stress in the beam on planes parallel to its axis.

How large is it? Take a short piece of the beam and separate the part above a level $y_1$. The bending stresses on its two ends are not equal, because the moment changes by $`dM = V\,dx`$. The difference has to be balanced by the shear stress $\tau$ on the cut of width $t$ and length $dx$:

```math
\tau t\, dx = \frac{dM}{I}\int_{A'}y\, dA \quad\Longrightarrow\quad
\tau = \frac{VQ}{It},
\qquad Q = \int_{A'}y\, dA
```

$A'$ is the area above the cut (or, with the same result, below it). By the symmetry of the stress tensor the same $\tau$ acts on the cross-section, vertically.

At the upper and lower edge $A'$ is empty and the shear stress is zero. It is largest at the neutral axis. For a rectangle the distribution is a parabola with the peak

$$
\tau_{\max} = \frac{3V}{2A}
$$

and for a solid circle the factor is $4/3$. In the T-section of the figure, with $V = 50$ kN, the peak is 12.0 MPa. Notice the jump where flange and web meet. The same force is suddenly transmitted over 30 mm instead of 200 mm of width.

In slender solid beams these stresses are small. For a cantilever of rectangular section with a force at its tip, the ratio of the largest shear stress to the largest bending stress is $h/(4L)$, for $L = 10h$ only 2.5%. Shear decides in short deep beams, in thin webs, in timber, which splits along the grain, and in the welds and nails that hold a built-up beam together. These have to carry the force $VQ/I$ per unit length.

## Elastic Curve

A curve $v(x)$ with small slope has the curvature $v''$. Together with $\kappa = M/(EI)$ this gives the equation of the bent beam:

```math
EI\, \frac{d^2v}{dx^2} = M(x)
```

If $M$ is known it is integrated twice, and the supports provide the constants: at a pin or roller $v = 0$, at a fixed end also $v' = 0$. If $M$ is not known, one differentiates twice more and starts from the load, $`EI\,v'''' = -w`$, with four conditions. (At a free end $M$ and $V$ vanish; between segments $v$ and $v'$ are continuous.)

Take the beam on two supports with a uniform load, $M = \frac12w(Lx - x^2)$. Two integrations give

```math
EI\,v = \frac{w}{2}\left(\frac{Lx^3}{6} - \frac{x^4}{12}\right) + C_1x + C_2
```

From $v(0) = 0$ follows $C_2 = 0$, from $v(L) = 0$ follows $C_1 = -wL^3/24$. In the middle the deflection is

$$
\delta = \frac{5wL^4}{384EI}
$$

Note the fourth power. A floor beam twice as long sags sixteen times as much under the same load per metre, but its stress grows only fourfold. This is why long spans are usually limited by deflection, not by strength. A common rule for floors allows $L/360$ under the live load, which people begin to notice and at which plaster begins to crack. The code in force and the use of the building decide in the actual case.

### Adding Known Cases

The equation is linear, so deflections from several loads add. A short table goes a long way:

| Beam and load | Largest deflection | End slope |
| --- | --- | --- |
| Cantilever, force $P$ at the tip | $PL^3/(3EI)$ | $PL^2/(2EI)$ |
| Cantilever, uniform load $w$ | $wL^4/(8EI)$ | $wL^3/(6EI)$ |
| Cantilever, couple $M_0$ at the tip | $M_0L^2/(2EI)$ | $M_0L/(EI)$ |
| Two supports, force $P$ in the middle | $PL^3/(48EI)$ | $PL^2/(16EI)$ |
| Two supports, uniform load $w$ | $5wL^4/(384EI)$ | $wL^3/(24EI)$ |
| Two supports, couple $M_0$ at one end | $`M_0L^2/(9\sqrt3\,EI)`$ | $M_0L/(3EI)$ near, $M_0L/(6EI)$ far |
| Fixed and propped, uniform load $w$ | $wL^4/(185EI)$ | $wL^3/(48EI)$ at the prop |
| Both ends fixed, uniform load $w$ | $wL^4/(384EI)$ | 0 |
| Both ends fixed, force $P$ in the middle | $PL^3/(192EI)$ | 0 |

For a force at distances $a$ and $b$ from two simple supports, the deflection under the force is $Pa^2b^2/(3EIL)$.

A steel cantilever with $L = 2$ m, $E = 200$ GPa and $I = 5\times10^6$ mm⁴ carries 8 kN/m and an additional 2 kN at its tip. The parts are $8\times2000^4/(8EI) = 16.0$ mm and $2000\times2000^3/(3EI) = 5.3$ mm. The tip sinks by 21.3 mm.

## Statically Indeterminate Beams

A beam is fixed in a wall at A and rests on a prop at B. It has a uniform load. There are three unknown reactions, two forces and the moment at the wall, but only two useful equations of equilibrium. The deflection supplies the third.

Take the prop away in thought. The tip of the cantilever sinks by $wL^4/(8EI)$. Now push it up with a force $R_B$ until it is back at the height of the prop:

$$
\frac{R_BL^3}{3EI} = \frac{wL^4}{8EI} \quad\Longrightarrow\quad R_B = \frac38wL
$$

The rest is statics: $R_A = \frac58wL$, and at the wall $M_A = R_BL - \frac12wL^2 = -\frac18wL^2$. For $L = 6$ m and $w = 10$ kN/m the prop carries 22.5 kN, the wall 37.5 kN and a moment of 45 kN m. In the span the moment reaches $9wL^2/128 = 25.3$ kN m. These are the values in the [right column of the diagrams](./shear_moment.md#overhanging-beam-with-a-couple).

The method always works. Remove as many supports as are superfluous, calculate the displacements there, and choose the forces so that they vanish. For more than two unknowns one lets a computer do it, with the nodal displacements as unknowns. The beam [finite element](../../numerical/fem/intro.md) used in our script gives exact nodal values for uniform beams.

![Deflected shape of the same beam with simple supports, with one end fixed and with both ends fixed](../../../scripts/algorithms/beams_shear_moment_diagrams/beams_support_comparison.png)

What does the additional restraint achieve? The figure shows the same beam ($EI = 16$ MN m²) with three kinds of support. Fixing one end reduces the deflection from 10.5 to 4.4 mm, fixing both to 2.1 mm, one fifth. The largest moment behaves differently. With one end fixed it is as large as before, 45 kN m, and has merely moved to the wall. With both fixed it is $wL^2/12 = 30$ kN m, again at the walls.

There is a price. If the prop of a determinate beam settles by a few millimetres, the beam tilts without any stress. An indeterminate beam is bent by it.

## Two Materials

Timber beams are sometimes reinforced with steel plates. The section still remains plane, so the *strain* is a straight line over the depth. But at the same strain steel carries $n = E_s/E_t$ times the stress of the timber. We may therefore replace the steel by timber that is $n$ times as wide, and calculate as usual. At the end the stresses in the steel are multiplied by $n$.

A timber beam of 100 by 200 mm (10 GPa) gets a steel plate of 100 by 10 mm (200 GPa) on its lower side. With $n = 20$ the plate becomes 2000 mm wide. The centroid lies $(20000\times110 + 20000\times5)/40000 = 57.5$ mm above the lower edge, and $I = 177.1\times10^6$ mm⁴. Under 10 kN m the timber has $-8.6$ MPa at the top and $+2.7$ MPa at the bottom, and the steel 64.9 MPa. Without the plate the timber would have $\pm15$ MPa. Reinforced concrete is calculated in the same way, with the cracked concrete on the tension side left out.

## How Slender Must a Beam Be?

The straight lines on the rubber beam were not quite straight and not quite perpendicular to the axis, because shear deforms the beam too. Timoshenko's theory takes this into account. For a cantilever of rectangular section with a force at the tip, shear adds the deflection $\delta_s = PL/(kGA)$ with $k = 5/6$. Relative to bending this is

$$
\frac{\delta_s}{\delta_b} = \frac{E}{4kG}\left(\frac{h}{L}\right)^2
$$

![Deflection from shear in percent of the deflection from bending against slenderness for steel, softwood and carbon-epoxy](../../../scripts/algorithms/beams_shear_moment_diagrams/beams_shear_deflection.png)

For steel, with $E/G = 2.6$, it is 0.8% at $L/h = 10$ and 8.7% at $L/h = 3$. If 5% is acceptable, the simple theory may be used from $L/h = 4$ onward. The figure shows how far this depends on the material. Wood and carbon–epoxy are stiff along their fibres but soft in shear. With typical ratios of 16 and 27 the 5% are reached only at $L/h = 9.8$ and 12.7, and a stubby composite beam can deflect mostly by shear.

The other limits are easier to see. The formulas need an elastic material, slopes below about a tenth, and loads in a plane of symmetry. A channel section loaded through its centroid twists as it bends, and open sections are [weak in torsion](./torsion.md#the-slit). A deep narrow beam can also tip over sideways, a form of buckling that needs its own check.

## Related Scripts

- [Shear and Moment Diagrams of Beams](../../../scripts/algorithms/beams_shear_moment_diagrams/): solves statically determinate and indeterminate beams with Euler–Bernoulli finite elements and draws the load, shear-force, bending-moment and deflection diagrams with their extreme values.
- [Column Buckling Curves](../../../scripts/plots/beams_buckling_curves/): plots the Euler, Johnson, AISC and secant-formula column curves for a structural steel, computes the buckled modes and effective-length factors of four end conditions with a finite-element eigenvalue analysis, and fits a Southwell plot to synthetic test readings.

## Exercises

**Exercise 1.** A $100 \times 200$ mm rectangular beam carries a mid-span moment of 20 kN m. Find the maximum bending stress with the 200 mm side vertical, then with the beam laid flat. Why do they differ?

<details>
<summary>Answer</summary>

Upright: $S = bh^2/6 = 100(200)^2/6 = 6.67 \times 10^5$ mm³ and $\sigma_{\max} = 20 \times 10^6/6.67 \times 10^5 = 30.0$ MPa.

Flat: $S = 200(100)^2/6 = 3.33 \times 10^5$ mm³ and $\sigma_{\max} = 60.0$ MPa.

$S$ grows with the square of the depth but only linearly with the width, so the same area placed farther from the neutral axis is twice as effective here.

</details>

**Exercise 2.** A simply supported steel beam ($E = 200$ GPa) of span 5 m carries a uniform load of 12 kN/m. Its section has $I = 8.0 \times 10^7$ mm⁴ and $c = 150$ mm. Find the maximum bending stress and the mid-span deflection, and check the deflection against $L/360$.

<details>
<summary>Answer</summary>

```math
M_{\max} = \frac{wL^2}{8} = \frac{12(5)^2}{8} = 37.5 \ \mathrm{kN\,m}, \qquad
\sigma_{\max} = \frac{37.5 \times 10^6 \times 150}{8.0 \times 10^7} = 70.3 \ \mathrm{MPa}
```

```math
\delta_{\max} = \frac{5wL^4}{384EI} = \frac{5 \times 12 \times 5000^4}{384 \times 200\,000 \times 8.0 \times 10^7} = 6.10 \ \mathrm{mm}
```

$L/360 = 13.9$ mm, so the beam satisfies the limit.

</details>

**Exercise 3.** A simply supported beam of span 4 m with a $100 \times 200$ mm rectangular section carries a central load of 20 kN. Find the maximum transverse shear stress and where it occurs, and compare it with the maximum bending stress.

<details>
<summary>Answer</summary>

$V = P/2 = 10$ kN in each half, so

```math
\tau_{\max} = \frac{3V}{2A} = \frac{3 \times 10\,000}{2 \times 20\,000} = 0.75 \ \mathrm{MPa}
```

at the neutral axis, where the bending stress is zero. With $M_{\max} = PL/4 = 20$ kN m, $\sigma_{\max} = 30$ MPa at mid-span, so the shear stress is only 2.5% of the bending stress, consistent with $\tau_{\max}/\sigma_{\max} = h/(2L)$ for this loading.

</details>

**Exercise 4.** Integrate $`EI\,v'' = M`$ to derive the tip deflection and slope of a cantilever of length $L$ with a point load $P$ at its free end.

<details>
<summary>Answer</summary>

With the fixed end at $x = 0$, $M(x) = -P(L - x)$.

Integrate once: $`EI\,v' = -P(Lx - x^2/2) + C_1`$, and $v'(0) = 0$ gives $C_1 = 0$.

Integrate again: $`EI\,v = -P(Lx^2/2 - x^3/6) + C_2`$, and $v(0) = 0$ gives $C_2 = 0$.

At $x = L$:

```math
v(L) = -\frac{PL^3}{3EI}, \qquad v'(L) = -\frac{PL^2}{2EI}
```

The negative signs mean downward deflection and clockwise rotation.

</details>

**Exercise 5.** A beam of span $L$ is fixed at both ends and carries a uniform load $w$. Use superposition on a simply supported beam with equal end couples $M_e$ to find the end moments and the mid-span deflection.

<details>
<summary>Answer</summary>

On the simply supported beam the uniform load rotates each end by $wL^3/(24EI)$. Equal end couples $M_e$ (hogging) rotate each end back by $M_e L/(3EI) + M_e L/(6EI) = M_e L/(2EI)$, using the table entry for an end couple at the near and far ends. Zero slope requires $M_e L/(2EI) = wL^3/(24EI)$, so $M_e = wL^2/12$, and the end moments are $-wL^2/12$.

A uniform hogging moment $M_e$ on a simply supported span lifts the mid-span by $M_e L^2/(8EI) = wL^4/(96EI)$. The net mid-span deflection is

```math
\delta = \frac{5wL^4}{384EI} - \frac{wL^4}{96EI} = \frac{wL^4}{384EI}
```

one fifth of the simply supported value.

</details>

## References

- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Hibbeler, R. C., *Mechanics of Materials*, 10th ed., Pearson, 2017.
- Beer, F. P., Johnston, E. R., DeWolf, J. T., and Mazurek, D. F., *Mechanics of Materials*, 7th ed., McGraw-Hill Education, 2015.
- Timoshenko, S. P., and Goodier, J. N., *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970.
- Young, W. C., Budynas, R. G., and Sadegh, A. M., *Roark's Formulas for Stress and Strain*, 8th ed., McGraw-Hill, 2012.
- Cowper, G. R., "The shear coefficient in Timoshenko's beam theory", *Journal of Applied Mechanics*, 33(2), 335–340, 1966.
- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
