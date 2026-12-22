# Combined Loading

A steel shaft of 50 mm diameter carries a gear. The gear twists it with 0.8 kN m, and the tooth force also bends it with 1.2 kN m. [Bending](./beam_bending.md) alone produces 98 MPa and [torsion](./torsion.md) alone 33 MPa. The steel yields at 250 MPa in a tensile test. How far is the shaft from yielding?

Neither 98 nor 33 answers the question, and their sum does not either, since one is a normal stress and the other a shear stress. Two steps are needed. First find *where* the various loads act on the same spot and what the complete state of stress is there. Then find a rule that compares such a state with the single number from the tensile test. This note does both, and visits on the way a column that is loaded off its centre and a pressurized tank.

## Adding Stresses

As long as the material is elastic and the deformations are small, the stresses from several loads may be calculated one at a time and added. At a point with the coordinates $y$ and $z$ from the centroid of a section with the normal force $N$, the bending moments $M_z$ and $M_y$, the torque $T$ and the shear force $V$,

$$
\sigma = \frac{N}{A} - \frac{M_zy}{I_z} + \frac{M_yz}{I_y},
\qquad \tau = \frac{T\rho}{J}\ \text{ and }\ \frac{VQ}{It}
$$

Two conditions are attached. Only stresses at the *same point* may be added. The largest bending stress is at the edge, the largest shear stress from $V$ at the neutral axis, and they never meet. And only equal components may be added, normal with normal in the same direction, shear with shear in the same plane. Principal stresses of the separate loads do not add, because they have different directions.

### The Shaft

![Bending stress, torsional stress and von Mises stress around the surface of the shaft](../../../scripts/plots/beams_failure_envelopes/beams_shaft_surface.png)

Go once around the surface of the shaft. The torsional stress, $\tau = 16T/(\pi d^3) = 32.6$ MPa, is the same everywhere. The bending stress $\sigma = 32M/(\pi d^3) = 97.8$ MPa is reached only at the most stretched fibre and, with the opposite sign, on the side across. These two points are the critical ones. (The violet curve will be explained below.)

The stresses there are a pull along the axis together with a shear. [Mohr's circle](./stress_strain.md#mohrs-circle) has its centre at 48.9 MPa and the radius $\sqrt{48.9^2 + 32.6^2} = 58.8$ MPa. The principal stresses are $\sigma_1 = 107.7$ and $\sigma_2 = -9.9$ MPa. The largest shear stress is 58.8 MPa.

## A Load Beside the Centre

Press on a stack of books at its middle and all of them are compressed. Press near the edge and the opposite side opens. When does this begin?

A compressive force $P$ at the position $(e_y, e_z)$ is equivalent to the same force in the centroid plus the moments $Pe_y$ and $Pe_z$. With the radii of gyration $r_z^2 = I_z/A$ and $r_y^2 = I_y/A$ the stress is

$$
\sigma = -\frac{P}{A}\left(1 + \frac{e_yy}{r_z^2} + \frac{e_zz}{r_y^2}\right)
$$

A rectangle with depth $h$ along $y$ and width $b$ along $z$ has $r_z^2 = h^2/12$. If the load is shifted along $y$ only, the far edge $y = -h/2$ has zero stress when $1 - 6e_y/h = 0$, that is, at $e_y = h/6$. The load has to stay within the **middle third**. This rule is as old as the calculation of masonry arches, because mortar joints have hardly any tensile strength.

For a shift in both directions the corner decides. It remains compressed if

$$
\frac{6|e_y|}{h} + \frac{6|e_z|}{b} \le 1
$$

This region of harmless load positions, the **kern**, is a rhombus. For a solid circle it is a circle with a quarter of the diameter.

![Stress in a square column for a load inside and a load outside the kern](../../../scripts/plots/beams_failure_envelopes/beams_kern.png)

The figure shows a concrete column of 300 by 300 mm under 500 kN. The average stress is $-5.56$ MPa. On the left the load (orange) is 40 mm from the centre. Bending adds $\pm500000\times40\times150/(6.75\times10^8) = \pm4.44$ MPa, and the stress ranges from $-10.0$ to $-1.1$ MPa. On the right the load stands at (30, 25) mm. Each distance is well inside the middle third of 50 mm, but together they give $0.6 + 0.5 = 1.1$, and the corner at the lower left is pulled with $-5.56 + 3.33 + 2.78 = +0.56$ MPa. Checking the two directions separately would have missed it.

All this holds for a *short* column. In a slender one the load bends the column and thereby increases its own lever arm, which is no longer a case for simple addition. See [the secant formula](./buckling.md#eccentric-loading-and-the-secant-formula).

## Thin-Walled Vessels

A closed cylinder of radius $r$ and wall thickness $t$ contains gas at the pressure $p$ above that of the surroundings. Cut it lengthwise through the axis. On a length $\ell$ the gas pushes the halves apart with $p\times2r\ell$, and two strips of wall with the area $2t\ell$ hold them together. Cut it across, and the gas pushes with $p\pi r^2$ against a ring of area $2\pi rt$. So

$$
\sigma_h = \frac{pr}{t},
\qquad \sigma_l = \frac{pr}{2t}
$$

The **hoop stress** is twice the longitudinal stress. This is why sausages burst lengthwise, and why longitudinal welds get more attention than circumferential ones. A sphere has $pr/(2t)$ in all directions and needs only half the wall.

The formulas are averages through the wall and are used for $r/t \ge 10$. At $r/t = 10$, with $r$ the inner radius, the true stress at the inner surface is about 5% higher. Thicker walls need Lamé's solution.

There is a trap in the third dimension. At the outer surface the principal stresses are $\sigma_h$, $\sigma_l$ and zero. The largest shear stress is therefore $\sigma_h/2$, not $(\sigma_h - \sigma_l)/2$.

**A tank.** With $r = 400$ mm, $t = 8$ mm and $p = 2$ MPa the hoop stress is 100 MPa and the longitudinal stress 50 MPa. An axial force of 300 kN adds $300000/(2\pi\times400\times8) = 14.9$ MPa, so $\sigma_l = 64.9$ MPa. If the tank is also twisted by 200 kN m, a shear stress $T/(2\pi r^2t) = 24.9$ MPa appears, and the principal stresses become

```math
\frac{100 + 64.9}{2} \pm \sqrt{\left(\frac{100 - 64.9}{2}\right)^2 + 24.9^2} = 82.5 \pm 30.4 = 112.9\ \text{and}\ 52.0\ \text{MPa}
```

## When Does Metal Yield?

Back to the question from the beginning. We know the principal stresses and need a rule for yielding.

One observation leads to it. Even enormous pressure from all sides does not make a metal yield. Yielding is slip, and slip is driven by shear, that is, by *differences* between principal stresses. **Tresca** took the simplest measure, the largest shear stress. In a tensile test at yield it is $\sigma_Y/2$, so there is no yielding if

$$
\max\left(|\sigma_1 - \sigma_2|, |\sigma_2 - \sigma_3|, |\sigma_3 - \sigma_1|\right) <
\sigma_Y
$$

**Von Mises** used all three differences, in a mean square:

```math
\sigma_{vM} = \sqrt{\frac{(\sigma_1 - \sigma_2)^2 + (\sigma_2 - \sigma_3)^2 + (\sigma_3 - \sigma_1)^2}{2}} < \sigma_Y
```

The factor $\frac12$ makes $\sigma_{vM} = \sigma$ in simple tension. The expression also has a physical meaning. The elastic energy of a body can be divided into a part that changes its volume and a part that changes its shape, and the second equals $(1 + \nu)\sigma_{vM}^2/(3E)$. In a plate, with $\sigma_3 = 0$, the formula becomes $\sqrt{\sigma_x^2 - \sigma_x\sigma_y + \sigma_y^2 + 3\tau_{xy}^2}$.

For the shaft $\sigma_y = 0$, and

$$
\sigma_{vM} = \sqrt{97.8^2 + 3\times32.6^2} = 113\ \text{MPa},
\qquad n = \frac{250}{113} = 2.21
$$

Tresca compares $107.7 + 9.9 = 117.6$ MPa and gives 2.13. This is the answer to the opening question: all loads could be roughly doubled before the first fibre yields. The violet curve in the figure of the shaft shows the same quantity around the circumference. On the sides, where bending vanishes, it falls to 56 MPa.

For design, both rules can be written directly for a solid shaft:

$$
\tau_{\max} = \frac{16}{\pi d^3} \sqrt{M^2 + T^2},
\qquad \sigma_{vM} = \frac{16}{\pi d^3} \sqrt{4M^2 + 3T^2}
$$

### The Picture

![Yield envelopes of Tresca and von Mises for steel, and fracture envelopes for grey cast iron, with example states](../../../scripts/plots/beams_failure_envelopes/beams_failure_envelopes.png)

Each state of plane stress is a point in the plane of $\sigma_1$ and $\sigma_2$. If all loads grow in proportion, the point moves outward on a ray from the origin. The factor of safety is the ratio of two lengths: from the origin to the envelope, and from the origin to the point.

In the left panel Tresca's rule is a hexagon and von Mises' an ellipse around it. Point A is the shaft. Point B is the tank without torque. Its ray leaves through a flat side of the hexagon, and the factors are 2.50 and 2.84. Someone who used only the in-plane shear stress of 17.5 MPa here would claim 7.1. Point C is pure shear of 120 MPa, where the rules differ most, by 15%: 1.04 and 1.20. Tresca predicts yielding in shear at $\sigma_Y/2$, von Mises at $\sigma_Y/\sqrt3 = 0.577\sigma_Y$. Tests on ductile metals lie closer to von Mises, and finite element programs report it. Tresca is always on the safe side of it.

## Brittle Materials

Cast iron and concrete do not slip. They break from cracks that are pulled open, and they carry three to ten times more in compression than in tension. The right panel is for a grey iron with typical strengths of 214 MPa in tension and 752 MPa in compression.

The simplest rule asks only whether a principal stress exceeds one of these strengths. That gives the blue rectangle. It works well if both stresses are tensile. But where tension meets compression, tests lie well inside it, since a compression at right angles helps the crack. The rule of **Coulomb and Mohr** cuts the corner by a straight line,

$$
\frac{\sigma_1}{S_{ut}} - \frac{\sigma_2}{S_{uc}} = \frac1n,
\qquad \sigma_1 > 0 > \sigma_2
$$

where $S_{ut}$ and $S_{uc}$ are the strengths in tension and compression. For pure shear of 120 MPa (point E) the rectangle promises a factor of 1.78, Coulomb–Mohr 1.39. For 50 MPa tension with 400 MPa compression (F) it is 1.88 against 1.31. A cast part under torsion should therefore not be judged with the simple rule.

## How Large Should the Factor Be?

The factor of safety covers what the calculation does not know: loads that turn out higher, material that turns out weaker, approximations in the formulas. For a ductile part with well-known loads values around 1.5 to 2 are common; with uncertain loads, brittle materials or danger to people they are 3 or more. These are orders of magnitude. Machines, pressure vessels and buildings have codes that prescribe them, often as separate factors for loads and materials.

A final warning about the shaft. It turns, so the stretched fibre is compressed half a turn later. The stress of 97.8 MPa alternates at every revolution, and after a million of them the steel may break although it never came near yielding. For rotating shafts the check in this note is only the first; the second is in [Fatigue](./fatigue.md).

## Related Scripts

- [Failure Envelopes in the Principal-Stress Plane](../../../scripts/plots/beams_failure_envelopes/): draws the Tresca, von Mises, maximum-normal-stress and Coulomb–Mohr envelopes in the plane-stress principal-stress plane and computes the safety factor of example load points under each criterion.
- [Fatigue: S–N Curve, Haigh Diagram and Miner's Rule](../../../scripts/plots/fatigue_sn_and_goodman/): builds the S–N curve of a machined steel shaft from Marin factors, draws the Goodman, Gerber and Soderberg lines with an operating point, and sums the Miner damage of a rainflow-counted random stress history.
- [Mohr's Circle for Plane Stress](../../../scripts/algorithms/materials_mohr_circle/): transforms a 2D plane-stress state and draws Mohr's circle with the given, rotated, principal and maximum-shear stress elements.
- [Torsional Shear Stress Distribution](../../../scripts/plots/materials_torsion_shear_distribution/): plots torsional shear stress in solid, hollow, rectangular and thin-walled closed sections.

## Exercises

**Exercise 1.** The eccentricity of the 500 kN load on the $300 \times 300$ mm column of the example is increased to 60 mm along one axis. Find the extreme normal stresses. Is any part of the section in tension?

<details>
<summary>Answer</summary>

```math
\sigma = -\frac{500\,000}{90\,000} \pm \frac{500\,000 \times 60 \times 150}{6.75 \times 10^8} = -5.56 \pm 6.67 \ \mathrm{MPa}
```

The extremes are $+1.11$ MPa (tension) and $-12.2$ MPa. The load is outside the kern ($e > h/6 = 50$ mm), so one face is in tension, which matters for unreinforced concrete or masonry.

</details>

**Exercise 2.** At a point, $\sigma_x = 80$ MPa, $\sigma_y = -40$ MPa and $\tau_{xy} = 30$ MPa. Find the principal stresses, the maximum shear stress and the principal angle, and the von Mises stress.

<details>
<summary>Answer</summary>

The centre and radius of Mohr's circle are

```math
C = \frac{80 - 40}{2} = 20 \ \mathrm{MPa}, \qquad R = \sqrt{60^2 + 30^2} = 67.1 \ \mathrm{MPa}
```

so $\sigma_1 = 87.1$ MPa and $\sigma_2 = -47.1$ MPa, with $\tan 2\theta_p = 60/120$ and $\theta_p = 13.3^\circ$. The principal stresses have opposite signs, so the absolute maximum shear stress is the in-plane value $R = 67.1$ MPa. The von Mises stress is $\sqrt{87.1^2 + 87.1(47.1) + 47.1^2} = 117.9$ MPa.

</details>

**Exercise 3.** Size a solid shaft for $M = 1.2$ kN m and $T = 0.8$ kN m in a steel with $\sigma_Y = 350$ MPa and a safety factor of 2, using (a) von Mises and (b) Tresca.

<details>
<summary>Answer</summary>

(a) With an allowable equivalent stress of 175 MPa:

```math
d = \left(\frac{16\sqrt{4(1200)^2 + 3(800)^2}}{\pi \times 175 \times 10^6}\right)^{1/3} = 43.2 \ \mathrm{mm}
```

(b) With an allowable shear stress of 87.5 MPa, $d = (16\sqrt{1200^2 + 800^2}/(\pi \times 87.5 \times 10^6))^{1/3} = 43.8$ mm.

Tresca is slightly more conservative; a standard 45 mm shaft satisfies both. A real shaft must then be checked for fatigue, which usually governs.

</details>

**Exercise 4.** A cylindrical tank of radius 1 m holds gas at 1.5 MPa, and the wall's allowable stress is 150 MPa. Find the wall thickness for the cylinder and for hemispherical end caps of the same radius, and check the thin-wall assumption.

<details>
<summary>Answer</summary>

For the cylinder the hoop stress governs: $t = pr/\sigma_{\mathrm{allow}} = 1.5(1000)/150 = 10$ mm. For the caps, $t = pr/(2\sigma_{\mathrm{allow}}) = 5$ mm.

$r/t = 100$ and 200, both well above 10, so membrane theory applies. In practice the heads are made thicker than this near the junction, where the cylinder and hemisphere expand by different amounts and local bending stresses arise.

</details>

**Exercise 5.** A grey cast iron shaft ($S_{ut} = 214$ MPa, $S_{uc} = 752$ MPa) of diameter 40 mm carries a torque only. Find the torque at fracture predicted by the maximum normal stress and Coulomb–Mohr criteria, and say on which plane the fracture surface forms.

<details>
<summary>Answer</summary>

Pure shear $\tau$ gives $\sigma_1 = \tau$, $\sigma_2 = -\tau$.

Maximum normal stress: $\tau = S_{ut} = 214$ MPa. Coulomb–Mohr: $\tau/214 + \tau/752 = 1$, so $\tau = 166.6$ MPa.

With $T = \pi d^3 \tau/16$ and $`\pi(40)^3/16 = 12\,566`$ mm³, the torques are 2.69 kN m and 2.09 kN m. Coulomb–Mohr is 22% lower and is the one to design with.

The fracture runs perpendicular to $\sigma_1$, on a helix at $45^\circ$ to the shaft axis, which is the familiar spiral fracture of a brittle bar twisted to failure (a ductile shaft fails instead on a plane perpendicular to the axis, the plane of maximum shear).

</details>

## References

- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Hibbeler, R. C., *Mechanics of Materials*, 10th ed., Pearson, 2017.
- Beer, F. P., Johnston, E. R., DeWolf, J. T., and Mazurek, D. F., *Mechanics of Materials*, 7th ed., McGraw-Hill Education, 2015.
- Young, W. C., Budynas, R. G., and Sadegh, A. M., *Roark's Formulas for Stress and Strain*, 8th ed., McGraw-Hill, 2012.
- Dowling, N. E., *Mechanical Behavior of Materials*, 4th ed., Pearson, 2013.
