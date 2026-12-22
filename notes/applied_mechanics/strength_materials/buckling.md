# Buckling of Columns

Stand a plastic ruler on the table and press down on its upper end with one finger. For a while nothing happens. Then, quite suddenly, it bows out to the side. If you let go, it springs back unharmed.

A ruler 300 mm long, 30 mm wide and 2 mm thick does this at a force of about 6.6 N, the weight of a small bottle of water. The stress is then only 0.11 MPa, hundreds of times less than the plastic can bear. So the ruler did not fail because its material was overstressed. It failed because the straight shape stopped being stable. This is **buckling**. It depends on stiffness and geometry, and stronger material does not help against it.

## The Critical Load

Why should a straight ruler want to bend? Give it a tiny sideways deflection $v$, by a breath of air perhaps, and ask what happens next. The load $P$ now has a lever arm $v$ and produces a moment $Pv$ that bends the ruler further. The elastic stiffness tries to straighten it. For small $P$ the stiffness wins, for large $P$ the load.

At the border between the two, a slightly bent ruler is in equilibrium. Both ends are free to turn. The moment at a section is $M = -Pv$, and the [beam equation](./beam_bending.md#elastic-curve) gives

```math
EI\, v'' = -Pv,
\qquad \text{or}
\qquad v'' + k^2v = 0 \quad \text{with}\quad k^2 = \frac{P}{EI}
```

The solutions are sines and cosines. Since $v = 0$ at $x = 0$, only $v = C\sin kx$ remains. At the other end $C\sin kL = 0$. Either $C = 0$ and the column is straight, or $kL = \pi$ (or $2\pi$, $3\pi$ and so on). The smallest value gives **Euler's load**, found in 1744:

$$
P_{cr} = \frac{\pi^2EI}{L^2}
$$

For the ruler $I = 30\times2^3/12 = 20$ mm⁴, and with a typical $E = 3000$ MPa the load is $\pi^2\times3000\times20/300^2 = 6.6$ N.

Three things can be read from the formula. The strength of the material does not occur. The length enters squared, so a column twice as long carries a quarter. And $I$ is the *smaller* of the two second moments, for the column chooses the easier direction. The ruler never buckles across its width.

The amplitude $C$ remains undetermined. The linear theory says when the column buckles, not how far. The solutions with $2\pi$ and $3\pi$ have higher loads and matter only if the column is held in place where these shapes have their nodes. A brace at mid-height enforces the second shape and quadruples the load, for a brace that has to carry very little.

## How the Ends Are Held

If the lower end is clamped and the upper one is free, like a flagpole, the buckled shape is the upper half of a longer sine wave. The pole behaves like a pinned column of twice its length. This idea covers all cases. The **effective length** $KL$ is the distance between the points of zero moment in the buckled shape, extended if necessary, and

$$
P_{cr} = \frac{\pi^2EI}{(KL)^2}
$$

![First buckled shapes for four end conditions with their critical loads and inflection points](../../../scripts/plots/beams_buckling_curves/beams_buckling_modes.png)

The shapes were computed with finite elements, as the eigenvectors of $\mathbf{K}\boldsymbol\phi = P\mathbf{K}_G\boldsymbol\phi$, where $\mathbf{K}$ contains the bending stiffness and $\mathbf{K}_G$ the effect of the axial load. The orange points are the inflection points, where the bending moment is zero. In the column with two fixed ends the part between them is half as long as the column, so $K = 0.5$ and the load is four times as large.

| Ends | Condition | $K$, theory | $K$, design | $P_{cr}$ relative to pinned |
| --- | --- | --- | --- | --- |
| Pinned–pinned | $\sin kL = 0$ | 1 | 1.0 | 1 |
| Fixed–free | $\cos kL = 0$ | 2 | 2.1 | 0.25 |
| Fixed–pinned | $\tan kL = kL$ | 0.699 | 0.80 | 2.05 |
| Fixed–fixed | $\sin(kL/2) = 0$ | 0.5 | 0.65 | 4 |

The design values are those recommended in the commentary to the American specification AISC 360. They are larger than the theoretical ones because no real connection is perfectly rigid. Between an ideal clamp and a hinge lies a factor of four, and a joint that looks rigid on the drawing may be nearer to the hinge.

## Short and Long Columns

Divide Euler's load by the area. With the **radius of gyration** $r = \sqrt{I/A}$ this gives the critical stress

$$
\sigma_{cr} = \frac{\pi^2E}{(KL/r)^2}
$$

Everything geometric is contained in one number, the **slenderness** $KL/r$. As the column gets shorter the formula promises ever higher stresses, and at some point more than the yield strength. For steel with $E = 200$ GPa and $\sigma_Y = 250$ MPa this happens at $KL/r = \pi\sqrt{E/\sigma_Y} = 89$.

One might think that columns simply yield below 89 and buckle above. Tests show a gradual transition instead, and near 89 real columns carry much less than either formula says. Rolled steel contains stresses left over from uneven cooling, about 30% of the yield strength, so parts of the section yield early and no longer contribute stiffness. And no column is exactly straight.

![Column curves of Euler, Johnson and AISC for a centred load, and secant curves for loads off centre](../../../scripts/plots/beams_buckling_curves/beams_buckling_curves.png)

J. B. Johnson replaced the corner by a parabola that starts at the yield strength and joins Euler's curve smoothly at half of it:

```math
\sigma_{cr} = \sigma_Y - \frac{1}{E}\left(\frac{\sigma_Y}{2\pi}\frac{KL}{r}\right)^2
\quad\text{for}\quad
\frac{KL}{r} < \sqrt{\frac{2\pi^2E}{\sigma_Y}}
```

For our steel the two meet at 126 (blue point). The orange curve is the one of AISC 360, fitted to tests on real columns. With the elastic stress $F_e = \pi^2E/(KL/r)^2$ it reads

```math
F_{cr} = 0.658^{\,\sigma_Y/F_e}\,\sigma_Y
\quad\text{if}\quad \frac{\sigma_Y}{F_e} \le 2.25,
\qquad F_{cr} = 0.877F_e
\quad\text{otherwise}
```

Compare the curves at 89. Euler and yielding both say 250 MPa, Johnson says 188, AISC 165. The naive picture is most dangerous exactly in the middle range, where most building columns lie.

(Behind the parabola is a theory. Beyond the elastic limit the material resists further strain only with its tangent modulus $E_t$, the slope of the stress–strain curve. Engesser put $E_t$ into Euler's formula. It was objected that the fibres on the convex side are unloaded and respond with the full $E$, which led to a higher load with a reduced modulus. Shanley settled the dispute in 1947: a column starts to bend at the tangent-modulus load, because it can bend while the load still rises.)

### A Steel Column

A W200×46 wide-flange section ($A = 5890$ mm², $I_{\min} = 15.4\times10^6$ mm⁴) serves as a column 5 m long with pinned ends. Its radius of gyration is 51.1 mm and its slenderness 97.8.

- Euler: $P = \pi^2\times200000\times15.4\times10^6/5000^2 = 1216$ kN, or 206 MPa.
- Johnson: $\sigma_{cr} = 250 - (250\times97.8/2\pi)^2/200000 = 174$ MPa, or 1027 kN.
- AISC: $F_{cr} = 0.658^{1.21}\times250 = 151$ MPa, or 887 kN, before any safety factor.

Without buckling the section would carry 1470 kN. Euler's formula, used outside its range, gives 37% more than AISC.

And if the ends are fixed? Then $KL/r = 48.9$. Euler promises 4864 kN, but the parabola allows only 231 MPa, or 1361 kN. Near the yield strength, additional stiffness brings little.

For a design one goes the other way. Choose a section, calculate the slenderness for both directions, read the critical stress, compare, and try again. A solid steel strut ($\sigma_Y = 350$ MPa) 3 m long has to carry 400 kN with a factor of 2. With a diameter of 90 mm it has $KL/r = 133$ and a critical load of 706 kN, too little. With 100 mm it is 1077 kN. The 11% in diameter bring 52% in load, for the fourth power is at work.

## Imperfect Columns

No column buckles as suddenly as the theory says. Suppose it has a slight initial bow, a half sine wave with the amplitude $\delta_0$. The same analysis shows that the load magnifies it:

$$
\delta_{total} = \frac{\delta_0}{1 - P/P_{cr}}
$$

![Load against bow for three imperfections, and Southwell's straight line through synthetic readings](../../../scripts/plots/beams_buckling_curves/beams_buckling_imperfection.png)

At half the critical load the bow has doubled, at 80% it is five times as large. In the left panel all curves approach the critical load, but the crooked column has long been bent far to the side before it gets there, and its edge yields from the additional moment $P\delta_{total}$. Euler's load is thus an upper limit that real columns do not reach.

The right panel shows a way to make use of this. The added deflection is $\delta = \delta_{total} - \delta_0$, and rearranging gives

$$
\frac{\delta}{P} = \frac{\delta}{P_{cr}} + \frac{\delta_0}{P_{cr}}
$$

Plot $\delta/P$ against $\delta$ and you get a straight line whose slope is $1/P_{cr}$. Southwell found in 1932 that one can determine the buckling load of a strut in this way without breaking it. The readings in the figure are synthetic, for a steel strut 2 m long and 30 mm thick with a bow of 2 mm, with a little noise added and no load above 85%. The line gives 19.63 kN, where the exact value is 19.62.

Eurocode 3 builds its column curves on such a bow. It reduces the squash load $\sigma_YA$ by the factor

```math
\chi = \frac{1}{\Phi + \sqrt{\Phi^2 - \bar\lambda^2}},
\qquad \Phi = \frac12\left[1 + \alpha(\bar\lambda - 0.2) + \bar\lambda^2\right],
\qquad \bar\lambda = \frac{KL/r}{\pi\sqrt{E/\sigma_Y}}
```

where $\alpha$, from 0.13 to 0.76, describes how crooked and how full of residual stress a type of section is. For the column above with $\alpha = 0.49$ (weak-axis bending of a rolled section of these proportions) one gets $\chi = 0.48$ and 713 kN.

## Eccentric Loading and the Secant Formula

A load that misses the centroid by $e$ acts like an imperfection. The moment is now $P(v + e)$, the equation $v'' + k^2v = -k^2e$, and its solution has the deflection $e[\sec(kL/2) - 1]$ at mid-height. Adding the stress from bending to the average stress gives the **secant formula**

$$
\sigma_{\max} = \frac{P}{A}\left[1 + \frac{ec}{r^2}\sec\left(\frac{KL}{2r}
\sqrt{\frac{P}{EA}}\right)\right]
$$

with $c$ the distance of the extreme fibre from the centroid. The load appears twice, once under the root, so the stress grows faster than the load. A factor of safety must therefore be applied to the load. Setting $\sigma_{\max} = \sigma_Y$ and solving numerically for $P/A$ gives the curves in the right panel of the second figure. Even a short column loses strength through eccentricity, and at medium slenderness the loss is largest.

Put 400 kN on the W200×46 column, 10 mm off centre in the weak direction ($c \approx 100$ mm). The average stress is 67.9 MPa and $ec/r^2 = 0.383$. The argument of the secant is $(5000/102.2)\sqrt{400000/(200000\times5890)} = 0.902$, the secant 1.612, and

```math
\sigma_{\max} = 67.9\,(1 + 0.383\times1.612) = 109.8\ \text{MPa}
```

One centimetre raises the stress by 62%.

## Finding Critical Loads with Energy

For tapered columns, or columns under their own weight, no simple formula exists. An energy argument gives good estimates. When the column bows, the load sinks by $\frac12\int v'^2dx$ and does work, while bending stores energy. At the critical load they are equal:

```math
P_{cr} \le \frac{\int_0^L EI\,(v'')^2dx}{\int_0^L (v')^2dx}
```

Any reasonable guess for the shape $v$ may be inserted. The right shape gives the exact load and every other shape a higher one. For the flagpole, take the shape under a sideways force at the tip, $v = 3Lx^2 - x^3$. The result is $`2.50\,EI/L^2`$, only 1.3% above the exact $`\pi^2EI/(4L^2) = 2.47\,EI/L^2`$. A wrong guess always errs on the *unsafe* side, so one tries several and keeps the lowest. The finite element calculation of the shapes above is the same principle carried out systematically.

## What Else Can Buckle

This note is about straight members that bend. Thin flanges and webs can wrinkle by themselves before the column as a whole does anything. Open sections can twist as they buckle, because they are [weak in torsion](./torsion.md#the-slit). Thin cylindrical shells under axial load are especially treacherous: tests reach often only 20 to 60% of the theoretical load, since tiny dents matter much more than in columns. Each of these needs its own check.

## Related Scripts

- [Column Buckling Curves](../../../scripts/plots/beams_buckling_curves/): plots the Euler, Johnson, AISC and secant-formula column curves for a structural steel, computes the buckled modes and effective-length factors of four end conditions with a finite-element eigenvalue analysis, and fits a Southwell plot to synthetic test readings.
- [Virtual Work and Stability](../../../scripts/plots/statics_virtual_work_stability/): Uses virtual work and potential energy to find the force of a toggle clamp, the buckling of a rigid bar on a torsional spring, and the snap-through of a spring-loaded two-bar arch.

## Exercises

**Exercise 1.** A column has a solid rectangular section of $50 \times 100$ mm and is pinned at both ends in both planes. About which axis does it buckle, and what is the ratio of the two Euler loads? How could the two be equalized?

<details>
<summary>Answer</summary>

$I_{\min} = 100(50)^3/12 = 1.04 \times 10^6$ mm⁴, bending across the 50 mm dimension, and $I_{\max} = 50(100)^3/12 = 4.17 \times 10^6$ mm⁴.

The column buckles about the weak axis, at one quarter of the strong-axis load. Bracing the weak direction at mid-height halves its effective length and multiplies its Euler load by four, equalizing the two.

</details>

**Exercise 2.** An aluminium tube ($E = 70$ GPa, $\sigma_Y = 240$ MPa) with outer and inner diameters of 50 mm and 44 mm is a 2 m strut fixed at the base and free at the top. Find the Euler load and check that elastic buckling governs.

<details>
<summary>Answer</summary>

$I = \pi(50^4 - 44^4)/64 = 1.228 \times 10^5$ mm⁴, $A = 443$ mm², $r = 16.65$ mm, and $KL = 2(2000) = 4000$ mm.

```math
P_{cr} = \frac{\pi^2 \times 70\,000 \times 1.228 \times 10^5}{4000^2} = 5.30 \ \mathrm{kN}, \qquad \sigma_{cr} = 12.0 \ \mathrm{MPa}
```

$\lambda = 4000/16.65 = 240$, far above $`\lambda_t = \sqrt{2\pi^2(70\,000)/240} = 75.9`$, so buckling is elastic. The stress at buckling is 5% of the yield strength. With the recommended $K = 2.1$ the load falls to 4.81 kN.

</details>

**Exercise 3.** A solid round steel strut ($E = 200$ GPa, $\sigma_Y = 350$ MPa), 60 mm in diameter and 1.2 m long, is pinned at both ends. Find its critical load and compare it with the Euler prediction.

<details>
<summary>Answer</summary>

$r = d/4 = 15$ mm, so $\lambda = 1200/15 = 80$, below $\lambda_t = 106.2$. Johnson applies:

```math
\sigma_{cr} = 350 - \frac{1}{200\,000}\left(\frac{350 \times 80}{2\pi}\right)^2 = 250.7 \ \mathrm{MPa}
```

With $A = 2827$ mm², $P_{cr} = 709$ kN. Euler would give $\pi^2 E/\lambda^2 = 308$ MPa, or 872 kN, an unsafe overestimate of 23%.

</details>

**Exercise 4.** At the buckling stress, a material has $E = 200$ GPa and tangent modulus $E_t = 50$ GPa. For a rectangular column with $KL/r = 80$, compare the tangent-modulus and reduced-modulus critical stresses. Which is used in design?

<details>
<summary>Answer</summary>

```math
E_r = \frac{4EE_t}{(\sqrt{E} + \sqrt{E_t})^2} = \frac{4(200)(50)}{(14.14 + 7.07)^2} = 88.9 \ \mathrm{GPa}
```

The tangent-modulus stress is $`\pi^2(50\,000)/80^2 = 77.1`$ MPa, and the reduced-modulus stress is $`\pi^2(88\,900)/80^2 = 137.1`$ MPa.

Shanley's analysis shows that bending starts at the tangent-modulus load, so the lower value is the design value.

</details>

**Exercise 5.** Use the Rayleigh quotient with the trial shape $v = 1 - \cos(\pi x/(2L))$ and then with $v = x^2$ to estimate the critical load of a flagpole column (fixed at $x = 0$, free at $x = L$). Why is the second estimate poor?

<details>
<summary>Answer</summary>

For $v = 1 - \cos(\pi x/2L)$, $v' = \tfrac{\pi}{2L}\sin(\pi x/2L)$ and $v'' = \tfrac{\pi^2}{4L^2}\cos(\pi x/2L)$. Both squared integrals over $(0, L)$ contain a factor $L/2$, so the quotient is $EI(\pi/2L)^2 = \pi^2 EI/(4L^2)$: the trial shape is the exact mode.

For $v = x^2$: $`\int_0^L EI(2)^2\,dx = 4EIL`$ and $`\int_0^L (2x)^2\,dx = 4L^3/3`$, so $P \le 3EI/L^2$, 22% above the exact $`2.467\,EI/L^2`$.

The parabola has constant curvature, so it puts bending strain at the free end, where the true moment, and hence the curvature, is zero. A trial shape should satisfy the natural (force) boundary conditions as well as the geometric ones to give a close bound, as the cubic $3Lx^2 - x^3$ does.

</details>

## References

- Timoshenko, S. P., and Gere, J. M., *Theory of Elastic Stability*, 2nd ed., McGraw-Hill, 1961.
- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
- Galambos, T. V. (ed.), *Guide to Stability Design Criteria for Metal Structures*, 5th ed., Wiley, 1998.
- American Institute of Steel Construction, *Specification for Structural Steel Buildings*, ANSI/AISC 360-16, AISC, 2016.
- CEN, *Eurocode 3: Design of Steel Structures, Part 1-1: General Rules and Rules for Buildings*, EN 1993-1-1:2005.
- Shanley, F. R., "Inelastic column theory", *Journal of the Aeronautical Sciences*, 14(5), 261–268, 1947.
- Southwell, R. V., "On the analysis of experimental observations in problems of elastic stability", *Proceedings of the Royal Society of London A*, 135, 601–616, 1932.
