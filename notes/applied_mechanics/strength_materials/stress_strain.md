# Stress and Strain

Two halves of a steel rod are joined with a slanted glue line, and the rod is pulled. Will the glue hold? Dividing the force by the cross-section gives one number, but the glue does not lie on the cross-section. On its own inclined plane it is partly pulled open and partly sheared, and glue can be good at resisting the one and poor at the other.

This is the central difficulty with stress. The force inside a body is not a property of the point alone. It depends on which plane through the point we look at, and there are infinitely many. The way out is one of the great simplifications of mechanics: the forces on *three* perpendicular planes determine those on all the others. The object that holds this information is the stress tensor.

This note builds it from the rod, finds the planes on which the stress is largest, connects stress with deformation, and ends with a hole that triples the stress around it.

## A Rod Cut Obliquely

A rod of diameter 20 mm carries $P = 50$ kN. Its cross-section is $A = \pi(20)^2/4 = 314.2$ mm², so a cut straight across transmits

$$
\sigma = \frac{P}{A} = \frac{50000}{314.2} = 159.2\ \text{MPa}
$$

The unit is convenient: $1\ \text{MPa}$ is one newton per square millimetre.

Now cut the same rod along a plane whose normal makes an angle $\theta$ with the axis. The left part still has to be in equilibrium, so the force on the cut is still $P$, along the axis. But the cut is larger, $A' = A/\cos\theta$. The force per area is therefore $\sigma\cos\theta$, and it is no longer perpendicular to the plane. Its components along the normal and along the plane are

$$
\sigma_n = \sigma\cos^2\theta,
\qquad \tau = \sigma\sin\theta\cos\theta = \frac{\sigma}{2}\sin 2\theta
$$

The first is a **normal stress**, which pulls the two sides apart. The second is a **shear stress**, which slides them past each other.

![Left part of a bar cut at 40 degrees with the traction resolved into normal and shear stress, and both stresses against the angle of the cut](../../../scripts/algorithms/materials_mohr_circle/materials_inclined_cut.png)

At $\theta = 40^\circ$ the normal stress is $159.2\times0.587 = 93.4$ MPa and the shear stress $159.2\times0.492 = 78.4$ MPa. Follow the orange curve in the right panel: although the rod is only pulled, there is shear on every inclined plane, and at $45^\circ$ it reaches half the tension, 79.6 MPa. This is not a mathematical curiosity. Metals deform permanently by slip along planes, so a polished bar of mild steel that begins to yield in tension shows faint lines at about $45^\circ$.

## Any State of Stress

The general case has forces in all directions. Take a point in a loaded body and cut through it along a plane with unit normal $\mathbf{n}$. The force per area that the material on one side exerts on the other is the **traction** $\mathbf{t}$.

Mark a small tetrahedron with three faces along the coordinate planes and the fourth along the cut. If the cut has area $dA$, the other faces are its projections, $`n_x\,dA`$, $`n_y\,dA`$ and $`n_z\,dA`$. Shrink the tetrahedron. Its weight falls like the cube of its size and the forces on its faces only like the square, so in the limit the face forces must balance by themselves. The traction on the slanted face is then the sum of the tractions on the three others, weighted with $n_x$, $n_y$ and $n_z$:

```math
\mathbf{t} = \boldsymbol{\sigma}\,\mathbf{n},
\qquad
\boldsymbol{\sigma} = \begin{bmatrix}
\sigma_x & \tau_{xy} & \tau_{zx} \\
\tau_{xy} & \sigma_y & \tau_{yz} \\
\tau_{zx} & \tau_{yz} & \sigma_z
\end{bmatrix}
```

This is Cauchy's result, and the matrix is the **stress tensor**. The normal stresses stand on the diagonal, positive in tension. The shear stress $\tau_{xy}$ acts on the face with normal $x$ in the direction $y$, and on the face with normal $y$ in the direction $x$. That both are equal follows from the balance of moments: if they differed, a small cube would start to spin, ever faster the smaller it is. So there are six numbers, not nine.

**By hand.** A thin plate carries $\sigma_x = 80$, $\sigma_y = -40$ and $\tau_{xy} = 50$ MPa. What acts on the plane whose normal is turned by $30^\circ$ from $x$? With $\mathbf{n} = (0.866, 0.5)$,

```math
\mathbf{t} = \begin{bmatrix} 80 & 50 \\ 50 & -40 \end{bmatrix}
\begin{bmatrix} 0.866 \\ 0.5 \end{bmatrix}
= \begin{bmatrix} 94.3 \\ 23.3 \end{bmatrix}\ \text{MPa}
```

The part along the normal is $\sigma_n = 94.3\times0.866 + 23.3\times0.5 = 93.3$ MPa. The part along the plane, in the direction $(-0.5, 0.866)$, is $\tau = -47.1 + 20.2 = -27.0$ MPa.

## The Planes That Matter

For a plate it pays to do this calculation once with letters. Turn the axes counterclockwise by $\theta$ and use $\cos^2\theta = \frac12(1 + \cos2\theta)$ and its relatives:

```math
\sigma_{x'} = \frac{\sigma_x + \sigma_y}{2} + \frac{\sigma_x - \sigma_y}{2}\cos2\theta + \tau_{xy}\sin2\theta,
\qquad
\tau_{x'y'} = -\frac{\sigma_x - \sigma_y}{2}\sin2\theta + \tau_{xy}\cos2\theta
```

Where is the normal stress largest? Setting its derivative to zero gives

$$
\tan 2\theta_p = \frac{2\tau_{xy}}{\sigma_x - \sigma_y}
$$

and this is also the condition for $\tau_{x'y'} = 0$. The planes of largest and smallest normal stress are those without shear. They are perpendicular to each other and are called the **principal planes**. In the language of matrices, their directions are the eigenvectors of the stress tensor, and the **principal stresses** $\sigma_1 \ge \sigma_2$ are its eigenvalues.

### Mohr's Circle

Move the mean stress $C = (\sigma_x + \sigma_y)/2$ to the left in the first formula, square both formulas and add them. The angle disappears:

```math
(\sigma_{x'} - C)^2 + \tau_{x'y'}^2 = R^2,
\qquad R = \sqrt{\left(\frac{\sigma_x - \sigma_y}{2}\right)^2 + \tau_{xy}^2}
```

This is a circle. Each plane through the point is one point on it, and turning the plane by $\theta$ moves that point by $2\theta$. If $\tau$ is plotted downward, both turn in the same sense.

![Mohr's circle for the example with the given, turned, principal and maximum-shear elements](../../../scripts/algorithms/materials_mohr_circle/materials_mohr_circle.png)

To draw it, plot the $x$ face at $(80, 50)$ and the $y$ face at $(-40, -50)$ and join them. The line crosses the axis at the centre, $C = 20$ MPa, and half its length is the radius, $R = \sqrt{60^2 + 50^2} = 78.1$ MPa. Everything else can be read off:

- The principal stresses are $C \pm R$, that is $\sigma_1 = 98.1$ and $\sigma_2 = -58.1$ MPa.
- From the $x$ face to $\sigma_1$ the circle turns by $\arctan(50/60) = 39.8^\circ$ counterclockwise, so the principal element is turned by half of that, $19.9^\circ$.
- The largest shear stress is the radius, 78.1 MPa. It acts at $45^\circ$ to the principal planes, together with the mean stress of 20 MPa.
- The plane at $30^\circ$ has 93.3 and $-27.0$ MPa, as computed by hand.

The sum $\sigma_x + \sigma_y$ is twice the centre, so it is the same for all axes. This is a quick check of any transformation.

### Do Not Forget the Third Direction

A plate has a third principal stress, $\sigma_3 = 0$, perpendicular to its surface. The largest shear stress of all is half the difference between the largest and the smallest of the three:

$$
\tau_{\max} = \frac{\sigma_{\max} - \sigma_{\min}}{2}
$$

In the example the two in-plane stresses have opposite signs, zero lies between them, and nothing changes. But in the wall of a pressure vessel with $\sigma_1 = 100$ and $\sigma_2 = 50$ MPa the circle has a radius of only 25 MPa, whereas the true maximum is 50 MPa, on planes that cut obliquely through the thickness. Whoever overlooks this overestimates the safety twofold.

## Strain

Stress describes forces; **strain** describes the change of shape. Let the point at $(x, y, z)$ move by $(u, v, w)$. A short fibre along $x$ is stretched if its far end moves more than its near end, and the right angle between fibres along $x$ and $y$ closes if they turn towards each other:

$$
\varepsilon_x = \frac{\partial u}{\partial x},
\qquad \varepsilon_y = \frac{\partial v}{\partial y},
\qquad \gamma_{xy} = \frac{\partial u}{\partial y} + \frac{\partial v}{\partial x}
$$

and likewise for the other directions. The normal strain $\varepsilon$ is a change of length per length, the shear strain $\gamma$ an angle in radians. In metal structures both are about $10^{-3}$, small enough for these linear formulas. For large deformations see the true strain in [Mechanical Properties of Materials](./material_properties.md).

Strain is a tensor as well, with $\gamma_{xy}/2$ in place of $\tau_{xy}$. All formulas above, Mohr's circle included, apply to it once this factor of two is respected. The three gauges of a strain rosette, glued on at different angles, use exactly this: three readings determine $\varepsilon_x$, $\varepsilon_y$ and $\gamma_{xy}$.

## Hooke's Law

Pull an elastic rod and it becomes longer and thinner. For an isotropic material two constants describe this: **Young's modulus** $E$, the stress per strain, and **Poisson's ratio** $\nu$, the relative thinning. The steel rod above, with $E = 200$ GPa and $\nu = 0.3$, is stretched by $\varepsilon = 159.2/200000 = 7.96\times10^{-4}$. A length of 2 m becomes 1.59 mm longer, and the diameter shrinks by $0.3\times7.96\times10^{-4}\times20 = 0.0048$ mm.

With stresses in several directions the effects add, because the relation is linear. A temperature rise $\Delta T$ contributes a free expansion $`\alpha\,\Delta T`$ in every direction:

```math
\varepsilon_x = \frac{1}{E}\left[\sigma_x - \nu(\sigma_y + \sigma_z)\right] + \alpha\,\Delta T,
\qquad \gamma_{xy} = \frac{\tau_{xy}}{G}
```

and the same with the letters exchanged. The **shear modulus** $G$ is not a third constant. Pure shear $\tau$ is the same as a tension $\tau$ and a compression $\tau$ at $45^\circ$. Hooke's law gives the strain along that diagonal as $(1 + \nu)\tau/E$, geometry gives it as $\gamma/2$, and comparing the two yields

$$
G = \frac{E}{2(1 + \nu)}
$$

which is 76.9 GPa for the steel. Under equal pressure from all sides the volume changes by $\Delta V/V = -p/K$, with the bulk modulus $K = E/[3(1 - 2\nu)]$. As $\nu$ approaches one half, $K$ grows without bound: rubber changes its shape easily, its volume hardly at all.

A simulation needs the inverse, stresses from strains. In index notation, with summation over $k$ and $\delta_{ij} = 1$ for $i = j$ and 0 otherwise,

```math
\sigma_{ij} = \lambda\,\varepsilon_{kk}\,\delta_{ij} + 2G\,\varepsilon_{ij} - 3K\alpha\,\Delta T\,\delta_{ij},
\qquad \lambda = \frac{E\nu}{(1 + \nu)(1 - 2\nu)}
```

The [finite element method](../../numerical/fem/intro.md) combines this law with equilibrium, $\partial\sigma_{ij}/\partial x_j + b_i = 0$, where $\mathbf{b}$ is the force per volume.

### Thin Plates and Long Dams

Many bodies can be treated in two dimensions, in one of two ways. A thin plate loaded in its plane has free surfaces, so $\sigma_z = 0$, and it may become thinner: $\varepsilon_z = -\nu(\sigma_x + \sigma_y)/E$. This is **plane stress**. A long dam loaded the same way everywhere cannot stretch along its length. There $\varepsilon_z = 0$, and a stress $\sigma_z = \nu(\sigma_x + \sigma_y)$ appears that holds it in place. This is **plane strain**.

Formulas for the one become formulas for the other by replacing $E$ with $E/(1 - \nu^2)$ and $\nu$ with $\nu/(1 - \nu)$. For steel, plane strain is 10% stiffer. The choice is made with one click in a simulation program and changes the results without any warning.

### Heat Without Room

A body that is heated evenly and free to expand has no stress. If the expansion is prevented, the stress follows from setting the total strain to zero. How much depends on the number of blocked directions:

| Blocked | Stress | Steel, $\Delta T = 60$ K |
| --- | --- | --- |
| one direction, a rail | $`-E\alpha\,\Delta T`$ | $-144$ MPa |
| two directions, a plate held at its edges | $`-E\alpha\,\Delta T/(1 - \nu)`$ | $-206$ MPa |
| three directions, a rigid cavity | $`-E\alpha\,\Delta T/(1 - 2\nu)`$ | $-360$ MPa |

(with $\alpha = 12\times10^{-6}$ per kelvin). A warm day and a cold night are enough to use up a good part of the strength of structural steel. Concrete expands at nearly the same rate, about $10\times10^{-6}$, which is why the two can be cast together.

## When Is It Too Much?

A tensile test tells us that a steel yields at, say, $\sigma_Y = 250$ MPa. The example has 98 MPa of tension in one direction and 58 MPa of compression in the other. Which number should be compared with 250?

For metals the common answer is the **von Mises stress**, which in a plate is

$$
\sigma_{vM} = \sqrt{\sigma_x^2 - \sigma_x\sigma_y + \sigma_y^2 + 3\tau_{xy}^2}
$$

It gives 137 MPa here, more than either principal stress, because tension and compression at right angles both help the material to slip. The **factor of safety** against yielding is $250/137 = 1.8$. Where this formula comes from, what replaces it for brittle materials and how large the factor should be is the subject of [Combined Loading](./combined_loading.md).

A factor against yielding says nothing about the other ways to fail. A slender column [buckles](./buckling.md) and a rotating shaft [fatigues](./fatigue.md) at stresses far below it.

## Stress Concentration

So far the stress was the same everywhere in the rod. Drill a small hole into a wide plate and pull. The material in the hole can no longer carry its share, and the load has to get around it.

![Lines of tension squeezing past a circular hole, drawn over the stress in the direction of the pull](../../../scripts/plots/materials_kirsch_hole/materials_kirsch_trajectories.png)

The orange lines follow the direction of the largest tension. In front of the hole and behind it, the plate is nearly idle. Above and below, the lines crowd together, and the stress rises.

How much? Kirsch found the exact solution in 1898 for an infinite plate with a hole of radius $a$ and a distant stress $\sigma_\infty$. On the edge of the hole, at an angle $\theta$ from the direction of the pull, the only stress is the one along the edge:

$$
\sigma_{\theta\theta} = \sigma_\infty(1 - 2\cos2\theta)
$$

At the sides, $\theta = 90^\circ$, it is $3\sigma_\infty$. The ratio $K_t = \sigma_{\max}/\sigma_{\text{nom}}$ of the peak to the undisturbed stress is the **stress concentration factor**. It is 3 for *every* round hole in a wide plate. Making the hole smaller does not help.

![Stress across the plate beside the hole and around its edge](../../../scripts/plots/materials_kirsch_hole/materials_kirsch_hole.png)

What a small hole does reduce is the size of the affected region. On the line through the centre, perpendicular to the pull,

$$
\frac{\sigma_{xx}}{\sigma_\infty} = 1 + \frac{a^2}{2r^2} + \frac{3a^4}{2r^4}
$$

One radius away from the edge, at $r = 2a$, the stress is down to 1.22, and at $r = 3a$ to 1.07. The right panel shows something unexpected at the front and back of the hole: the edge is compressed there although the plate is pulled.

Since the equations are linear, solutions can be added. Tension from all sides gives $K_t = 3 - 1 = 2$. Pure shear, a tension and a compression at right angles, gives $3 + 1 = 4$. For an elliptical hole with half-width $b$ across the pull and radius of curvature $\rho$ at its tips, Inglis obtained in 1913

$$
K_t = 1 + 2 \sqrt{\frac{b}{\rho}}
$$

The sharper the tip, the higher the stress. A crack has $\rho \to 0$, the formula gives infinity, and a new theory is needed, fracture mechanics. Read the other way, it explains why a growing crack can be stopped by drilling a hole at its tip.

How dangerous is $K_t = 3$? Under one steady load a ductile metal yields a little at the peak and passes the load on to its neighbours, so designers often ignore it. Glass and cast iron cannot do that, and under repeated loads no metal can: cracks begin at such places. Practical cases, such as holes in narrow plates, are treated in [Axial Loading](./axial_loading.md#stress-concentration-in-a-finite-plate).

## Where These Formulas Stop

Equilibrium and Cauchy's formula hold for any material, elastic or not. The strain formulas require small displacement gradients: at a strain of 1% they are in error by about 1% of the strain. Hooke's law ends at the yield strength, and in the form given here it applies only to isotropic materials. Wood, rolled composites and single crystals need more constants. And stress itself is an average over many grains; within the grains of a metal, over tens of micrometres, the actual forces vary considerably.

## Related Scripts

- [Mohr's Circle for Plane Stress](../../../scripts/algorithms/materials_mohr_circle/): transforms a 2D plane-stress state and draws Mohr's circle with the given, rotated, principal and maximum-shear stress elements.
- [Kirsch Stress Field Around a Hole](../../../scripts/plots/materials_kirsch_hole/): plots the closed-form Kirsch stress field around a circular hole in a plate under uniaxial tension and shows the stress concentration factor of 3 at the hole edge.
- [Failure Envelopes in the Principal-Stress Plane](../../../scripts/plots/beams_failure_envelopes/): draws the Tresca, von Mises, maximum-normal-stress and Coulomb–Mohr envelopes in the plane-stress principal-stress plane and computes the safety factor of example load points under each criterion.
- [Stress-Strain Curves](../../../scripts/plots/materials_stress_strain_curves/): draws model engineering and true stress–strain curves of a ductile and a brittle material.

## Exercises

**Exercise 1.** The glue in the rod of the first section ($\sigma = 159.2$ MPa straight across) is to be sheared by no more than 40 MPa. Which angles of the glue line are allowed? What is the normal stress at the limits?

<details>
<summary>Answer</summary>

$\frac12\sigma\sin2\theta \le 40$ gives $\sin2\theta \le 0.503$, so $2\theta \le 30.2^\circ$ or $2\theta \ge 149.8^\circ$. The normal of the glue line may be up to $15.1^\circ$ away from the axis, where $\sigma_n = 159.2\cos^2 15.1^\circ = 148.4$ MPa, or at least $74.9^\circ$, where $\sigma_n = 10.8$ MPa. The second, a long slanted joint, is called a scarf joint. It relieves the glue in both respects.

</details>

**Exercise 2.** A steel element ($E = 200$ GPa, $\nu = 0.3$) carries $\sigma_x = 100$ MPa, $\sigma_y = -50$ MPa and $\sigma_z = 0$. Find the three normal strains and the volumetric strain.

<details>
<summary>Answer</summary>

```math
\varepsilon_x = \frac{100 - 0.3(-50)}{200\,000} = 5.75 \times 10^{-4}, \quad
\varepsilon_y = \frac{-50 - 0.3(100)}{200\,000} = -4.00 \times 10^{-4}, \quad
\varepsilon_z = \frac{0 - 0.3(100 - 50)}{200\,000} = -7.5 \times 10^{-5}
```

$\varepsilon_v = 1.0 \times 10^{-4}$. The strain in $z$ is not zero although $\sigma_z = 0$, because of the Poisson effect. As a check, $`\varepsilon_v = (1 - 2\nu)(\sigma_x + \sigma_y + \sigma_z)/E = 0.4 \times 50/200\,000`$.

</details>

**Exercise 3.** At a point in plane stress, $\sigma_x = 60$ MPa, $\sigma_y = 20$ MPa and $\tau_{xy} = 25$ MPa. Find the normal stress on the plane at $\theta = 45^\circ$, the principal stresses and the principal angle, the maximum in-plane and absolute maximum shear stresses, and the factors of safety against yield ($\sigma_Y = 250$ MPa) by Tresca and by von Mises.

<details>
<summary>Answer</summary>

$\sigma_{x'}(45^\circ) = 40 + 20\cos 90^\circ + 25\sin 90^\circ = 65$ MPa.

$C = 40$ MPa and $R = \sqrt{20^2 + 25^2} = 32.0$ MPa, so $\sigma_1 = 72.0$ MPa and $\sigma_2 = 8.0$ MPa, with $\theta_p = \frac{1}{2}\arctan(50/40) = 25.7^\circ$.

The maximum in-plane shear is $R = 32.0$ MPa. Both principal stresses are tensile and $\sigma_3 = 0$, so $\tau_{\mathrm{abs}} = (72.0 - 0)/2 = 36.0$ MPa.

Tresca: $n = 250/(72.0 - 0) = 3.47$. von Mises:

```math
\sigma_{\mathrm{vM}} = \sqrt{72.0^2 - 72.0 \times 8.0 + 8.0^2} = 68.4 \text{ MPa} \implies n = 3.66
```

Using the in-plane shear $R$ instead of $\tau_{\mathrm{abs}}$ in Tresca would overestimate the safety factor by 12%.

</details>

**Exercise 4.** A large plate with a small circular hole carries remote stresses $\sigma_x = 100$ MPa and $\sigma_y = 50$ MPa. Using the Kirsch solution and superposition, find the largest and smallest hoop stress on the hole edge and where they occur. What would they be if the plate were in equal biaxial tension of 100 MPa?

<details>
<summary>Answer</summary>

The load along $x$ contributes $100(1 - 2\cos 2\theta)$. The load along $y$ is the same solution rotated by $90^\circ$, $50(1 + 2\cos 2\theta)$. The sum is

```math
\sigma_{\theta\theta} = 150 - 100\cos 2\theta \ \text{MPa}
```

The maximum, 250 MPa, is at $\theta = 90^\circ$ (on the $y$ axis, across the larger load); the minimum, 50 MPa, is at $\theta = 0$. For equal biaxial tension of 100 MPa the hoop stress is 200 MPa all round the hole ($K_t = 2$).

</details>

## References

- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Hibbeler, R. C., *Mechanics of Materials*, 10th ed., Pearson, 2017.
- Beer, F. P., Johnston, E. R., DeWolf, J. T., and Mazurek, D. F., *Mechanics of Materials*, 7th ed., McGraw-Hill Education, 2015.
- Timoshenko, S. P., and Goodier, J. N., *Theory of Elasticity*, 3rd ed., McGraw-Hill, 1970.
- Budynas, R. G., and Nisbett, J. K., *Shigley's Mechanical Engineering Design*, 11th ed., McGraw-Hill Education, 2020.
- Pilkey, W. D., and Pilkey, D. F., *Peterson's Stress Concentration Factors*, 3rd ed., Wiley, 2008.
- Kirsch, G., "Die Theorie der Elastizität und die Bedürfnisse der Festigkeitslehre", *Zeitschrift des Vereines deutscher Ingenieure*, 42, 1898.
- Inglis, C. E., "Stresses in a plate due to the presence of cracks and sharp corners", *Transactions of the Institution of Naval Architects*, 55, 219–241, 1913.
