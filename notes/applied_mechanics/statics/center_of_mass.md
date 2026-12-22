# Center of Mass and Centroids

Why does a double-decker bus not fall over? It is tall and narrow, and on a cambered road it leans visibly. Yet it is far more stable than it looks, because what counts is not how high the bus is but how high its weight sits. The engine, the axles and the chassis are all near the road.

To make that precise we need one point: the **centre of mass**, where the weight of the whole body may be thought to act. This note finds that point for things made of a few parts, for plates with holes and for shapes with curved edges. It ends with a closely related quantity that says how stiff a shape is.

## Balancing a Bus

Two people of 60 and 40 kg sit on a seesaw. It balances if the support is nearer to the heavier one, at the average of their positions weighted by mass. The same average works for any collection of masses $m_i$ at positions $\mathbf{r}_i$:

$$
\bar{\mathbf{r}} = \frac{\sum m_i \mathbf{r}_i}{\sum m_i}
$$

This is the point about which the weights have no total moment, and so the point where a single force $\sum m_i g$ may replace them all, as for the columns on a slab in [Force Systems](../fundamentals/force_systems.md). It assumes that gravity is the same all over the body, which is true to better than a part in ten thousand for anything less than 300 m tall.

Take a bus of 10 t whose own centre of mass is 1.2 m above the road. (All numbers of this example are illustrative.) Forty passengers of 70 kg sit upstairs, their centres of mass at 3.0 m. Then

$$
\bar{h} = \frac{10 \times 1.2 + 2.8 \times 3.0}{12.8} = 1.59\ \text{m}
$$

The bus tips sideways when the vertical through this point passes outside the wheels. With 2.1 m between the wheels, that takes a slope with $\tan\alpha = 1.05/\bar{h}$: $41^\circ$ for the empty bus, $33^\circ$ with a full upper deck.

![A bus on a slope with its centre of mass over the lower wheel, and the tipping slope against the number of passengers](../../../scripts/plots/statics_composite_centroid/bus_tilt.png)

On the left the bus stands on the slope of $33^\circ$. The red line, for the loaded bus, just passes through the lower wheel, while the blue one of the empty bus still falls inside the track. On the right, passengers on the lower deck hardly change anything, since they sit near the height of the centre of mass. The same people upstairs cost eight degrees. A real bus leans on its springs, which moves the point further out, and tips earlier than a rigid one.

## Centroids

If a body has the same density throughout, the density cancels from the average, and only the shape is left. The point is then called the **centroid**. For a flat shape of area $A$,

```math
\bar{x} = \frac{1}{A}\int x\,dA, \qquad \bar{y} = \frac{1}{A}\int y\,dA
```

An axis of symmetry always contains the centroid, since every piece on one side is balanced by its mirror image. Two axes of symmetry settle the matter without calculation. The centroid need not lie in the material: that of a ring is in the hole.

### From strips to an integral

What does the integral mean in practice? Take the area under the parabola $y = h(x/b)^2$, with $b = 4$ m and $h = 3$ m. Cut it into four strips of 1 m and treat each as a rectangle, with the height of the curve at its middle.

| Strip, middle at $x$ | Height | Area | Area × $x$ | Area × half the height |
| --- | --- | --- | --- | --- |
| 0.5 | 0.047 | 0.047 | 0.023 | 0.001 |
| 1.5 | 0.422 | 0.422 | 0.633 | 0.089 |
| 2.5 | 1.172 | 1.172 | 2.930 | 0.687 |
| 3.5 | 2.297 | 2.297 | 8.039 | 2.638 |
| Sum |  | 3.938 | 11.625 | 3.415 |

So $\bar{x} \approx 11.625/3.938 = 2.95$ m and $\bar{y} \approx 3.415/3.938 = 0.87$ m. With ever thinner strips the sums become integrals:

```math
A = \int_0^b \frac{h}{b^2}x^2\,dx = \frac{bh}{3}, \qquad \bar{x} = \frac{1}{A}\int_0^b \frac{h}{b^2}x^3\,dx = \frac{3b}{4}, \qquad \bar{y} = \frac{1}{A}\int_0^b \frac{1}{2}\left(\frac{h}{b^2}x^2\right)^2 dx = \frac{3h}{10}
```

or exactly 3.00 and 0.90 m.

![Four strips under a parabola with their centres, and the error of the centroid against the number of strips](../../../scripts/plots/statics_composite_centroid/strip_centroid.png)

Four strips are within 2% for $\bar{x}$ and 4% for $\bar{y}$. Each doubling of their number divides the error by four. Mind the factor of one half in the last integral. A strip has its own centre at half its height; to use $y$ instead of $y/2$ is the usual slip, and doubles $\bar{y}$.

The same procedure gives the shapes that keep coming back.

| Shape | Area | $\bar{x}$ | $\bar{y}$ |
| --- | --- | --- | --- |
| rectangle $b \times h$, corner at the origin | $bh$ | $b/2$ | $h/2$ |
| right triangle, legs $b$ along $x$ and $h$ along $y$ | $bh/2$ | $b/3$ | $h/3$ |
| semicircle of radius $r$, diameter on the $x$ axis | $\pi r^2/2$ | 0 | $4r/(3\pi)$ |
| quarter circle of radius $r$ | $\pi r^2/4$ | $4r/(3\pi)$ | $4r/(3\pi)$ |
| sector of radius $r$ and half-angle $\alpha$, axis along $x$ | $\alpha r^2$ | $2r\sin\alpha/(3\alpha)$ | 0 |
| area under $y = h(x/b)^2$ | $bh/3$ | $3b/4$ | $3h/10$ |
| semicircular wire of radius $r$ | $\pi r$ (length) | 0 | $2r/\pi$ |

## Shapes Made of Parts

Most engineering shapes are put together from these. A T-section has a web of 20 mm × 80 mm and on top of it a flange of 120 mm × 20 mm. The web has 1600 mm² with its centre at 40 mm, the flange 2400 mm² with its centre at 90 mm. So

$$
\bar{y} = \frac{1600 \times 40 + 2400 \times 90}{4000} = 70\ \text{mm}
$$

![A T-section and a plate with a hole and a cut corner, with the centres of the parts and of the whole](../../../scripts/plots/statics_composite_centroid/statics_composite_centroid.png)

What about holes? A plate with a hole is a full plate from which something has been taken away, so the hole enters the same sum with a *negative* area. The plate on the right is a rectangle of 200 mm × 120 mm with a semicircular end of 60 mm radius, a hole of 40 mm diameter and a corner cut off with legs of 60 mm.

| Part | Area (mm²) | $x$ (mm) | $y$ (mm) |
| --- | --- | --- | --- |
| rectangle | 24 000 | 100 | 60 |
| semicircle | 5654.9 | $200 + 4(60)/(3\pi) = 225.5$ | 60 |
| hole | −1256.6 | 200 | 60 |
| corner | −1800 | 20 | 20 |
| Sum | 26 598 | 127.4 | 62.7 |

The sums are weighted ones: $\bar{x} = \sum A_ix_i/\sum A_i$. Check them against the picture. The missing corner at the lower left pushes the centroid up and to the right, and up is possible only because of it, since everything else is symmetric about $y = 60$ mm. The script repeats the calculation from the exact outline of the plate, with a formula that knows nothing about parts, and agrees to all printed digits.

All coordinates in such a table must be measured from the same origin.

## Pappus's Shortcut

Turn a flat shape about an axis in its plane, one that does not cut it. It sweeps out a solid. A small piece $dA$ at distance $y$ from the axis travels along a circle of length $2\pi y$ and sweeps the volume $`2\pi y\,dA`$. Add them all up and the integral for the centroid appears:

$$
V = 2\pi \bar{y} A
$$

The volume is the area times the path of its centroid. In the same way a line of length $\ell$ sweeps out a surface of $2\pi\bar{y}\ell$.

A ring with a circular section of radius $r = 3$ mm, bent to a mean radius of $R = 50$ mm, has the volume $2\pi R \cdot \pi r^2 = 8883$ mm³ and the surface $2\pi R \cdot 2\pi r = 5922$ mm². That is an O-ring, computed in one line.

It works backwards too. We know the volume of a sphere, and a sphere is a semicircle turned about its diameter. So $\tfrac{4}{3}\pi r^3 = 2\pi\bar{y} \cdot \tfrac{1}{2}\pi r^2$, which gives the $4r/(3\pi)$ of the table.

## Why Centroids Matter Elsewhere

The resultant of a [distributed load](../fundamentals/force_systems.md) goes through the centroid of its diagram. The force of still water on a flat plate is the pressure at the centroid of the plate times its area. But it does not *act* there. It acts deeper, because the pressure grows downwards, at the [centre of pressure](../../fluid_mechanics/fluid_statics/hydrostatics.md). And in a bent beam, the fibre that is neither stretched nor squeezed runs through the centroid of the cross-section.

## The Second Moment: How Far Is It Spread?

Lay a ruler flat between two books and it sags under its own weight. Put it on edge and it does not. Its area is the same. What differs is how far the material lies from the middle. The measure is

```math
I_x = \int y^2\,dA
```

with $y$ measured from the axis of bending. For a rectangle of width $b$ and height $h$ about its middle, $I = bh^3/12$. The ruler, 30 mm × 1 mm, has 2.5 mm⁴ lying flat and 2250 mm⁴ on edge, 900 times as much.

For a shape made of parts we need the second moment of each part about the centroid of the whole, not about its own. Write $y = d + y'$, where $y'$ is measured from the centre of the part. Then

```math
\int (d + y')^2\,dA = d^2A + 2d\int y'\,dA + \int y'^2\,dA = I_c + Ad^2
```

because $`\int y'\,dA = 0`$ about the part's own centroid. This is the **parallel-axis theorem**. For the T-section,

- the flange is 20 mm above the centroid: $120 \times 20^3/12 + 2400 \times 20^2 = 1.040 \times 10^6$ mm⁴;
- the web is 30 mm below it: $20 \times 80^3/12 + 1600 \times 30^2 = 2.293 \times 10^6$ mm⁴.

Together $I = 3.33 \times 10^6$ mm⁴. Of this, 72% comes from the terms $Ad^2$. Leaving them out, the classic mistake, would understate the stiffness of the section by more than a factor of three. They are also the reason why I-beams carry their material at the top and bottom.

The theorem works only from or to the centroid. To go from one axis to another when neither is central, go through the centroid.

The use of $I$ is the subject of [Bending of Beams](../strength_materials/beam_bending.md) and [Column Buckling](../strength_materials/buckling.md). For [twisted](../strength_materials/torsion.md) round shafts the distance is measured from the axis of the shaft, and $`J = \int r^2\,dA = I_x + I_y`$ takes its place.

## Related Scripts

- [Composite Centroid](../../../scripts/plots/statics_composite_centroid/): computes the bus, the strips, the T-section and the plate, and checks the plate against its exact outline.

## Exercises

**Exercise 1.** Derive the height of the centroid of a semicircle by integration in polar coordinates.

<details>
<summary>Answer</summary>

With $`dA = \rho\,d\rho\,d\theta`$ and $y = \rho\sin\theta$:

```math
\int y\,dA = \int_0^r \rho^2\,d\rho \int_0^\pi \sin\theta\,d\theta = \frac{2r^3}{3}, \qquad \bar{y} = \frac{2r^3/3}{\pi r^2/2} = \frac{4r}{3\pi} = 0.424\,r
```

</details>

**Exercise 2.** How many passengers may sit on the upper deck before the tipping slope of the bus falls below $35^\circ$?

<details>
<summary>Answer</summary>

$\bar{h}$ may be at most $1.05/\tan 35^\circ = 1.4996$ m. With $n$ passengers, $12 + 0.21n = 1.4996(10 + 0.07n)$, so $0.1050n = 2.996$ and $n = 28.5$. At most 28.

</details>

**Exercise 3.** Use Pappus to find the volume of a cone of base radius $r$ and height $h$, and the surface of a sphere.

<details>
<summary>Answer</summary>

A right triangle with area $rh/2$ turns about the leg $h$; its centroid is $r/3$ from it: $V = 2\pi(r/3)(rh/2) = \pi r^2h/3$.

A semicircular wire of length $\pi r$ has its centroid at $2r/\pi$: the surface is $2\pi(2r/\pi)(\pi r) = 4\pi r^2$.

</details>

**Exercise 4.** A tube with outer dimensions 60 mm × 100 mm has walls 5 mm thick. Find its second moment about the horizontal middle axis, and compare it with that of a solid square bar of the same area.

<details>
<summary>Answer</summary>

Subtract the hole, 50 mm × 90 mm, whose centre is the same: $I = (60 \times 100^3 - 50 \times 90^3)/12 = 1.96 \times 10^6$ mm⁴. No $Ad^2$ is needed.

The area is $6000 - 4500 = 1500$ mm². A square bar with this area has $I = A^2/12 = 1.875 \times 10^5$ mm⁴. The tube is ten times stiffer for the same weight.

</details>

**Exercise 5.** A rectangular gate 2 m wide and 3 m tall has its top edge 1 m below the surface of a reservoir. Find the force of the water and the depth at which it acts, $h_c + I_c/(Ah_c)$ with $h_c$ the depth of the centroid.

<details>
<summary>Answer</summary>

$h_c = 2.5$ m and $A = 6$ m², so $F = 9.81 \times 2.5 \times 6 = 147$ kN. With $I_c = 2 \times 3^3/12 = 4.5$ m⁴ the depth is $2.5 + 4.5/15 = 2.8$ m, 0.3 m below the centroid.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., and Mazurek, D. F., *Vector Mechanics for Engineers: Statics*, 12th ed., McGraw-Hill Education, 2019.
- Meriam, J. L., Kraige, L. G., and Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- White, F. M., *Fluid Mechanics*, 8th ed., McGraw-Hill Education, 2016.
