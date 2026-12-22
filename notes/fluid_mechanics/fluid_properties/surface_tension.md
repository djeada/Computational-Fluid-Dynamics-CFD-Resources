# Surface Tension

Water climbs up a thin glass tube, against gravity and without a pump. Mercury in the same tube sinks below its own level. A small drop on a waxed car is a bead, and a large one is a puddle. A water strider stands on a pond as if it had a skin.

One property explains all of these: a liquid surface pulls on its own edges. This note says where the pull comes from, turns it into a pressure difference across curved surfaces, and uses that to compute how high liquids climb and what shape drops take.

## Why a Surface Pulls

Molecules in a liquid attract each other. One in the interior has neighbours on all sides. One at the surface has neighbours only below and beside it, so it misses part of the attraction, and its energy is higher. To make new surface, molecules have to be brought from the interior to the outside, and that costs work. The work per unit area is the **surface tension** $\sigma$, in $\text{J/m}^2$.

A liquid left to itself sheds this energy by making its surface as small as it can. That is why small drops are spheres.

The same number is also a force per length. Dip a rectangular wire frame in soap solution, with one side, of length $L$, free to slide. The film pulls the slider inward. Move the slider out by $dx$, and the film gains an area $`2L\,dx`$, because it has a front and a back. The work done is $`F\,dx = \sigma \cdot 2L\,dx`$, so

$$
F = 2\sigma L
$$

Each surface pulls with a force $\sigma$ on every metre of its edge, whether the film is large or small. This is where a liquid surface differs from a rubber sheet, which pulls harder the more it is stretched.

| liquid in air at 20 °C | $\sigma$ \[N/m\] |
| --- | --: |
| water | $0.0728$ |
| soapy water | about $0.025$ |
| mercury | $0.485$ |

The value drops as the liquid gets hotter. For water it goes from $0.076\ \text{N/m}$ at 0 °C to $0.059\ \text{N/m}$ at 100 °C. Soap lowers it by collecting at the surface.

## Pressure in a Droplet

Because its skin pulls inward, a droplet is under pressure. To find how much, cut the droplet in half in your mind and look at the forces on one half.

![A water drop of one millimetre radius, and one half of it with the pull along the rim and the pressure on the cut face](../../../scripts/plots/pressure_difference_across_spherical_droplet/pressure_difference_across_spherical_droplet.png)

The other half pulls on it along the rim, whose length is $2\pi R$, with a force $\sigma\cdot 2\pi R$. The liquid of the other half also presses on the cut face, of area $\pi R^2$, with the pressure in excess of the outside, $\Delta p$. The half drop does not move, so

$$
\Delta p \cdot \pi R^2 = \sigma \cdot 2\pi R
\qquad \Longrightarrow
\qquad \Delta p = \frac{2\sigma}{R}
$$

For a water drop of $R = 1\ \text{mm}$ this is $2 \times 0.0728/10^{-3} = 146\ \text{Pa}$, the pressure under $15\ \text{mm}$ of water. A soap bubble has two surfaces, so for it $\Delta p = 4\sigma/R$.

![Pressure jump against radius for a water drop and a soap bubble](../../../scripts/plots/pressure_difference_across_spherical_droplet/laplace_pressure.png)

The smaller the drop, the larger the pressure. The blue line crosses one atmosphere at $R = 1.4\ \mu\text{m}$. This has consequences for bubbles. For a tiny vapour bubble to grow in a liquid, its pressure has to overcome $2\sigma/R$, which is enormous at the start. Very pure water can therefore be heated far above 100 °C before it boils, and boiling normally begins at scratches in the pot, where larger pockets of gas are trapped. If two bubbles of different size are connected, the small one empties into the large one.

A surface that is not a sphere has two radii of curvature, $R_1$ and $R_2$, measured in two perpendicular planes. Each contributes a pressure $\sigma/R$:

$$
\Delta p = \sigma\left(\frac{1}{R_1} + \frac{1}{R_2}\right)
$$

This is the **Young–Laplace equation**. The higher pressure is always on the inside of the curve. A cylindrical jet has $R_2 = \infty$, hence $\Delta p = \sigma/R$, and a flat surface has no pressure jump at all.

## Where Liquid Meets a Wall

At the edge of a drop on a table three surfaces meet: liquid–gas, solid–liquid and solid–gas. Each has its own energy per area, and each pulls on the contact line. The line can move along the solid, so the pulls along the solid must balance:

$$
\sigma_{SG} = \sigma_{SL} + \sigma \cos\theta
$$

This is **Young's equation**. It fixes the **contact angle** $\theta$, measured inside the liquid. If the solid attracts the liquid strongly (*adhesion*), $\theta$ is below $90^\circ$ and the liquid is said to wet the wall. If the liquid prefers its own company (*cohesion*), $\theta$ is above $90^\circ$. Water on very clean glass has an angle close to $0^\circ$, on wax a little over $100^\circ$, and mercury on glass about $140^\circ$. Dirt, roughness and motion change the angle by tens of degrees, so in practice it is the least certain number in any calculation of this kind.

## Capillary Rise

Dip a narrow glass tube in water. The water meets the wall at a small angle, so the surface in the tube has to curve. A curved surface means a pressure jump: the water just below it is at less than atmospheric pressure. The water outside, at the same height, is at atmospheric pressure, and pushes the column up until its weight makes up the difference.

![Water standing 6.8 mm high in a tube of 2 mm radius, and mercury 2.4 mm below its outside level](../../../scripts/plots/meniscus_behavior/meniscus_behavior.png)

The height follows from a balance of forces on the raised column. The surface pulls up along the wall, on a line of length $2\pi r$, with the vertical component $\sigma\cos\theta$. The weight of the column is $\rho g \pi r^2 h$. So

$$
\sigma\cos\theta \cdot 2\pi r = \rho g \pi r^2 h
\qquad \Longrightarrow
\qquad h = \frac{2\sigma\cos\theta}{\rho g r}
$$

This is **Jurin's law**. For $\theta > 90^\circ$ the cosine is negative, and the liquid is pushed down.

**Example.** For water in a tube of radius $r = 2\ \text{mm}$, with $\theta = 0$ and $\rho = 998\ \text{kg/m}^3$,

$$
h = \frac{2 \times 0.0728}{998 \times 9.81 \times 0.002} = 7.4\ \text{mm}
$$

The figure, which is drawn to scale from the exact solution, shows $6.8\ \text{mm}$. The difference is the liquid in the curved part near the wall. Jurin's law measures $h$ as if the surface were flat, but the meniscus holds extra liquid above its lowest point. In a narrow tube the surface is a hemisphere, and the liquid between it and the plane through its bottom has the same volume as a layer of thickness $r/3$. Subtract that and $7.4 - 0.7 = 6.8\ \text{mm}$.

![Exact height and Jurin's law against tube radius, for water and mercury](../../../scripts/plots/meniscus_behavior/capillary_rise.png)

For a tube of $1\ \text{mm}$ radius Jurin's law is 2% too high. At $5\ \text{mm}$ it is wrong by more than half. Something other than the radius of the tube must be setting the scale.

## Surface Tension Against Gravity

That scale comes from comparing the two pressures at work. Over a size $L$, surface tension creates pressure differences of about $\sigma/L$, and gravity of about $\rho g L$. They are equal at the **capillary length**

$$
\ell_c = \sqrt{\frac{\sigma}{\rho g}}
$$

which is $2.7\ \text{mm}$ for water and $1.9\ \text{mm}$ for mercury. The square of the ratio $L/\ell_c$ is the **Bond number**, $Bo = \rho g L^2/\sigma$. Below $\ell_c$ surface tension decides the shape of a liquid, and above it gravity does.

![Water drops of 1 to 1000 microlitres on a surface with contact angle 100 degrees, drawn to scale](../../../scripts/plots/pressure_difference_across_spherical_droplet/drop_shapes.png)

These four drops come from solving the Young–Laplace equation with the pressure increasing downward. The first, $1.5\ \text{mm}$ wide, is part of a sphere. The last holds a thousand times as much water, yet it is only five times as high: $4.4\ \text{mm}$ against $0.84\ \text{mm}$. More water makes it wider, but hardly thicker.

The limiting thickness $e$ of a wide puddle follows from a balance at its edge. The water pressure pushes the edge outward with $`\int_0^e \rho g z\,dz = \frac12\rho g e^2`$ per metre of edge. Surface tension holds it back with $\sigma + \sigma_{SL} - \sigma_{SG}$, which by Young's equation is $\sigma(1 - \cos\theta)$. Setting them equal gives

$$
e = 2\ell_c \sin \frac{\theta}{2}
$$

For $\theta = 100^\circ$ this is $4.2\ \text{mm}$, the dashed line. (The largest drop is a little above it because its edge is also curved when seen from the top.)

## Surface Tension Against Motion

A drop that moves through air is flattened by the pressure of the oncoming stream, about $\rho_a U^2$. Surface tension resists with $\sigma/D$. Their ratio is the **Weber number**

$$
We = \frac{\rho_a U^2 D}{\sigma}
$$

Experiments show that drops break up when $We$ exceeds roughly 12. That sets a limit to the size of raindrops. At its terminal speed the drag on a drop equals its weight,

$$
C_D \frac{\rho_a U^2}{2} \frac{\pi D^2}{4} = \rho g \frac{\pi D^3}{6}
\qquad \Longrightarrow
\qquad \rho_a U^2 = \frac{4\rho g D}{3 C_D}
$$

Insert this in $We = 12$, with $C_D \approx 0.6$ for a flattened drop:

```math
D = \sqrt{\frac{12 \times 3\, C_D\, \sigma}{4\rho g}} = 6.3\ \text{mm}
```

The density of the air has dropped out. Raindrops larger than about six millimetres are indeed very rare.

At small scales and low speeds viscosity is the competitor instead. The **capillary number** $Ca = \mu U/\sigma$ compares the two. Water flowing at $1\ \text{mm/s}$ through a microchannel has $Ca = 1.4\times10^{-5}$, so there surface tension wins by a wide margin.

## When $\sigma$ Is Not Constant

If the temperature or the amount of soap varies along a surface, so does the pull. The stronger side drags the surface, and the liquid beneath it, towards itself. This is the **Marangoni effect**. It drives the "tears" that run down the inside of a wine glass, stirs molten metal in a weld, and lets a drop of detergent chase a film of grease across a plate.

The theory in this note treats the surface as having no thickness. In reality the density changes over a few molecular diameters, about a nanometre. For drops smaller than roughly ten nanometres $\sigma$ itself begins to depend on the radius.

In a CFD code the pressure jump is usually spread over a few cells as a force $\sigma\kappa\nabla\alpha$, where $\kappa$ is the curvature and $\alpha$ the volume fraction of liquid. The curvature is hard to compute accurately on a mesh, and errors in it drive small false currents around a drop that ought to be at rest. A stationary drop, whose exact pressure is $2\sigma/R$, is therefore the standard first test.

## Related Scripts

- [Meniscus Behavior](../../../scripts/plots/meniscus_behavior/): computes the exact meniscus of water and of mercury in a glass tube and compares its height with Jurin's law.
- [Pressure Difference Across a Spherical Droplet](../../../scripts/plots/pressure_difference_across_spherical_droplet/): draws the force balance behind the Young-Laplace pressure jump and computes the exact shapes of water drops resting on a surface.

## Exercises

**Exercise 1.** Derive $\Delta p = 2\sigma/R$ from energy instead of forces: let the drop grow by $dR$ and equate the work done by the pressure difference with the energy of the new surface. What is $\Delta p$ in a water droplet of $R = 1\ \mu\text{m}$, and in a soap bubble of $R = 2\ \text{cm}$?

<details>
<summary>Answer</summary>

The work is $`\Delta p\,dV = \Delta p\,4\pi R^2 dR`$, and the new surface costs $`\sigma\,dA = \sigma\,8\pi R\,dR`$. Equating them gives $\Delta p = 2\sigma/R$.

For the droplet, $\Delta p = 2 \times 0.0728/10^{-6} = 1.46\times10^5$ Pa, or $1.44$ atm. For the bubble, with two surfaces, $\Delta p = 4 \times 0.025/0.02 = 5$ Pa.

</details>

**Exercise 2.** Mercury ($\sigma = 0.485$ N/m, $\rho = 13534$ kg/m³) meets glass at $140^\circ$. Find the change of level in a tube of radius $1\ \text{mm}$. Why do precise mercury barometers use wide tubes?

<details>
<summary>Answer</summary>

```math
h = \frac{2 \times 0.485 \times \cos 140^\circ}{13534 \times 9.81 \times 0.001} = -5.6\ \text{mm}
```

The mercury stands $5.6$ mm too low, which would be read as an error of $5.6$ mm in $760$. In a tube of $10$ mm radius the exact depression is less than $0.1$ mm.

</details>

**Exercise 3.** The water-carrying vessels in a tree trunk have radii of about $20\ \mu\text{m}$. How high would capillarity lift water in them? What radius would be needed for a tree $30\ \text{m}$ tall?

<details>
<summary>Answer</summary>

$h = 2 \times 0.0728/(998 \times 9.81 \times 2\times10^{-5}) = 0.74$ m. The vessels alone cannot lift water to the crown. For $30$ m the radius must be $2 \times 0.0728/(998 \times 9.81 \times 30) = 0.50\ \mu\text{m}$. The menisci that hold up the water in a tree are in the much finer pores of the leaves, and evaporation there keeps the water moving.

</details>

**Exercise 4.** Find the Bond number of water drops of size $1\ \text{mm}$ and $1\ \text{cm}$. On a space station, where the effective gravity is about $10^{-6}g$, how large is the capillary length?

<details>
<summary>Answer</summary>

$Bo = 998 \times 9.81 \times 10^{-6}/0.0728 = 0.13$ for the small drop, which stays round, and $13$ for the large one, which is flat.

$\ell_c$ grows like $1/\sqrt{g}$, so it is $1000$ times larger than on Earth: $2.7$ m. All the water an astronaut is likely to spill forms one ball.

</details>

## References

- P.-G. de Gennes, F. Brochard-Wyart, D. Quéré, *Capillarity and Wetting Phenomena: Drops, Bubbles, Pearls, Waves*, Springer, 2004.
- A. W. Adamson, A. P. Gast, *Physical Chemistry of Surfaces*, 6th ed., Wiley, 1997.
- G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
