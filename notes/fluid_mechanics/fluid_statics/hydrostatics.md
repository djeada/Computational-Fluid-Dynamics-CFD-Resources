# Hydrostatics

Your ears hurt at the bottom of a three-metre pool, and it makes no difference whether the pool is a large basin or a narrow well. A steel ship floats, and a steel nail sinks. A loaded barge can ride perfectly level all day and then roll over when one more container is put on top.

All three follow from a single idea. In a fluid at rest nothing slides, so there is no friction, and the only forces left are pressure and weight. They must balance for every parcel. This note derives that balance, applies it to water and air, adds up the pressure on walls and bodies, and ends with the question of when a floating body stays upright.

## The Balance

Cut out a thin horizontal slab of fluid in your mind, with area $A$ and thickness $\Delta z$, where $z$ points upward. Three vertical forces act on it: the pressure from below, $p(z)A$, upward; the pressure from above, $p(z+\Delta z)A$, downward; and its weight, $\rho g A\Delta z$. The slab is at rest, so

$$
p(z)A - p(z + \Delta z)A - \rho g A \Delta z = 0
\qquad \Longrightarrow
\qquad \frac{dp}{dz} = -\rho g
$$

Horizontally there is no weight to balance, so the pressure on two opposite sides must be equal. **In a connected fluid at rest, the pressure is the same at all points of the same height.** The shape of the container does not enter.

For a liquid the density $\rho$ is practically constant, and the equation integrates at once. At depth $h$ below a surface where the pressure is $p_0$,

$$
p = p_0 + \rho g h
$$

![Absolute pressure against depth in water, split into the share of the air and the share of the water](../../../scripts/plots/pressure_variation_with_depth/pressure_variation_with_depth.png)

The gray part is the weight of the atmosphere resting on each square metre, and the blue part is the weight of the water. At a depth of $10.3\ \text{m}$ the two are equal. The part above atmospheric pressure, $\rho g h$, is called the **gauge pressure**, because it is what most instruments show. At the bottom of the three-metre pool it is $1000 \times 9.81 \times 3 = 29.4\ \text{kPa}$. The skin of an eardrum, with an area of less than a square centimetre, carries a load of about two newtons.

Two old inventions use this formula directly.

A **barometer** is a tube closed at the top and standing in mercury. Above the mercury there is a vacuum, so the column is held up by the atmosphere alone. Its height is $h = p_0/(\rho g) = 101325/(13595 \times 9.81) = 0.760\ \text{m}$. With water it would be $10.3\ \text{m}$, which is why no suction pump can lift water higher than that.

A **hydraulic lift** uses the fact that raising the pressure at one place raises it by the same amount everywhere, as Pascal pointed out. Push with $200\ \text{N}$ on a piston of $5\ \text{cm}^2$. The pressure rises by $400\ \text{kPa}$, and a piston of $250\ \text{cm}^2$ elsewhere in the same oil pushes with $10\ \text{kN}$, enough to lift a small car. Nothing is gained for free: the small piston has to travel fifty times as far.

## The Atmosphere

Air is compressible, so its density depends on the pressure we want to find. With the ideal-gas law, $\rho = p/(RT)$, the balance becomes

```math
\frac{dp}{dz} = -\frac{g}{RT}\, p
```

At a constant temperature the pressure falls by the same *fraction* in each metre, so the solution is an exponential:

$$
p = p_0 e^{-z/H},
\qquad H = \frac{RT}{g} = \frac{287 \times 288.15}{9.81} = 8.4\ \text{km}
$$

$H$ is called the scale height. In the lower atmosphere the temperature actually falls, by about $6.5\ \text{K}$ per kilometre. With $T = T_0 - \Gamma z$ the equation can still be integrated and gives $p = p_0(1 - \Gamma z/T_0)^{g/(R\Gamma)}$, with an exponent of $5.26$. This is the **standard atmosphere** that altimeters are built on.

![Pressure against altitude for the standard atmosphere, a constant temperature and a constant density](../../../scripts/plots/pressure_variation_with_depth/atmosphere_pressure.png)

Compare the three curves at the height of Everest. The standard atmosphere gives $31\ \text{kPa}$, less than a third of the value at sea level. The constant-temperature formula gives $35\ \text{kPa}$, not bad for one line of algebra. If air had a constant density, the atmosphere would end at $8.4\ \text{km}$, below the summit. In the first few hundred metres, however, all three agree, and for a building it is fine to use $p_0 - \rho g z$.

## Forces on Walls

On a horizontal plate the pressure is uniform, and the force is pressure times area. On a wall it grows with depth, so the force has to be summed strip by strip.

Take a vertical gate of width $b$ that reaches from depth $h_1$ to $h_2$. The atmosphere presses on the water and also on the dry side of the gate, and these two contributions cancel. Only the gauge pressure counts. A strip of height $dh$ at depth $h$ carries $`\rho g h\,b\,dh`$, so

```math
F = \int_{h_1}^{h_2} \rho g h\, b\, dh = \rho g b\, \frac{h_2^2 - h_1^2}{2}
```

This equals the area of the gate times the pressure at its middle. That is true for any flat surface: $F = \rho g h_c A$, with $h_c$ the depth of the centroid.

The force does not *act* at the centroid, though. The lower strips carry more. The point where a single force would have the same turning effect is the **centre of pressure**, and its depth is the average depth weighted by the load:

```math
h_{cp} = \frac{1}{F}\int_{h_1}^{h_2} h\cdot\rho g h\, b\, dh = \frac23\,
\frac{h_2^3 - h_1^3}{h_2^2 - h_1^2}
```

For a flat vertical surface of any shape the same calculation gives $h_{cp} = h_c + I/(h_c A)$, where $I$ is the second moment of the area about the horizontal line through its centroid. The deeper the surface, the closer the two points move together.

![Pressure on a gate between one and three metres depth, with the resultant below the middle](../../../scripts/plots/pressure_variation_with_depth/gate_force.png)

**Example.** The gate in the figure is $b = 2\ \text{m}$ wide and reaches from $1\ \text{m}$ to $3\ \text{m}$ depth. Then

$$
F = 1000 \times 9.81 \times 2 \times \frac{9 - 1}{2} = 78.5\ \text{kN},
\qquad h_{cp} = \frac23 \times \frac{27 - 1}{9 - 1} = 2.17\ \text{m}
$$

The force is the weight of eight tonnes, on a gate the size of a garage door for a small car. As a check, the pressure at the middle, $19.6\ \text{kPa}$, times the area of $4\ \text{m}^2$ is $78.5\ \text{kN}$, and $h_c + I/(h_cA) = 2 + (4/3)/(2\times4) = 2.17\ \text{m}$. If the gate were hinged at its middle, the water would try to swing the bottom edge outward with a moment of $78.5 \times 0.167 = 13.1\ \text{kN m}$.

A curved wall can be handled by looking at the water next to it. The horizontal part of the force is the same as on the wall's vertical projection. The vertical part is the weight of the water that stands above the wall, or would stand there if the wall were not in the way.

## Buoyancy

Pressure is higher at the bottom of a submerged body than at its top, so the fluid pushes it up. For a box of height $a$ and base $A$, the difference is $\rho g a\cdot A$, the weight of the fluid that would fill the box.

For a body of any shape a neat argument avoids all integration. Replace the body by fluid of the same shape. That fluid is at rest along with the rest, so the pressure on its surface exactly carries its weight. The pressure cannot tell what is inside the surface. So the body feels the same force:

$$
F_b = \rho g V
$$

where $V$ is the volume of displaced fluid. This is **Archimedes' principle**. The force acts at the centroid of the displaced volume, called the **centre of buoyancy** $B$.

![A block of half the density of water floating half submerged, with its weight and the buoyant force](../../../scripts/plots/archimedes_principle/archimedes_principle.png)

A body denser than the fluid weighs more than it can displace, and sinks. A lighter one rises until it displaces just its own weight, so the submerged fraction is $\rho_{\text{body}}/\rho$. The block in the figure has half the density of water and floats half submerged. What counts for a ship is its *average* density, including the air in the hull.

## Will It Stay Upright?

A floating body in balance has its weight, acting at the centre of gravity $G$, and the buoyant force, acting at $B$, on one vertical line. In most ships $G$ lies *above* $B$, which looks like a pencil standing on its tip. Why do they not fall over?

Tilt the hull by a small angle $\varphi$. $G$ stays where it is in the ship. $B$ does not, because the submerged part has a new shape: a wedge has come out of the water on one side and another has gone in on the other. $B$ moves towards the side that went deeper. If it moves far enough, the two forces form a pair that turns the hull back.

![A barge heeled by 15 degrees, and its righting arm against the angle of heel](../../../scripts/plots/archimedes_principle/floating_stability.png)

In the left panel the vertical line through the new $B$ cuts the hull's centre line at $M$, the **metacentre**. The hull rights itself as long as $M$ is above $G$. To locate $M$, find how far $B$ moves. At a distance $x$ from the centre line, the hull sinks by $x\varphi$. The new submerged strip there has the volume $`x\varphi\,dA`$, and it shifts the moment of the displaced volume by $`x \cdot x\varphi\,dA`$. Summing over the whole waterline area gives $\varphi\int x^2dA = \varphi I$, and dividing by the displaced volume $V$ gives the shift of $B$. Since $B$ appears to swing about $M$ on a radius $BM$,

$$
BM \cdot \varphi = \frac{I\varphi}{V}
\qquad \Longrightarrow
\qquad BM = \frac{I}{V}
$$

Measure heights from the keel $K$. The **metacentric height** is

$$
GM = KB + BM - KG
$$

and it must be positive. The horizontal distance between the two forces, the **righting arm** $GZ$, is $GM\sin\varphi$ for small angles.

**Example.** A box-shaped barge is $6\ \text{m}$ wide and $3\ \text{m}$ high, and floats with a draft of $1.5\ \text{m}$. Its centre of gravity is $2\ \text{m}$ above the keel. Per metre of length, $I = 6^3/12 = 18\ \text{m}^3$ and $V = 6\times1.5 = 9\ \text{m}^2$, so

$$
KB = 0.75\ \text{m},
\qquad BM = \frac{18}{9} = 2.0\ \text{m},
\qquad GM = 0.75 + 2.0 - 2.0 = 0.75\ \text{m}
$$

The barge is stable, although $G$ is $1.25\ \text{m}$ above $B$.

The right panel follows it to large angles, computed from the exact shape of the submerged part. The blue curve starts along the dashed line $GM\sin\varphi$, with $0.21\ \text{m}$ at $15^\circ$, and rises until the deck edge dips under at $27^\circ$. Soon after that it turns down. Beyond $68^\circ$ it is negative, and the barge capsizes.

Now stack cargo until $G$ is $2.9\ \text{m}$ above the keel. $GM$ is $-0.15\ \text{m}$, and the red curve starts out negative. The barge can no longer float upright. It flops to one side and rests where the curve crosses zero, at about $21^\circ$. A modest push takes it past $36^\circ$, and it rolls over. The width of the hull enters $BM$ squared, which is why barges and catamarans are so hard to tip.

## Limits

The formula $p = p_0 + \rho gh$ assumes constant density. Sea water in the deepest trench is about 5% denser than at the surface, which raises the pressure there by about half that much. In air the formula is 1% off at a height of about $1.2\ \text{km}$ and useless at ten.

It also assumes that the fluid is at rest or moves as one piece without acceleration. In a tank that accelerates forward at $a$, the balance includes the inertia of the fluid, and the surface tilts by $\tan\alpha = a/g$. Braking at $3\ \text{m/s}^2$ tilts it by $17^\circ$. In a stream, the pressure across straight, parallel streamlines is still hydrostatic, but along the flow it follows [Bernoulli's equation](../inviscid_flow/bernoulli.md). At the scale of a few millimetres, [surface tension](../fluid_properties/surface_tension.md) adds its own pressure.

A CFD solver should reproduce a tank of still water as still water. If the discrete pressure gradient and the discrete weight do not cancel exactly, the solver produces small currents from nothing. For this reason many codes subtract $\rho g h$ from the pressure and solve only for the rest.

## Related Scripts

- [Archimedes' Principle Visualisation](../../../scripts/plots/archimedes_principle/): draws a block in a tank of fluid with its weight and buoyant force, and computes the righting arm of a tilted barge.
- [Pressure Variation with Depth](../../../scripts/plots/pressure_variation_with_depth/): plots the pressure in water and in the atmosphere, the force on a submerged gate, and the density changes that pressure and speed cause.
- [SPH Dam Break](../../../scripts/simulations/sph_dam_break/): simulates the collapse of a water column in a closed tank, the classic dam-break problem, with weakly compressible smoothed particle hydrodynamics (SPH), and animates the water particles coloured by their speed.

## Exercises

**Exercise 1.** Estimate the gauge pressure at the bottom of the Mariana Trench, $11000\ \text{m}$ deep, with a constant sea-water density of $1025\ \text{kg/m}^3$. Is the true value higher or lower?

<details>
<summary>Answer</summary>

$\rho g h = 1025 \times 9.81 \times 11000 = 1.106\times10^8$ Pa, about $111$ MPa or $1090$ atm. The water is compressed on the way down, so the column weighs a little more and the true value for this depth is a few percent higher.

</details>

**Exercise 2.** Water stands $18\ \text{m}$ deep behind a vertical dam. Find the force per metre of width, and the moment with which it tries to tip the dam over its base.

<details>
<summary>Answer</summary>

$F = \frac12\rho g h^2 = 0.5 \times 1000 \times 9.81 \times 18^2 = 1.59\times10^6$ N per metre. It acts at two thirds of the depth, which is $6$ m above the base, so the moment is $1.59\times10^6 \times 6 = 9.5\times10^6$ N m per metre. The moment grows with the cube of the depth. This is why dams are so thick at the bottom.

</details>

**Exercise 3.** An iceberg ($917\ \text{kg/m}^3$) floats in sea water ($1025\ \text{kg/m}^3$). What fraction is under water? When a floating *freshwater* ice cube melts in a glass of fresh water, does the level rise?

<details>
<summary>Answer</summary>

The submerged fraction is $917/1025 = 0.895$, so about one tenth shows.

The ice cube displaces its own weight of water. When it melts, it becomes exactly that much water and fills the space it had displaced. The level does not change.

</details>

**Exercise 4.** The barge of the example keeps its draft of $1.5\ \text{m}$ and its $KG$ of $2\ \text{m}$. How narrow may it be before it becomes unstable?

<details>
<summary>Answer</summary>

For a width $B$, $BM = B^3/12/(1.5B) = B^2/18$. The condition $0.75 + B^2/18 > 2$ gives $B > \sqrt{22.5} = 4.74$ m.

</details>

**Exercise 5.** A balloon of $5\ \text{m}^3$ is filled with helium of density $0.166\ \text{kg/m}^3$ and floats in air of $1.204\ \text{kg/m}^3$. What mass can it lift, including its own skin?

<details>
<summary>Answer</summary>

The displaced air has a mass of $1.204 \times 5 = 6.02$ kg and the helium one of $0.83$ kg. The difference, $5.19$ kg, is left for skin and load. As the balloon rises, the air gets thinner. A balloon of fixed volume settles at the height where the displaced air weighs as much as the whole balloon.

</details>

## References

- B. R. Munson, D. F. Young, T. H. Okiishi, W. W. Huebsch, *Fundamentals of Fluid Mechanics*, 6th ed., Wiley, 2009.
- F. M. White, *Fluid Mechanics*, 8th ed., McGraw-Hill Education, 2016.
- K. J. Rawson, E. C. Tupper, *Basic Ship Theory*, 5th ed., Butterworth-Heinemann, 2001.
