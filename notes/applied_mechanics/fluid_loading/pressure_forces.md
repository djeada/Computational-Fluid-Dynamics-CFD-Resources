# Pressure Forces on Structures

A round lid of 2 m diameter closes an outlet at the bottom of a reservoir. It hangs on a hinge at its upper edge, and a motor has to hold it shut. How strong must the motor be?

The pressure of the water is easy to find. What takes thought is adding it up, because a force that is spread over a surface has a size *and* a place, and the motor cares about both. The first half of this note adds up the pressure of still water by hand, on flat and on curved surfaces. The second half does the same sum for a flow, with the thousands of small faces of a CFD mesh. It is the same calculation, and the same mistakes are waiting in it.

## A Flat Surface

At the depth $h$ the pressure exceeds that of the atmosphere by $p = \rho gh$ ([hydrostatics](../../fluid_mechanics/fluid_statics/hydrostatics.md)). The atmosphere itself acts on both sides of the lid and cancels.

Let the surface lie in a plane that is tilted by the angle $\theta$ against the horizontal. Measure $y$ along this plane, starting where it would meet the water surface, so that $h = y\sin\theta$. The sum over all pieces $dA$ is

```math
F = \int_A \rho g\, y\sin\theta\, dA = \rho g\sin\theta\,\bar{y}A = \rho g\bar{h}A
```

because $`\int y\,dA = \bar{y}A`$ is what defines the centroid $\bar y$. **The force is the pressure at the centroid times the area**, for any shape.

Its place follows from the moment about the line $y = 0$. Each piece contributes its force times $y$, and the resultant at $y_{cp}$ must give the same total:

```math
F y_{cp} = \rho g\sin\theta\int_A y^2\, dA = \rho
g\sin\theta\left(I_c + \bar{y}^2A\right)
```

Here $I_c$ is the second moment of the area about its own horizontal centroidal axis, and the parallel-axis theorem has been used. Dividing by $F$,

$$
y_{cp} = \bar{y} + \frac{I_c}{\bar{y}A}
$$

The force acts below the centroid, since the lower parts carry more.

| Shape | $A$ | $I_c$ |
| --- | --- | --- |
| rectangle, width $b$, height $d$ | $bd$ | $bd^3/12$ |
| circle, diameter $D$ | $\pi D^2/4$ | $\pi D^4/64$ |
| triangle, base $b$, height $d$ | $bd/2$ | $bd^3/36$ |

Now the lid. It stands upright, and its centre is 5 m deep. With $A = \pi\ \text{m}^2$ and $I_c = \pi/4\ \text{m}^4$,

$$
F = 9810 \times 5 \times \pi = 154.1\ \text{kN},
\qquad y_{cp} - \bar{y} = \frac{\pi/4}{5\pi} = 0.05\ \text{m}
$$

The hinge is 1 m above the centre, so the motor has to supply $154.1 \times 1.05 = 161.8\ \text{kN m}$. Whoever puts the force at the centre of the lid finds $154.1\ \text{kN m}$ and is 5% short.

Five percent may be tolerable. The error does not stay that small. It grows as the lid comes closer to the surface, as the right panel of the next figure shows. With its centre at 1 m, so that the lid just touches the surface, a fifth of the moment is missing.

![Water pressure on a radial gate with a resultant that passes through the hinge, and the error in the hinge moment of a round lid against its depth](../../../scripts/algorithms/fluid_loading_surface_force_integration/radial_gate.png)

One condition is easily forgotten. The formula measures $y$ from the place where the gauge pressure is zero. If the reservoir is a closed tank with gas at an extra pressure $p_0$ above the liquid, that place lies $p_0/(\rho g)$ above the real surface. For $50\ \text{kPa}$ and water that is $5.1\ \text{m}$.

## A Curved Surface

Many weirs are closed by a radial gate, the curved plate in the left panel. It is part of a cylinder, and arms connect it to a hinge at the centre of the circle, the trunnion. The gate shown has a radius of 6 m, spans $30^\circ$ up and down, and is 8 m wide. The water stands to its upper edge, 6 m deep.

On a curved surface the pressure points in a different direction at each place, so the components have to be found separately. A trick avoids the integration. Consider the body of water between the gate and an imaginary vertical wall. It is at rest, so the horizontal forces on it balance. The horizontal force on the gate therefore equals that on the vertical wall:

$$
F_H = \tfrac12\rho gh^2b = \tfrac12 \times 9810 \times 6^2 \times 8 = 1.413\ \text{MN}
$$

The vertical force is a weight. A surface with water above it carries that water; a surface with water below it is lifted by the weight of the water that *would* fill the space above it. The bulging gate has some of each. What remains is the weight of water that would fill the bulge, the segment between the arc and its chord. For an angle $\alpha = 60^\circ = 1.047$ at the centre,

```math
F_V = \rho gb\, \frac{R^2}{2}(\alpha - \sin\alpha) = 9810 \times 8 \times 18 \times
0.1812 = 0.256\ \text{MN}
```

upward. Together that is $1.44\ \text{MN}$, inclined by $\tan^{-1}(0.256/1.413) = 10.3^\circ$.

Look where the orange line in the figure goes. It passes through the hinge. It has to, because the pressure on every piece of a circular arc points to the centre. So the water, with a force equal to the weight of 146 tonnes, does nothing to turn the gate. The hoist lifts the weight of the gate and fights friction in the hinge, and that is why radial gates are built. Summing the pressure over 400 small faces confirms the hand calculation: $1.413$ and $0.256\ \text{MN}$, and a moment about the hinge that is zero to rounding.

On a closed body the same reasoning gives [buoyancy](../../fluid_mechanics/fluid_statics/hydrostatics.md): the horizontal forces cancel, and the vertical force is the weight of the displaced fluid.

## When the Fluid Moves

In a stream the pressure depends on the flow. It is customary to measure it from the pressure $p_\infty$ far away and in units of the dynamic pressure:

$$
C_p = \frac{p - p_\infty}{\frac12\rho U^2}
$$

At a point where the flow is brought to rest, $C_p = 1$. Where it runs faster than the stream, $C_p$ is negative; in a flow without losses, [Bernoulli's equation](../../fluid_mechanics/inviscid_flow/bernoulli.md) gives $C_p = 1 - (V/U)^2$ for the local speed $V$. In a separated wake that formula fails, and the pressure has to be measured or computed.

A CFD program delivers $p$ and the wall shear stress $\boldsymbol{\tau}_w$ on every face of the surface mesh. The force and the moment about a point $O$ are sums:

```math
\mathbf{F} = \sum_f \left(-p_f\,\mathbf{n}_f + \boldsymbol{\tau}_{w,f}\right) A_f,
\qquad \mathbf{M}_O = \sum_f \left(\mathbf{r}_f - \mathbf{r}_O\right) \times
\left(-p_f\,\mathbf{n}_f + \boldsymbol{\tau}_{w,f}\right) A_f
```

with $\mathbf{n}_f$ the unit normal that points out of the body, $A_f$ the area of the face and $\mathbf{r}_f$ its centre. The first term yields pressure drag, the second friction drag, and it is worth printing them separately. On a cylinder or a building nearly everything is pressure. On a ship or a wing friction is a large part.

To see how good such a sum is, we need cases with known answers. The script takes a cylinder of 1 m diameter in water at $2\ \text{m/s}$, replaces it by a polygon, and prescribes the pressure.

![Three pressure distributions on a cylinder, the pressure pushing and pulling on 36 faces, and the error of the summed forces against the number of faces](../../../scripts/algorithms/fluid_loading_surface_force_integration/fluid_loading_surface_force_integration.png)

The blue curve on the left is [potential flow](../../fluid_mechanics/inviscid_flow/potential_flow.md). It is symmetric from front to back, and the summed drag is zero to rounding on every mesh, as d'Alembert found. The green curve has circulation added, and its lift of $6283\ \text{N/m}$ agrees with the formula of Kutta and Joukowski.

The orange curve is an illustration of what really happens. The pressure follows the ideal curve until it has dropped to $C_p = -1.2$. There the flow separates, and the pressure stays at this value over the whole back. The middle panel draws the result face by face. At the front, up to $30^\circ$ to either side, the fluid pushes. Everywhere else it pulls outward. The pulls on the two flanks cancel. The pull on the rear has nothing to oppose it.

Doubling the number of faces divides the error by four. Flat faces with one value each are second-order accurate, provided the pressure varies smoothly. The orange line in the right panel jumps about because the pressure has a kink at the separation point, and it depends on chance whether a face boundary falls on it.

### How Much of the Drag Is Suction?

The drag of the orange curve can also be found by hand. With $\theta$ measured from the front, the coefficient per unit length, based on the diameter, is $`C_d = \int_0^\pi C_p\cos\theta\,d\theta`$. Up to the separation angle $\theta_s$ insert $C_p = 1 - 4\sin^2\theta$, and beyond it the constant base pressure $C_{pb}$. With $s = \sin\theta_s = \sqrt{(1 - C_{pb})/4}$ this becomes

```math
C_d = s - \tfrac43 s^3 - C_{pb}\, s
```

For $C_{pb} = -1.2$, $s = 0.742$ and $\theta_s = 47.9^\circ$, and

$$
C_d = 0.742 - 0.544 + 0.890 = 1.088
$$

Of this, 0.89 comes from the suction at the back and only 0.20 from the front. Measured values for a cylinder below its drag crisis are about 1.2. The lesson is general for blunt bodies: to reduce drag, raise the pressure *behind* them.

## Forgetting One Face

A uniform pressure exerts no net force on a closed surface. It pushes equally from all sides. That is why it does not matter whether one sums the absolute pressure or the pressure above $p_\infty$, as long as the surface really is closed.

In practice a patch is sometimes missing from the list of surfaces: a mirror, a gap, the flat end of a cylinder. The figure shows the drag that is computed when a single face out of 36 has been forgotten.

![Computed drag coefficient of a cylinder with one forgotten face, against the position of that face, for gauge and absolute pressure](../../../scripts/algorithms/fluid_loading_surface_force_integration/missing_face.png)

With gauge pressure the result stays between 0.98 and 1.15, instead of 1.09. That is an error one could live with, and perhaps not notice. With absolute pressure the drag coefficient lies anywhere from $-3.4$ to $5.4$. The atmosphere's $101\ \text{kPa}$ is 50 times the dynamic pressure of $2\ \text{kPa}$, and on the forgotten face nobody balances it.

So sum gauge pressure. But use the comparison as a test as well: add a large constant to the pressure and sum again. If the force changes, the surface is not closed, or some normals point the wrong way.

There are surfaces that are open by nature. A window pane or a cladding panel has air behind it, and the pressure of that air is part of the load. The [wind note](./wind_loading.md) shows that the inside of a building can double the force on its wall.

A moment needs a stated reference point, otherwise it cannot be used. Moving it from $O$ to $O'$ costs one cross product, $`\mathbf{M}_{O'} = \mathbf{M}_O + (\mathbf{r}_O - \mathbf{r}_{O'}) \times \mathbf{F}`$. And if the flow sheds vortices, the force at one instant means little. Average over many periods and report the fluctuation too.

All of this assumes that the surface does not move under the load. If a membrane bulges or a plate bends so much that the flow changes, load and shape have to be [found together](./fluid_structure_interaction.md).

## Related Scripts

- [Surface Force Integration over Boundary Faces](../../../scripts/algorithms/fluid_loading_surface_force_integration/): integrates a surface pressure and wall-shear field over the flat faces of a body into a force and a moment, the same face sum a CFD code uses to report drag, lift and moment coefficients.
- [Pressure Variation with Depth](../../../scripts/plots/pressure_variation_with_depth/): plots the pressure in water and in the atmosphere, the force on a submerged gate, and the density changes that pressure and speed cause.

## Exercises

**Exercise 1.** A plate 1.5 m wide and 2 m long, measured along its slope, lies at $30^\circ$ to the horizontal in fresh water. Its upper edge is 1 m below the surface. Find the force and its place along the plate.

<details>
<summary>Answer</summary>

Along the slope the upper edge is $1/\sin 30^\circ = 2$ m from the surface line, so $\bar{y} = 3$ m and $\bar{h} = 1.5$ m. The force is $9810 \times 1.5 \times 3 = 44.1$ kN. With $I_c = 1.5 \times 2^3/12 = 1.0$ m⁴, $y_{cp} = 3 + 1/(3 \times 3) = 3.11$ m, which is 1.11 m from the upper edge.

</details>

**Exercise 2.** A closed tank holds 2 m of oil ($850$ kg/m³) under gas at a gauge pressure of 30 kPa. Its side wall is 3 m wide. Find the force of the oil on the wall and its height above the floor.

<details>
<summary>Answer</summary>

The gas contributes $30 \times 6 = 180$ kN at mid-height, 1 m above the floor. The oil's own weight contributes $\frac12 \times 850 \times 9.81 \times 2^2 \times 3 = 50.0$ kN at a third of the height, 0.667 m. The sum is 230 kN at $(180 \times 1 + 50.0 \times 0.667)/230 = 0.928$ m. Forgetting the gas would lose nearly 80% of the load.

</details>

**Exercise 3.** Water lies *above* a quarter-circle gate of radius 2 m and width 4 m; it fills the quarter disc between the gate and the free surface at its top. Find both components of the force and the direction of the resultant.

<details>
<summary>Answer</summary>

The vertical projection is 2 m high and 4 m wide: $F_H = 9810 \times 1 \times 8 = 78.5$ kN. The water above has the volume $4 \times \pi \times 2^2/4 = 12.57$ m³ and weighs 123.3 kN. The resultant is 146.1 kN, directed downward at $57.5^\circ$ to the horizontal, and it passes through the centre of the circle.

</details>

**Exercise 4.** A splitter plate behind the cylinder raises its base pressure coefficient from $-1.2$ to $-0.9$. What do the separation angle and the drag of the model become?

<details>
<summary>Answer</summary>

$s = \sqrt{1.9/4} = 0.689$ and $\theta_s = 43.6^\circ$. Then $C_d = 0.689 - 0.436 + 0.620 = 0.873$, a fifth less than 1.088.

</details>

**Exercise 5.** A CFD report gives a force of $F_x = 200$ N and $F_y = 500$ N on a wing section and a moment of $-30$ N m about its leading edge. Find the moment about a point 0.25 m behind the leading edge.

<details>
<summary>Answer</summary>

With $`\mathbf{r}_O - \mathbf{r}_{O'} = (-0.25, 0)`$ the change is $-0.25 \times 500 = -125$ N m, so the moment is $-155$ N m, counted positive from $x$ towards $y$. The drag does not enter, because the new point lies on the line of the old one along $x$.

</details>

## References

- White, F. M., *Fluid Mechanics*, 7th ed., McGraw-Hill, 2011.
- Munson, B. R., Rothmayer, A. P., Okiishi, T. H., and Huebsch, W. W., *Fundamentals of Fluid Mechanics*, 7th ed., Wiley, 2013.
- Rawson, K. J., and Tupper, E. C., *Basic Ship Theory*, 5th ed., Butterworth-Heinemann, 2001.
- Anderson, J. D., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill, 2017.
- Ferziger, J. H., Perić, M., and Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- Zdravkovich, M. M., *Flow Around Circular Cylinders, Volume 1: Fundamentals*, Oxford University Press, 1997.
