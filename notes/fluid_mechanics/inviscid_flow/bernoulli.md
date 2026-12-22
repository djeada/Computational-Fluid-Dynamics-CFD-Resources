# Bernoulli's Equation

Hold a strip of paper below your lips and blow over it: it rises. Water speeds up in a narrow part of a pipe, and there its pressure is lower, not higher, as many people would guess. Both surprise us because we think of pressure as something that a fast stream exerts. It helps to turn the reasoning around. A parcel that speeds up must have been pushed from behind harder than from the front. So the pressure must be lower where it is going.

Bernoulli's equation puts this into numbers. It is Newton's law for a frictionless fluid, integrated once along the path of the flow, and it turns a pressure reading into a speed.

## From Newton to Bernoulli

Follow a small parcel of length $ds$ and cross-section $dA$ along a streamline, in steady flow without friction. Its mass is $`\rho\,ds\,dA`$. Two forces act along its path. The pressure behind exceeds the pressure in front by $-\frac{dp}{ds}ds$, which gives the force $`-\frac{dp}{ds}\,ds\,dA`$. If the path climbs, with $z$ the height, gravity pulls back with $`\rho g\frac{dz}{ds}\,ds\,dA`$.

The flow is steady, so the parcel accelerates only because it moves to places where the speed is different: its acceleration is $V\frac{dV}{ds}$. Newton's law, divided by the volume, reads

$$
\rho V \frac{dV}{ds} = -\frac{dp}{ds} - \rho g \frac{dz}{ds}
$$

Since $`V\,dV = d(\frac12V^2)`$, each term is a complete derivative if $\rho$ is constant. Integrate along the streamline:

$$
p + \tfrac12\rho V^2 + \rho gz = \text{constant along a streamline}
$$

This is **Bernoulli's equation**. All three terms are pressures. The first is the *static* pressure, what a gauge moving with the fluid would read. The second is the **dynamic pressure**. The sum of these two is the **stagnation pressure**, found where the fluid has been brought to rest.

Divided by $\rho$, each term becomes an energy per unit mass: $\frac12V^2$ is kinetic, $gz$ potential, and $p/\rho$ is the work that the pressure does in pushing a kilogram through. So the equation also says that no mechanical energy is lost. Divided by $\rho g$ the terms are heights, which hydraulic engineers call *heads*.

The constant may differ from one streamline to the next. If the flow is irrotational, as it is when the fluid comes from a uniform region and has met no friction since, the constant is the same everywhere. The reason is given in the note on [potential flow](./potential_flow.md).

## Measuring Speed: The Pitot Tube

Point an open tube into the wind and connect it to a pressure gauge. The air inside is at rest, so the gauge reads the stagnation pressure $p_0$. A small hole in the side of the tube, where the air passes at its full speed, reads the static pressure $p$. The difference is the dynamic pressure, so

$$
V = \sqrt{\frac{2(p_0 - p)}{\rho}}
$$

**Example.** A reading of $500\ \text{Pa}$ in air of $1.225\ \text{kg/m}^3$ means $V = \sqrt{1000/1.225} = 28.6\ \text{m/s}$, or $103\ \text{km/h}$. Note the square root: at a tenth of that speed the difference is a hundredth, $5\ \text{Pa}$, which is why Pitot tubes are poor at measuring light winds.

## Measuring Flow: The Venturi Meter

Narrow a pipe and measure how much the pressure drops. [Continuity](../governing_equations/continuity.md) gives the speed in the throat, $V_2 = V_1A_1/A_2$. Bernoulli between the two sections of a horizontal pipe gives $p_1 - p_2 = \frac12\rho(V_2^2 - V_1^2)$. Eliminate $V_2$:

$$
V_1 = \sqrt{\frac{2(p_1 - p_2)}{\rho\left[(A_1/A_2)^2 - 1\right]}},
\qquad Q = A_1V_1
$$

**Example.** A water pipe of $100\ \text{mm}$ narrows to $50\ \text{mm}$ and the pressure drops by $20\ \text{kPa}$. The area ratio is $4$, so

$$
V_1 = \sqrt{\frac{2 \times 20000}{998 \times (16 - 1)}} = 1.63\ \text{m/s},
\qquad V_2 = 6.54\ \text{m/s},
\qquad Q = 12.8\ \text{L/s}
$$

![Diameter, speed and pressure along a Venturi tube](../../../scripts/plots/bernoulli_venturi_siphon_pitot/bernoulli_venturi.png)

The three panels share the axis along the tube. Where the bore is halved, the speed is four times as high, and the pressure curve is the speed curve squared and turned upside down. In this frictionless calculation the pressure recovers completely. A real meter gets back most of it but not all, and only if it widens gently as drawn here. In a sudden widening the slow fluid near the wall cannot move against the rising pressure, and the flow [separates](../viscous_flow/boundary_layers.md).

Friction makes a real Venturi meter pass slightly less than the formula says, by a *discharge coefficient* of about $0.98$. For a plate with a sharp-edged hole the coefficient is about $0.61$. There the jet continues to contract after the hole, and its narrowest section, not the hole, is what counts.

## A Tank and a Siphon

Let water run out of a hole at depth $h$ below the surface of a wide tank. At the surface and in the free jet the pressure is atmospheric, and the surface hardly moves. What remains of Bernoulli's equation is $\rho gh = \frac12\rho V^2$:

$$
V = \sqrt{2gh}
$$

This is **Torricelli's law**. It is the speed of a stone dropped from the same height, because in both cases the potential energy $gh$ turns into $\frac12V^2$. At a depth of $2\ \text{m}$ it is $6.26\ \text{m/s}$.

A **siphon** carries water over the rim of the tank through a tube that ends lower than the surface, by a height $H$. Going from the surface to the outlet, Bernoulli again gives $V = \sqrt{2gH}$. The height of the crest does not appear. But the pressure at the crest does depend on it. In a tube of constant bore the speed is the same everywhere, so at height $z$ above the surface

$$
p = p_{atm} - \tfrac12\rho V^2 - \rho gz = p_{atm} - \rho g(z + H)
$$

![A siphon and the absolute pressure along its tube](../../../scripts/plots/bernoulli_venturi_siphon_pitot/bernoulli_siphon.png)

Here the outlet is $3\ \text{m}$ below the surface, the speed is $7.67\ \text{m/s}$, and the crest is $2\ \text{m}$ above. The pressure at the crest is $101.3 - 998 \times 9.81 \times 5/1000 = 52.4\ \text{kPa}$. Look at the left end of the curve too: just inside the inlet, half a metre under water, the pressure is well below atmospheric, because the water has already been accelerated.

There is a limit. When the pressure reaches the vapour pressure, $2.34\ \text{kPa}$ at $20\ ^\circ\text{C}$, the water boils and the column breaks. So the crest can be at most

$$
h_{max} = \frac{p_{atm} - p_{vap}}{\rho g} - H = 10.1 - 3 = 7.1\ \text{m}
$$

above the surface. The figure of $10.1\ \text{m}$ that is often quoted applies to a siphon that barely flows. The same effect in pumps and on ship propellers is called **cavitation**. The bubbles collapse violently when the pressure recovers, and pit the metal.

## Pressure on a Wing

For flow around a body, compare a point on the surface with the undisturbed stream. Height differences do not matter in air over such distances. Dividing by the dynamic pressure of the stream gives the **pressure coefficient**

$$
C_p = \frac{p - p_\infty}{\frac12\rho V_\infty^2} = 1 -
\left(\frac{V}{V_\infty}\right)^2
$$

It is $1$ at a stagnation point, $0$ where the local speed equals that of the stream, and negative where the air is faster. A wing lifts because the air is on average faster over its upper side. *Why* it is faster is a separate question, which Bernoulli's equation does not answer. The popular explanation that the air above has a longer way to go and must catch up is wrong: it does not catch up, it arrives first. The answer involves [circulation](./potential_flow.md).

## Where It Stops Working

The derivation made four assumptions, and each one fails somewhere.

**No friction.** In a boundary layer, in a wake and in a long pipe, mechanical energy turns into heat. For pipes one keeps the equation and adds the loss as a head $h_L$:

$$
\frac{p_1}{\rho g} + \frac{V_1^2}{2g} + z_1 = \frac{p_2}{\rho g} + \frac{V_2^2}{2g} +
z_2 + h_L
$$

In a $100\ \text{mm}$ water pipe at $2\ \text{m/s}$ the loss equals the whole dynamic pressure after about $5\ \text{m}$. For the Venturi above, $0.6\ \text{m}$ long, friction is a small correction. For a street main it is everything. The [pipe note](../internal_flow/pipes.md) shows how to find $h_L$.

**Constant density.** For a gas at high speed, $\int dp/\rho$ must be integrated with the density that belongs to each pressure. If no heat is exchanged this gives

$$
\frac{\gamma}{\gamma-1} \frac{p}{\rho} + \tfrac12V^2 + gz = \text{constant}
$$

![Error of the incompressible Pitot formula against Mach number](../../../scripts/plots/bernoulli_venturi_siphon_pitot/bernoulli_pitot_error.png)

The curve shows how much a Pitot tube overestimates the speed if the simple formula is used with the true density. At Mach $0.3$ the error is $`1.1\%`$, at $0.5$ it is $`3.2\%`$, and at Mach $0.85$, an airliner's cruise, $`9.3\%`$. Beyond Mach $1$ a shock wave stands in front of the tube and the formula fails altogether.

**Steady flow.** If the flow changes with time, a parcel also accelerates where it is. For irrotational flow with the velocity potential $\phi$, defined by $\mathbf{v} = \nabla\phi$, the result is

$$
\frac{\partial\phi}{\partial t} + \frac{p}{\rho} + \tfrac12V^2 + gz = f(t)
$$

the same at every point at any one moment. It is the starting point for the theory of water waves.

**No machinery on the way.** A pump or a fan adds energy, a turbine removes it. The equation cannot be applied from one side of a propeller to the other. In a frame that rotates with angular speed $\Omega$, one may still use it with the relative speed, provided $-\frac12\Omega^2r^2$ is added to account for the centrifugal force.

One more trap has to do with streamlines. The paper strip is often explained by saying that the jet is fast, and therefore its pressure is low. But the still air below the paper never was on the same streamline as the breath, so the equation cannot compare the two. The pressure in a straight free jet is in fact atmospheric. The strip rises because the jet *curves* along the paper, and a curved stream needs lower pressure on its inner side.

## Related Scripts

- [Bernoulli's Equation at Work: Venturi, Siphon and Pitot Tube](../../../scripts/plots/bernoulli_venturi_siphon_pitot/): Applies the Bernoulli equation to a Venturi meter, a siphon and a Pitot tube and plots pressure and speed along the way.
- [Flow Rate Through a Circular Pipe](../../../scripts/plots/flow_rate_pipe/): computes the volumetric flow rate $Q = \pi r^2 v$ of a circular pipe and draws the slug of fluid that passes a section in a quarter of a second.
- [Potential Flow by Superposition and Conformal Mapping](../../../scripts/algorithms/potential_flow_superposition/): Builds plane potential flows from a uniform stream, a source, a vortex and a doublet, and maps the flow past a cylinder onto a Joukowski airfoil.

## Exercises

**Exercise 1.** At one point on a wing in a 50 m/s airstream ($\rho = 1.225$ kg/m³) the local speed is 65 m/s. Find $C_p$ and the pressure relative to the stream. What average pressure difference does an airliner of 70 t need on wings of 122 m²?

<details>
<summary>Answer</summary>

$C_p = 1 - 1.3^2 = -0.69$. The dynamic pressure is $\frac12(1.225)(50^2) = 1531$ Pa, so $p - p_\infty = -1057$ Pa. The airliner needs $70000 \times 9.81/122 = 5630$ Pa, less than 6% of an atmosphere.

</details>

**Exercise 2.** A tank with cross-section 1 m² is filled to 2 m above a sharp-edged hole of 2 cm diameter ($C_d = 0.61$). Find the initial flow rate and the time until the water reaches the hole.

<details>
<summary>Answer</summary>

$Q = 0.61 \times 3.14\times10^{-4} \times 6.26 = 1.20\times10^{-3}$ m³/s. The level obeys $`A_t\,dh/dt = -C_dA\sqrt{2gh}`$. Separating, $\sqrt{h}$ falls linearly, and the tank is empty after $t = \frac{A_t}{C_dA}\sqrt{\frac{2h_0}{g}} = \frac{1}{1.916\times10^{-4}} \times 0.639 = 3330$ s, about 56 minutes. This is twice as long as it would take at the initial rate.

</details>

**Exercise 3.** Water flows at 3 m/s through a horizontal pipe at 150 kPa absolute. The pipe has a constriction. At what ratio of areas does the water start to boil in it (vapour pressure 2.34 kPa, $\rho = 998$ kg/m³)?

<details>
<summary>Answer</summary>

$\frac12\rho V_2^2 = 150000 - 2340 + \frac12(998)(9) = 152150$ Pa, so $V_2 = 17.5$ m/s and $A_1/A_2 = 5.82$. A constriction to 41% of the diameter is enough. A partly closed valve easily does this, which is the hissing one hears.

</details>

**Exercise 4.** Wind blows at 10 m/s over the open top of a chimney, while the air inside the house is at rest. A student concludes from Bernoulli's equation that the pressure at the top is 61 Pa lower than in the house. What is wrong with the argument, and is there a draught nevertheless?

<details>
<summary>Answer</summary>

The air in the house and the wind are on different streamlines with different constants, so the equation cannot link them. A straight, undisturbed wind has the pressure of the surrounding air. There is still a draught, because the chimney deflects the wind: it speeds up over the top, relative to the *undisturbed wind* on the same streamline, and there Bernoulli does predict a lower pressure. Its size depends on the shape of the chimney and has to be measured or computed.

</details>

## References

- G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
- F. M. White, *Fluid Mechanics*, 8th ed., McGraw-Hill Education, 2016.
- B. R. Munson, D. F. Young, T. H. Okiishi, W. W. Huebsch, *Fundamentals of Fluid Mechanics*, 6th ed., Wiley, 2009.
