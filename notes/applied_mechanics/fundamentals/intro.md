# Introduction to Applied Mechanics

A plank lies across a stream, 4 m from bank to bank, 30 cm wide and 5 cm thick. An 80 kg hiker looks at it and wonders three things. How hard will it press on the far bank, which looks soft? How far will it sag? And would it survive a jump?

These sound like three questions about one plank, but they need three different descriptions of it. For the first, the plank may as well be perfectly stiff. For the second, stiffness is the whole point. For the third, the speed of the hiker enters. Applied mechanics is largely the art of choosing the poorest description that still answers the question, and then applying Newton's laws to it with care. This note follows the hiker across, and then sets out the laws, units and habits that every later note relies on.

![A plank bending under a hiker, and the bending stress when the hiker lands on it from a small height](../../../scripts/plots/fundamentals_free_body_diagram/plank_models.png)

## One Plank, Three Models

### The rigid plank

The hiker weighs $W = mg = 80 \times 9.81 = 785$ N and stands in the middle. The plank does not move, so the banks must push up with 785 N in total. By symmetry each supplies half, 392 N.

Notice what was not needed: the kind of wood, the thickness, the sag. The plank was treated as a **rigid body**, something with a shape but no give. That is a fair description here because the sag, as we are about to see, is 3 cm in 4 m. It hardly changes where the forces act.

### The elastic plank

A rigid plank does not sag, so the second question needs a richer model. The wood now deforms, in proportion to the load. For a beam on two supports with a force $W$ in the middle of the span $L$, the theory of [bending](../strength_materials/beam_bending.md) gives the sag and the largest stress

$$
\delta = \frac{WL^3}{48EI},
\qquad \sigma = \frac{WL/4}{bt^2/6}
$$

where $b$ and $t$ are the width and thickness, $I = bt^3/12$ is the second moment of area of the cross-section, and $E$ is Young's modulus, the stiffness of the material. Common structural softwood (strength class C24) has a mean $E$ of about 11 GPa. The numbers are

$$
I = \frac{0.30 \times 0.05^3}{12} = 3.125 \times 10^{-6}\ \text{m}^4,
\qquad
\delta = \frac{785 \times 4^3}{48 \times 11 \times 10^9 \times 3.125 \times 10^{-6}} = 0.030\ \text{m}
$$

and $\sigma = 785 / (1.25 \times 10^{-4}) = 6.3$ MPa. The same class has a characteristic bending strength of 24 MPa, the value that 95% of test pieces exceed. The plank sags 3 cm and is far from breaking.

### The plank in motion

Now the hiker hops. While the plank slows the fall it pushes up with more than the hiker's weight, and statics has nothing to say about how much more. Energy does. If the hiker drops from a height $h$ onto the middle and the plank deflects by $y$ before the motion stops, the lost height $h + y$ has paid for the energy stored in the plank, which behaves as a spring of stiffness $k = W/\delta$:

$$
W(h + y) = \frac{1}{2} \frac{W}{\delta} y^2 \quad \implies \quad \frac{y}{\delta} = 1 +
\sqrt{1 + \frac{2h}{\delta}}
$$

Set $h = 0$ and look at the answer: it is 2, not 1. A load applied suddenly, even from no height at all, doubles the sag and the stress. A 10 cm hop multiplies them by 3.75, which takes the stress to 23.5 MPa, right at the strength of the wood. In the right panel of the figure the blue curve starts at twice the dashed one and crosses the red limit just past 10 cm.

This is the figure's warning. Someone who checks the plank with the hiker standing still finds a margin of almost four and is wrong about the jump. The arithmetic was fine. The model was not. (The formula is itself on the cautious side: it ignores the mass of the plank, and knees that bend.)

## Which Model for Which Question

The three planks are instances of a small family. Each member leaves something out, and the choice is safe when what is left out does not matter to the question.

| Model | Keeps | Leaves out | Reasonable when |
| --- | --- | --- | --- |
| Particle | mass, position | size, rotation | the body is small compared with its path, or all forces meet at one point |
| Rigid body | shape, mass, rotation | deformation | the shape changes too little to move the forces |
| Deformable body | shape, stiffness, strength | the graininess of the material | sags, stresses or stability are wanted |
| Continuum | density, velocity, stress at every point | molecules | the smallest length of interest is far larger than the spacing of the molecules |

For a gas the last condition is judged by the Knudsen number, the ratio of the mean free path of the molecules to the size of the object. In sea-level air the mean free path is about 0.07 µm, so for a 1 mm wire the ratio is $7 \times 10^{-5}$ and the continuum is an excellent description. For a satellite at 200 km, where the mean free path is hundreds of metres, it is useless.

There is one trap in the rigid row. A rigid body gives the forces on the supports only if there are just enough supports to hold it. Put a stone under the middle of the plank and there are three contact forces but only two useful equations: total force and total moment. How the load is shared then depends on how much the plank bends, and even a question about forces needs the elastic model. [Structural Analysis](../statics/structural_analysis.md) takes that up.

Loads are idealized too. The hiker's boots press on some 20 cm of its length, which on a 4 m plank may be called a **concentrated force** at a point. The plank's own weight is a **distributed load**, given per metre of length. Water pressure is given per square metre and gravity per cubic metre. [Force Systems and Resultants](./force_systems.md) shows when one may be replaced by another.

## The Laws

All of this rests on three statements by Newton, valid for a particle seen from a frame that does not itself accelerate or rotate.

1. With no resultant force on it, a particle stays at rest or keeps moving in a straight line at constant speed.

2. Otherwise its acceleration $\mathbf{a}$ is in the direction of the resultant force $\mathbf{F}$, with

   ```math
   \mathbf{F} = m\mathbf{a}
   ```

3. If body A pushes on body B, then B pushes on A equally hard, in the opposite direction and along the same line.

The ground under our feet does rotate, but at one turn a day the error is a few tenths of a percent and is already hidden in the measured value of $g$.

How do laws about particles say anything about a plank? Think of the plank as a crowd of particles and add up the second law over all of them. The forces the particles exert on each other come in opposite pairs by the third law, so they vanish from the sum. Only the forces from outside survive:

$$
\sum \mathbf{F} = m \mathbf{a}_G
$$

Here $\mathbf{a}_G$ is the acceleration of the centre of mass $G$. Do the same with the moments about $G$, and because each pair of internal forces acts along one line, they cancel again:

$$
\sum \mathbf{M}_G = \frac{d\mathbf{H}_G}{dt}
$$

where $\mathbf{H}_G$ is the angular momentum about $G$. These two balances are the backbone of the section. If nothing accelerates, both right-hand sides are zero, and we have statics. If they are not zero, we have [dynamics](../dynamics/README.md). Written for a small cube cut out of a body instead of for the whole of it, they become the equations of stress in solids and the [Navier–Stokes equations](../../fluid_mechanics/governing_equations/navier_stokes.md) of fluids.

The cancellation also explains why every solution begins with a sketch. Internal forces drop out and external ones stay, so we have to say exactly where the body ends. That sketch is the [free-body diagram](./free_body_diagrams.md).

### Weight and mass

Newton's law of gravitation says that two masses a distance $r$ apart attract each other with a force $Gm_1m_2/r^2$, where $G = 6.674 \times 10^{-11}$ m³/(kg·s²). With the mass and mean radius of the Earth it gives

$$
g = \frac{GM_E}{R_E^2} = \frac{6.674 \times 10^{-11} \times 5.972 \times 10^{24}}{(6.371 \times 10^6)^2} = 9.82\ \text{m/s}^2
$$

Measured values run from 9.78 at the equator to 9.83 at the poles, because the Earth spins and is slightly flattened. The conventional "standard gravity" is 9.80665 m/s². These notes use 9.81.

Mass is how much matter there is, in kilograms; weight is the force gravity exerts on it, in newtons. A mass of 1000 kg weighs 9.81 kN here and 1.6 kN on the Moon.

## Units That Check Themselves

Mechanics needs three base units: the metre, the kilogram and the second. The others are built from them.

| Quantity | Unit | In base units |
| --- | --- | --- |
| Force | newton, N | kg·m/s² |
| Moment | N·m | kg·m²/s² |
| Pressure, stress | pascal, Pa = N/m² | kg/(m·s²) |
| Energy, work | joule, J = N·m | kg·m²/s² |
| Power | watt, W = J/s | kg·m²/s³ |

An equation that is true cannot depend on whether we measure in metres or feet, so all its terms must have the same units. This costs nothing to check and catches many slips. Take the sag formula of the plank:

```math
\frac{WL^3}{EI} \rightarrow \frac{\text{N} \cdot \text{m}^3}{(\text{N/m}^2) \cdot \text{m}^4} = \text{m}
```

If someone had written $L^2$ by mistake, the "sag" would have come out without units. The check does not notice a wrong factor such as 48, and it does not tell a moment from an energy, which share the unit N·m.

A second habit is to use one consistent set of units throughout. Newtons with metres and pascals form such a set. So do newtons with millimetres and megapascals, since 1 MPa = 1 N/mm². Mixing the two is the classic way to be wrong by a factor of a thousand. Angles belong in radians whenever a formula came out of calculus, such as the arc length $s = r\theta$.

## A Working Order

The plank was solved in an order that suits almost any problem in this section.

1. Write down what is known and what is wanted, with units, and make a sketch.
2. Choose the model, and say what has been neglected.
3. Draw the body on its own with every external force on it.
4. Write the balances, and count: as many independent equations as unknowns, or else bring in deformation.
5. Solve with symbols as long as possible, then put in numbers.
6. Doubt the result.

The last step is the one that gets skipped. Check the units. Check a limit: the sag should vanish for a very stiff plank, and it does. Use an equation that has not been used yet, such as moments about another point. Compare with something you know: 6 MPa in a wooden plank is ordinary, 600 MPa would mean a mistake.

The order carries over to the computer. A [finite element](../../numerical/fem/intro.md) program answers the elastic question for shapes no formula covers, and a CFD code finds the [pressure on a structure](../fluid_loading/pressure_forces.md) that no table lists. Both do step 5. Steps 1 to 4 and step 6 are still ours, and a wrong choice in step 2 comes back with many correct digits.

## Where the Section Goes

| Part | The question it answers |
| --- | --- |
| [Statics](../statics/README.md) | Which forces keep a body at rest? |
| [Dynamics](../dynamics/README.md) | How do bodies move, and what motion do given forces cause? |
| [Strength of Materials](../strength_materials/README.md) | How much does a loaded part deform, and when does it fail? |
| [Fluid Loading](../fluid_loading/README.md) | What do wind and water do to a structure, and how does it answer? |
| [Mechanical Systems](../mechanical_systems/README.md) | How do machines pass on motion and power? |
| [Control Systems](../control_systems/README.md) | How is a machine made to follow a command? |

The next step is [Vector Analysis in Mechanics](./vector_analysis.md), because forces have directions.

## Related Scripts

- [Free-Body Diagram of a Beam](../../../scripts/plots/fundamentals_free_body_diagram/): turns loaded beams, a wall crane and a plank bridge into free-body diagrams, and computes the reactions, internal forces, sag and stress quoted here.

## Exercises

**Exercise 1.** Name the simplest adequate model for each question: (a) the tensions in two cables that hold a sign; (b) the braking force that stops a 1500 kg car from 25 m/s in 40 m, and its value; (c) the lengthening of a steel cable under load; (d) the reactions of a beam that is built in at both ends.

<details>
<summary>Answer</summary>

(a) A particle, at the point where the cables meet the sign's hook.

(b) A particle. From $v^2 = 2as$ the deceleration is $25^2/80 = 7.81$ m/s², so $F = ma = 11.7$ kN.

(c) A deformable body.

(d) A deformable body. There are six unknown reactions and three equations, so rigid-body statics cannot separate them.

</details>

**Exercise 2.** The hiker walks on and stands 1 m from the far bank. Use the rigid model to find the force on each bank.

<details>
<summary>Answer</summary>

Take moments about the near bank: $4R_{\mathrm{far}} = 785 \times 3$, so $`R_{\mathrm{far}} = 589`$ N and $`R_{\mathrm{near}} = 785 - 589 = 196`$ N. The nearer bank takes three times as much as the other, in the inverse ratio of the distances.

</details>

**Exercise 3.** A solid steel bar, 100 mm × 100 mm, spans 6 m and carries a uniform load of 10 kN/m. With $E = 200$ GPa, $`M_{\max} = wL^2/8`$ and $`\delta_{\max} = 5wL^4/(384EI)`$, find the sag and the largest stress $`M_{\max}/(h^3/6)`$. Is the elastic model adequate for ordinary structural steel, which yields at 235 MPa?

<details>
<summary>Answer</summary>

$I = 0.1^4/12 = 8.33 \times 10^{-6}$ m⁴ and $`M_{\max} = 10 \times 36/8 = 45`$ kN·m.

```math
\delta_{\max} = \frac{5 \times 10^4 \times 6^4}{384 \times 200 \times 10^9 \times 8.33 \times 10^{-6}} = 0.101\ \text{m}, \qquad \sigma = \frac{45 \times 10^3}{0.1^3/6} = 270\ \text{MPa}
```

The sag is $L/59$, some six times more than a common limit of $L/360$ allows. Worse, 270 MPa is above the yield stress: the bar would deform permanently, and the elastic formula that gave 101 mm no longer applies. The model contradicts itself, which only the check in step 6 reveals.

</details>

**Exercise 4.** Which second moment of area would keep the sag of Exercise 3 at $L/360$? And what does doubling the span do to the sag, compared with doubling the load?

<details>
<summary>Answer</summary>

$L/360 = 16.7$ mm. The sag is proportional to $1/I$, so $I$ must grow by $101/16.7 = 6.1$, to $5.06 \times 10^{-5}$ m⁴.

The sag is proportional to $w$ and to $L^4$. Twice the load doubles it; twice the span multiplies it by 16.

</details>

**Exercise 5.** A 60 kg person steps off a 40 kg boat at rest with a horizontal speed of 2 m/s. Ignoring the resistance of the water, how fast does the boat move, and where does the kinetic energy come from?

<details>
<summary>Answer</summary>

No horizontal force acts on person and boat from outside, so their momentum stays zero: $60 \times 2 + 40v = 0$ gives $v = -3$ m/s.

The kinetic energy is $\tfrac{1}{2}(60)(2^2) + \tfrac{1}{2}(40)(3^2) = 300$ J. The forces between person and boat are internal and cancel in the momentum balance, but they do work, paid for by the person's muscles.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Hibbeler, R. C., *Engineering Mechanics: Dynamics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., Mazurek, D. F., & Eisenberg, E. R., *Vector Mechanics for Engineers: Statics and Dynamics*, 12th ed., McGraw-Hill, 2019.
- Meriam, J. L., Kraige, L. G., & Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Gere, J. M., & Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
- Bureau International des Poids et Mesures, *The International System of Units (SI)*, 9th ed., BIPM, 2019.
