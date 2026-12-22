# Structural Analysis

A stool with three legs never wobbles. A table with four legs does, unless the floor is flat and the legs are equal, and when it does, one leg carries nothing. For the stool, the balance of forces tells what each leg carries. For the table it does not. The answer depends on a millimetre here and there, and on how much the legs and the top give.

Most real structures are tables in this sense. They have more supports or more bars than balance requires, and to find the forces one has to ask how the structure deforms. This note works that out twice. First on a beam with one support too many, by taking the support away and putting it back. Then with a method that treats every structure alike, counts nothing, and turns out to be the simplest form of the finite element method. At the end it visits structures whose shape is the point (cables and arches) and loads that move.

## From a Building to a Diagram

Before any calculation, the real thing has to become lines, joints and supports. A slender part that is only pulled or pushed becomes a **bar**. A part that is loaded across its length becomes a **beam**. A joint is drawn as a hinge if it can hardly pass on a moment, and as rigid if the parts turn together. Real joints are in between, and the choice can matter more than all later digits.

Then follow the load on its way to the ground. A floor passes it to its beams, they pass it to girders, those to columns, and the columns to the foundations. A beam receives the load of the strip that is nearer to it than to its neighbours. Beams of 6 m, spaced 3 m apart under a floor load of 5 kPa, carry $5 \times 3 = 15$ kN/m each. Each hands $15 \times 6/2 = 45$ kN to the girder at either end, and is bent by $15 \times 6^2/8 = 67.5$ kN·m in the middle.

Everything below assumes that the material is elastic, that movements are small enough to write the balance on the undeformed shape, and that loads come on slowly. Then twice the load gives twice the response, and the effects of several loads may be added. This **superposition** is the main tool of the note.

## One Support Too Many

A beam 6 m long is built into a wall at its left end and carries 10 kN/m. At its right end stands a prop. The wall supplies two forces and a couple, the prop one force. That makes four unknowns for three equations. The beam is **statically indeterminate** to degree one.

What is missing is a statement about shape: the end of the beam rests on the prop, so it does not move. To use it, take the prop away. The beam is now a plain cantilever, and [beam theory](../strength_materials/beam_bending.md) says how far its tip drops:

```math
\delta_{\text{load}} = \frac{wL^4}{8EI} = \frac{10 \times 6^4}{8 \times 12\,000} = 0.135\ \text{m}
```

with $EI = 12$ MN·m², about that of a steel I-beam 270 mm deep. Next, apply an unknown force $R$ upwards at the tip and nothing else. It lifts the tip by $RL^3/(3EI)$. The prop closes the gap exactly when the two are equal:

$$
\frac{RL^3}{3EI} = \frac{wL^4}{8EI} \quad \implies \quad R = \frac{3}{8}
wL = 22.5\ \text{kN}
$$

![Deflections of a cantilever under its load and under the prop force, and bending moments for a rigid, a sinking and a missing prop](../../../scripts/plots/statics_support_reactions/propped_cantilever.png)

In the left panel, look at the right-hand ends: 135 mm down and 135 mm up. The sum, in black, is the real shape, which nowhere sags more than about 6 mm. Balance does the rest. The wall carries $60 - 22.5 = 37.5$ kN and a moment of $180 - 135 = 45$ kN·m, a quarter of what it would carry without the prop.

This is the **force method**. Remove as many supports or bars as there are unknowns too many, calculate the gaps that open, and find the forces that close them. With several of them, each force opens and closes all the gaps, and the result is a small system of linear equations.

### What a settling prop does

$EI$ has dropped out of the result. That is typical: under loads, the forces in an indeterminate structure depend on the ratio of stiffnesses and not on their size. But let the prop sink by $\Delta$. The gap to be closed is then smaller, and

$$
R = \frac{3wL}{8} - \frac{3EI\Delta}{L^3}
$$

Now $EI$ is back. For 10 mm the prop force falls from 22.5 to 20.8 kN, and the moment at the wall grows from 45 to 55 kN·m, by 22%. For 30 mm it is 75 kN·m, the orange curve in the right panel. At 135 mm the prop is out of reach and the wall carries the full 180.

A stiffer beam would suffer more from the same settlement, not less. The three-legged stool would not notice at all: a determinate structure follows its supports without any stress. The same goes for temperature. A steel bar that is free to expand is unstressed when it warms by 30 K. Clamped between rigid walls it is compressed by $E\alpha\Delta T = 200 \times 10^9 \times 12 \times 10^{-6} \times 30 = 72$ MPa. This is why long bridges stand on bearings that slide.

So why build indeterminate structures? They are stiffer, their moments are smaller, and when one part fails the others may still hold.

## Letting the Joints Move

The force method needs a human to decide what to remove. The **stiffness method** needs no such choice. Its unknowns are the movements of the joints. If these are known, every bar's stretch is known, hence its force. The movements are found from the balance of the joints.

Start with the smallest case that statics cannot solve. A load of 100 kN hangs from three bars: one vertical, 2 m long, and two at $45^\circ$ to either side, so $2\sqrt{2}$ m long. All are of steel, $A = 2000$ mm², so $EA = 400$ MN. Two balances, three unknown forces.

Let the joint sink by $d$. The vertical bar stretches by $d$. A sloping bar stretches by only $d\cos 45^\circ$, since the rest of the movement goes across it. The forces are $EA/L$ times the stretch:

```math
N_1 = \frac{EA}{2}\, d,
\qquad N_2 = \frac{EA}{2\sqrt{2}} \cdot \frac{d}{\sqrt{2}} = \frac{EA}{4}\, d
```

Now the joint must balance. The sloping bars pull upwards with the fraction $\cos 45^\circ$ of their force:

```math
N_1 + 2N_2 \cos 45^\circ = EA\,(0.5 + 0.3536)\, d = 100\ \text{kN} \quad \implies \quad
d = 0.293\ \text{mm}
```

and so $N_1 = 58.6$ kN and $N_2 = 29.3$ kN. The straight path is the stiffest and takes the largest share. Had we made the vertical bar thicker, it would have attracted still more load. We never asked whether the structure was determinate.

### The recipe in general

A bar from joint $i$ to joint $j$ has length $L$ and direction $\mathbf{c} = (c_x, c_y)$, a unit vector. If the joints move by $\mathbf{d}_i$ and $\mathbf{d}_j$, the bar stretches by the part of the relative movement that lies along it, and its force is

```math
N = \frac{EA}{L}\, \mathbf{c} \cdot (\mathbf{d}_j - \mathbf{d}_i)
```

A stretched bar pulls its two joints towards each other. To hold it stretched, the joints must therefore apply $-N\mathbf{c}$ at $i$ and $+N\mathbf{c}$ at $j$. Written out,

```math
\begin{bmatrix} \mathbf{f}_i \\ \mathbf{f}_j \end{bmatrix} = \frac{EA}{L} \begin{bmatrix} S & -S \\ -S & S \end{bmatrix} \begin{bmatrix} \mathbf{d}_i \\ \mathbf{d}_j \end{bmatrix}, \qquad S = \begin{bmatrix} c_x^2 & c_xc_y \\ c_xc_y & c_y^2 \end{bmatrix}
```

This $4 \times 4$ matrix is the **stiffness matrix** of the bar. The rest is bookkeeping.

1. Give every joint two unknown movements.
2. Add the matrix of each bar into a large matrix $K$, in the rows and columns of its two joints. Adding is right because the forces of all bars at a joint add up.
3. Strike out the movements that the supports prevent.
4. Solve $K\mathbf{d} = \mathbf{p}$, with the loads $\mathbf{p}$ on the joints.
5. Go back to each bar for its force.

If step 4 fails because $K$ is singular, some movement costs no force: a support has been forgotten, or the structure is a mechanism, like the hinged square in [Trusses, Frames and Machines](./trusses_frames.md). Round-off can hide this. A program may return displacements of millions of metres instead of an error, so it pays to look at them.

### A bridge, twice

The bridge below has six panels of 3 m, is 3 m deep and carries 20 kN at each lower joint between the supports. All bars have $EA = 400$ MN. With 14 joints it has 28 movements, three of which are prevented.

![Forces in a six-panel truss, its magnified deflected shape, and the same truss with crossed diagonals](../../../scripts/algorithms/statics_truss_solver/statics_truss_solver.png)

At the top are the forces. This truss is determinate, so the method of joints gives them as well, and the two agree to about $10^{-9}$ N. The chords carry most in the middle, where the bending is largest, the diagonals most at the ends, where the shear is.

What statics alone cannot give is the middle picture. The bridge sinks by 7.8 mm at midspan. There is an independent way to check that number, which follows from the principle of [virtual work](./virtual_work.md). Put a load of one at the point of interest, find the bar forces $n$ it causes, and combine them with the forces $N$ of the real load:

```math
\Delta = \sum_{\text{bars}} \frac{N\,n\,L}{EA}
```

It gives 7.759 mm, as does the stiffness method. For beams the same formula holds with moments, $`\Delta = \int M m\,dx/(EI)`$.

The bottom picture has a second diagonal in each panel. The truss now has six bars more than statics can handle, and the method of joints gives up. The stiffness method does not even notice. The two diagonals of a panel share the shear, one pulled, one pushed: the largest diagonal force drops from 70.7 to 37.9 kN, and the bridge sinks by 5.9 mm instead of 7.8.

### This is a finite element method

Replace "bar" by "small piece of the body" and the recipe stays as it is. Only the stiffness matrix of the piece has to come from somewhere else, namely from an assumption about how the displacement varies inside it. For a bar with a linear variation the result is exactly the matrix above. [The Finite Element Method](../../numerical/fem/intro.md) continues from here.

## Structures That Choose Their Shape

A cable cannot be bent and cannot push. It hangs in whatever shape lets it carry the load by pull alone. Under a load of $w$ per horizontal metre, the balance of a short piece says that the horizontal part $H$ of the tension is the same everywhere and that $Hy'' = w$. So the shape is a parabola. With span $L$ and sag $h$,

$$
H = \frac{wL^2}{8h},
\qquad T_{\max} = \sqrt{H^2 + \left(\frac{wL}{2}\right)^2}
$$

A flat cable pulls hard, as we saw with the [traffic light](./particle_equilibrium.md). (Under its own weight, which is spread along the cable and not along the horizontal, it forms a catenary, close to the parabola if the sag is small.)

Turn the picture over and every pull becomes a push. The cable has become an **arch**, and stone, which cannot be pulled, can bridge a river.

![A parabolic arch and the matching cable, and the bending moment in the arch under full and half load](../../../scripts/plots/statics_cable_force_polygon/cable_and_arch.png)

The arch in the figure spans 40 m, rises 8 m and has hinges at its feet and its top. Under 20 kN/m it pushes outwards on its foundations with $20 \times 40^2/(8 \times 8) = 500$ kN and is not bent at all. A straight beam of the same span would have to resist $wL^2/8 = 4000$ kN·m.

Now remove the load from the right half. There is less load on the arch, and yet it bends, by 500 kN·m in both quarters, one way on the left and the other way on the right. The cable would simply change its shape. The arch cannot. It fits one load only, and every other load bends it, which is why the heavy dead weight of a stone bridge is a blessing.

## Loads That Move

A truck crosses a bridge. Where should it stand to bend a given section the most? Turn the question round. Let a load of one travel along the beam and plot the moment at the section, not along the beam but against the position of the load. This curve is the **influence line** of that moment.

For a beam on two supports, $L = 10$ m apart, and the section at $a = 4$ m, it is a triangle with its peak $a(L-a)/L = 2.4$ m at the section.

![Influence line of the moment at one section, and the moment there while a two-axle vehicle crosses](../../../scripts/plots/statics_support_reactions/influence_line.png)

Each wheel contributes its load times the height of the curve below it. With axles of 100 and 50 kN, 4 m apart, standing at 8 and 4 m, the moment is $100 \times 0.8 + 50 \times 2.4 = 200$ kN·m. The right panel follows the vehicle across. The worst position has the heavy axle on the section, with $100 \times 2.4 = 240$ kN·m; the light axle is then just at the support and contributes nothing. A spread load, such as a crowd, contributes $w$ times the area under the part of the line it covers, so a line with positive and negative parts is loaded worst by a load on some spans only.

## Which Method?

|  | Force method | Stiffness method |
| --- | --- | --- |
| Unknowns | the forces that are too many | the movements of the joints |
| Equations say | the gaps close | the joints balance |
| Someone must choose | what to remove | nothing |
| Good for | one or two unknowns by hand, and for insight | everything else |

Both stop being valid where their assumptions do. If a cable or a flat arch moves so far that its geometry changes, the balance must be written on the moved shape. If steel yields, forces redistribute. If a compressed bar buckles, it drops out ([Column Buckling](../strength_materials/buckling.md)). A linear program will not say so by itself.

## Related Scripts

- [Plane Truss Solver](../../../scripts/algorithms/statics_truss_solver/): solves plane trusses by joints and by the stiffness method, and computes the bridge of this note with and without crossed diagonals.
- [Support Reactions and Constraint](../../../scripts/plots/statics_support_reactions/): computes the propped cantilever and the influence line.
- [Cable Force Polygon](../../../scripts/plots/statics_cable_force_polygon/): computes the arch under full and half load.

## Exercises

**Exercise 1.** A beam of constant $EI$ runs over two spans of 5 m on three supports and carries 12 kN/m. Remove the middle support, use the mid-deflections $5w\ell^4/(384EI)$ under the load and $R\ell^3/(48EI)$ under a central force ($\ell = 10$ m), and find all reactions.

<details>
<summary>Answer</summary>

Setting the two equal gives $R = \tfrac{5}{8}w\ell = 75$ kN. The ends carry $(120 - 75)/2 = 22.5$ kN each, or $\tfrac{3}{8}wL$ with $L = 5$ m, as for the propped cantilever. That is no accident: by symmetry the beam is level over the middle support, as if it were built in there.

</details>

**Exercise 2.** Bars run from $A(0, 0)$ and $B(4, 0)$ m to a free joint $C(4, 3)$ m. Both have $EA = 2 \times 10^8$ N. A force of 10 kN pushes $C$ in the $x$ direction. Assemble the $2 \times 2$ matrix for $C$, and find its movement and the forces.

<details>
<summary>Answer</summary>

Bar $AC$: $L = 5$ m, $\mathbf{c} = (0.8, 0.6)$, $EA/L = 40$ MN/m. Bar $BC$: $L = 3$ m, $\mathbf{c} = (0, 1)$, $EA/L = 66.7$ MN/m.

```math
K = 40 \begin{bmatrix} 0.64 & 0.48 \\ 0.48 & 0.36 \end{bmatrix} + 66.7 \begin{bmatrix} 0 & 0 \\ 0 & 1 \end{bmatrix} = \begin{bmatrix} 25.6 & 19.2 \\ 19.2 & 81.1 \end{bmatrix}\ \text{MN/m}
```

The solution is $\mathbf{d} = (0.475, -0.1125)$ mm, and the forces are $N_{AC} = 12.5$ kN and $N_{BC} = -7.5$ kN. Two bars and two balances: the method of joints gives the same.

</details>

**Exercise 3.** In the example with three bars, replace the vertical bar by one with twice the area. How do the forces change?

<details>
<summary>Answer</summary>

$`N_1 = EA\,d`$ and $`N_2 = EA\,d/4`$ now, so $`EA\,d\,(1 + 0.3536) = 100`$ kN. The vertical bar carries 73.9 kN instead of 58.6, the others 18.5 instead of 29.3. Making a part stronger brings it more load; its stress falls from 29.3 to 18.5 MPa, not to half.

</details>

**Exercise 4.** For the beam with the influence line, find the moment at 4 m under a crowd load of 5 kN/m over the whole span, first with the influence line and then directly.

<details>
<summary>Answer</summary>

The area under the line is $\tfrac{1}{2} \times 10 \times 2.4 = 12$ m², so $M = 60$ kN·m. Directly: the support carries 25 kN, and $M = 25 \times 4 - 5 \times 4^2/2 = 60$ kN·m.

</details>

**Exercise 5.** A cable spans 100 m with a sag of 10 m and carries 2 kN/m of horizontal length. Find its smallest and largest tension. What happens to them if the sag is halved?

<details>
<summary>Answer</summary>

$H = 2 \times 100^2/80 = 250$ kN in the middle, and $\sqrt{250^2 + 100^2} = 269$ kN at the supports. With 5 m of sag, 500 and 510 kN.

</details>

## References

- Hibbeler, R. C., *Structural Analysis*, 10th ed., Pearson, 2018.
- Kassimali, A., *Matrix Analysis of Structures*, 2nd ed., Cengage Learning, 2012.
- McGuire, W., Gallagher, R. H., and Ziemian, R. D., *Matrix Structural Analysis*, 2nd ed., Wiley, 2000.
- Timoshenko, S. P., and Young, D. H., *Theory of Structures*, 2nd ed., McGraw-Hill, 1965.
- Gere, J. M., and Goodno, B. J., *Mechanics of Materials*, 9th ed., Cengage Learning, 2018.
