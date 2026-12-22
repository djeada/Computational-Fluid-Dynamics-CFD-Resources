# Trusses, Frames and Machines

Look at an old railway bridge, a tower crane or the roof of a sports hall, and you see mostly air. Thin bars are joined into triangles, and the triangles carry trains. Why triangles? And how much force is in each bar?

A solid beam wastes much of its material: when it bends, its top and bottom work hard and the middle hardly at all. A **truss** keeps the parts that work and leaves the rest out. Its bars are only pulled or pushed along their length, never bent, and material is far better at that. This note finds the forces in such bars, joint by joint or by one clever cut, and then turns to frames and machines, whose members do bend.

## Why Triangles

Join four bars into a square with hinges at the corners and push. It folds.

![Four hinged bars folding sideways, and the same frame held by a diagonal](../../../scripts/algorithms/statics_truss_solver/truss_mechanism.png)

The red arrows on the left show a motion in which no bar changes its length, so no bar resists. Add one diagonal and that motion would have to stretch it. A triangle cannot change its shape without changing the length of a side. That is the whole secret of a truss, and it is why a gate has a diagonal and a scaffold has braces.

Counting makes this precise. Let the truss have $j$ joints, $m$ bars and $r$ support reactions. Each joint in a plane gives two equations of balance, and the unknowns are the bar forces and the reactions. If

$$
m + r = 2j
$$

there are as many equations as unknowns. The square has $4 + 3 = 7$ unknowns for 8 equations and can move. With the diagonal, $5 + 3 = 8$. If $m + r$ exceeds $2j$, the truss is **indeterminate**, and stiffness decides how the bars share the load. In space each joint gives three equations, and $2j$ becomes $3j$.

The count can be fooled. A long truss with two diagonals in one panel and none in the next has the right number of bars, and folds at the empty panel. A computer checks the rank of the equilibrium equations instead, which cannot be fooled.

## The Ideal Truss

The calculation assumes that the bars are straight, joined by frictionless pins, and loaded only at the joints. Every bar is then a two-force member: the force in it runs along its axis. We call it $N$, positive if the bar is pulled and negative if it is pushed.

Real joints are bolted or welded plates that do not turn freely, so real bars bend slightly. For slender bars whose centre lines meet in one point at each joint these additional stresses are small, and the ideal truss gives the main forces well. A load that sits between the joints is another matter. It bends its bar directly, and that bar must be checked as a beam as well.

## Joint by Joint

Take the smallest truss there is, with joints $A(0, 0)$, $B(0, 3)$ and $C(4, 0)$ m, a pin at $A$ and a roller at $C$. A force of 12 kN pushes on $B$ to the right.

![A three-bar truss with its forces, and the closed triangle of the forces on the loaded joint](../../../scripts/algorithms/statics_truss_solver/truss_triangle.png)

A joint is a [particle](./particle_equilibrium.md), and at $B$ only two forces are unknown. Assume that both bars pull at the joint. The bar $BC$ has length 5 m and leaves $B$ in the direction $(4, -3)/5$; the bar $AB$ goes straight down. So

$$
x: \quad 12 + \tfrac{4}{5} N_{BC} = 0 \implies N_{BC} = -15\ \text{kN},
\qquad y: \quad - N_{AB} - \tfrac{3}{5} N_{BC} = 0 \implies N_{AB} = 9\ \text{kN}
$$

The minus sign says that $BC$ pushes. In the right panel the three forces on the joint are drawn head to tail and close, and the sides are in the ratio 3 to 4 to 5 of the truss itself.

Go on to $C$, where the roller can only push upwards. The horizontal balance gives $N_{AC} = 12$ kN, and the vertical one gives the roller force, 9 kN. Finally $A$ needs 12 kN to the left and 9 kN down from the pin. The whole truss offers an independent check: the load turns it about $A$ with $12 \times 3 = 36$ kN·m, and the roller holds against it with $9 \times 4 = 36$ kN·m.

The method is always the same: go to a joint with no more than two unknown forces, solve it, move to the next. Draw every unknown as a pull. A negative result is then a push, and there is only one place where the sign can go wrong.

### Bars that do nothing

Sometimes a joint can be solved at a glance.

- If only two bars meet at a joint, not in line, and nothing else acts there, neither carries any force.
- If three bars meet at an unloaded joint and two of them are in line, the third carries nothing.

In both cases the odd bar would pull the joint in a direction in which nobody pulls back. It is tempting to remove such bars. They are there for other loads, and they hold the long compressed bars in place, which would otherwise buckle.

## One Clever Cut

To find one bar in the middle of a long bridge we need not walk there joint by joint. Cut the bridge in two, right through that bar.

The bridge below is a **Pratt** truss, 16 m long in four panels and 3 m deep, with 24 kN in the middle. By symmetry each support carries 12 kN. We want the three bars of the second panel.

![A Pratt truss with its bar forces and a cut, and the left part with the forces of the three cut bars](../../../scripts/algorithms/statics_truss_solver/truss_section.png)

Everything left of the cut must be in balance under the support force and the three cut bars. Three unknowns and three equations; and by choosing the moment centres well, each equation gets one unknown.

- Two of the cut bars, the diagonal and the bottom chord, aim at the joint at $x = 8$ m, marked with a cross. Moments about it leave only the top chord: $12 \times 8 + 3N_{\text{top}} = 0$, so $`N_{\text{top}} = -32`$ kN.
- The top chord and the diagonal meet at the top joint at $x = 4$ m. About that point, $12 \times 4 - 3N_{\text{bottom}} = 0$, so $`N_{\text{bottom}} = 16`$ kN.
- The chords are horizontal, so only the diagonal can balance the vertical force: $12 - \tfrac{3}{5}N_{\text{diag}} = 0$, so $`N_{\text{diag}} = 20`$ kN.

The horizontal balance has not been used and checks the rest: $-32 + 16 + \tfrac{4}{5}(20) = 0$.

These results explain how a truss works as a whole. The chords, one pushed and one pulled at a distance of 3 m, form a couple that carries the bending moment. The diagonals carry the shear force. A deeper truss has smaller chord forces, in inverse proportion to its depth.

They also explain the shape. In the Pratt truss the long diagonals are pulled and the short verticals are pushed, which is sensible in steel, because long thin bars buckle when pushed ([Column Buckling](../strength_materials/buckling.md)). Turn the diagonals round and you have the **Howe** truss, in which they are pushed; it suits timber beams with steel rods as verticals. The **Warren** truss has diagonals only, in alternating directions, alternately pushed and pulled.

## In Space, and by Computer

A tripod stands on $A(2, 0, 0)$, $B(-1, \sqrt{3}, 0)$ and $C(-1, -\sqrt{3}, 0)$ m with its top at $(0, 0, 3)$ m. The load on the top is 12 kN down and 3 kN in the $x$ direction. Each leg is $\sqrt{13} = 3.606$ m long. Symmetry makes $N_B = N_C$, and the other two equations at the top are

$$
2N_A - 2N_B = -3 \sqrt{13},
\qquad 3N_A + 6N_B = -12 \sqrt{13}
$$

so $N_A = -8.41$ kN and $N_B = N_C = -3.00$ kN. All legs are pushed. If the sideways load exceeded 8 kN, legs $B$ and $C$ would be pulled, and feet that only rest on the ground would lift.

For larger trusses one writes the balance of all joints at once. The unknown bar forces $\mathbf{N}$ and reactions $\mathbf{R}$ satisfy

```math
A \begin{bmatrix} \mathbf{N} \\ \mathbf{R} \end{bmatrix} = -\mathbf{P}
```

where $\mathbf{P}$ holds the loads on the joints and each bar contributes one column, with its unit vector at one end and the opposite one at the other. The bridge above has 17 bars and 3 reactions for its 10 joints, a $20 \times 20$ system. The script linked below assembles and solves it, and reports the free motion if there is one. [Structural Analysis](./structural_analysis.md) goes on from here to deflections and to trusses with more bars than statics can handle.

## Frames: Members That Bend

A beam, 3 m long, is hinged to a wall at $A$ and propped by a sloping strut that reaches it at $C$, 2 m out. The strut starts at the wall 1.5 m below $A$. A load of 6 kN hangs from the end $B$.

![A beam on a strut, and the two members drawn apart with the forces on each](../../../scripts/algorithms/statics_truss_solver/beam_and_strut.png)

This looks like a truss, but the load does not act at a joint of two-force members. The beam is loaded at three points and bends. Such a structure is a **frame**, and the method is to take it apart and draw every member by itself.

The strut is loaded only at its ends, so its force $S$ points along it, in the direction $(0.8, 0.6)$. The beam then has three unknowns. Moments about $A$ give the first:

$$
0.6S \times 2 = 6 \times 3 \quad \implies \quad S = 15\ \text{kN}
$$

and the forces the others: $A_x = -12$ kN, $A_y = 6 - 9 = -3$ kN. The wall pulls the beam back, and holds it *down*, which few people guess. The strut pushes with two and a half times the load.

In the right panel the 15 kN at the pin $C$ appears twice, once on each member, in opposite directions. That is Newton's third law, and forgetting to reverse the force is the usual mistake. The beam bends most at the pin, where the moment is $6 \times 1 = 6$ kN·m. If we had treated the beam as a truss bar, we would have missed the bending altogether, and in a real beam it causes most of the stress.

## Machines

A **machine** is a frame that is meant to move, and to change a force on the way. The method is the same. Squeeze a pair of pliers with 100 N at 90 mm from the pivot; the jaws grip 20 mm from it. One half of the pliers, on its own, turns about the pivot, so the grip is $100 \times 90/20 = 450$ N. Both forces push that half in the same direction, so the pivot has to supply $100 + 450 = 550$ N. The part that nobody looks at carries the most.

When the motion of a machine is known, the principle of [virtual work](./virtual_work.md) gives the ratio of the forces directly, without taking anything apart.

## Related Scripts

- [Plane Truss Solver](../../../scripts/algorithms/statics_truss_solver/): solves plane trusses by the method of joints and by the stiffness method, finds mechanisms, and draws the examples of this note.

## Exercises

**Exercise 1.** A triangular roof truss spans 6 m and rises 2 m to its top, where it carries 30 kN. Find the forces in the rafters and the tie. What happens to them if the roof is made half as high?

<details>
<summary>Answer</summary>

Each support carries 15 kN, and a rafter is $\sqrt{13} = 3.606$ m long. At a support, $15 + N_1(2/3.606) = 0$ gives $N_1 = -27.0$ kN, and $N_2 = 27.0(3/3.606) = 22.5$ kN in the tie.

With 1 m of rise the rafter is 3.162 m long: $-47.4$ kN and 45 kN. The tie force is inversely proportional to the rise.

</details>

**Exercise 2.** Count joints, bars and reactions for the bridge with four panels. Then take away the diagonal of the first panel and put a second one into the third. What does the count say, and what does the bridge do?

<details>
<summary>Answer</summary>

There are 10 joints, 17 bars (4 top, 4 bottom, 5 vertical, 4 diagonal) and 3 reactions: $17 + 3 = 20 = 2 \times 10$.

The count is unchanged, but the first panel is now a hinged rectangle and folds. The rank of the equations drops from 20 to 19, while the third panel has one bar too many.

</details>

**Exercise 3.** In the bridge the load moves from the middle to the bottom joint at $x = 4$ m. Find the three bars of the second panel again.

<details>
<summary>Answer</summary>

The left support now carries $24 \times 12/16 = 18$ kN, the right one 6 kN. Keep the right part, on which only the 6 kN acts. About the bottom joint at 8 m: $3N_{\text{top}} = -6 \times 8$, so $`N_{\text{top}} = -16`$ kN. About the top joint at 4 m: $3N_{\text{bottom}} = 6 \times 12$, so $`N_{\text{bottom}} = 24`$ kN.

The diagonal pulls the right part up at the bottom joint, together with the 6 kN of the support: $6 + \tfrac{3}{5}N_{\text{diag}} = 0$, so $`N_{\text{diag}} = -10`$ kN. The diagonal is now pushed. Bridges with moving loads need diagonals that can take both.

</details>

**Exercise 4.** At an unloaded joint of a bottom chord two chord bars in line meet one vertical bar. What are the forces? What changes if 5 kN hangs from the joint?

<details>
<summary>Answer</summary>

The vertical carries nothing, and the two chord bars carry equal forces. With the load, the vertical carries exactly 5 kN, pulled; the chord forces on the two sides of the joint remain equal to each other.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Beer, F. P., Johnston, E. R., and Mazurek, D. F., *Vector Mechanics for Engineers: Statics*, 12th ed., McGraw-Hill Education, 2019.
- Meriam, J. L., Kraige, L. G., and Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Hibbeler, R. C., *Structural Analysis*, 10th ed., Pearson, 2018.
- Timoshenko, S. P., and Young, D. H., *Theory of Structures*, 2nd ed., McGraw-Hill, 1965.
