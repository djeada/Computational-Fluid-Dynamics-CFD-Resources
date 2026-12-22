# Virtual Work and Stability of Equilibrium

A toggle clamp holds a workpiece on a milling table. You press the handle with one hand, the links snap almost straight, and the clamp grips with the force of several people. Where does that force come from?

We could take the clamp apart, draw a free-body diagram of each link and solve for all the pin forces. There is a shorter way. Push the handle a hair further and watch what moves. The hand travels far, the jaw hardly at all. If nothing is lost in the pins, the work that goes in comes out, so the force must grow as the travel shrinks. That is the whole idea of **virtual work**: test a balance by imagining a tiny movement. It finds forces without the pin reactions, and, as the second half of this note shows, it also tells whether a balance will last.

## The Clamp

Two links of length $L$ are joined at the knee $B$. The far end of one is pinned at $A$. The end of the other, $C$, pushes a slider along the line through $A$. Each link makes the angle $\theta$ with that line. The hand presses the knee down with $P$; the workpiece pushes back on the slider with $F$.

Measured from $A$, the knee is at the height $y = L\sin\theta$ and the slider at the distance $x = 2L\cos\theta$. Now let the angle change by a tiny $\delta\theta$. The positions change by

```math
\delta y = L \cos \theta \,\delta \theta,
\qquad \delta x = -2L \sin \theta \,\delta \theta
```

The hand pushes towards smaller $y$ and the workpiece towards smaller $x$, so together they do the work

```math
\delta W = -P\,\delta y - F\,\delta x = (-PL\cos\theta + 2FL\sin\theta)\,\delta\theta
```

In balance this is zero, and

$$
F = \frac{P}{2 \tan \theta}
$$

![A toggle clamp with its forces and the matching small movements, and the force ratio against the angle with and without pin friction](../../../scripts/plots/statics_virtual_work_stability/toggle_clamp.png)

At $20^\circ$, drawn on the left, 200 N become 275 N. The small grey arrows show why: while the knee moves by 3 mm, the slider moves by 2.2 mm, and $200 \times 3 = 275 \times 2.2$, up to rounding. At $5^\circ$ the slider moves by only 0.175 mm for each millimetre of the knee, and the force is 1143 N.

The formula promises an infinite force for straight links. No clamp delivers that. Here friction in the pins matters more the straighter the links are. A pin of radius $r$ with a coefficient of friction $\mu$ shifts the force in a link by $\mu r$ off the centre of the pin, on opposite sides at the two ends, which tilts its line by the angle $\sin^{-1}(2\mu r/L)$. With pins of 10 mm radius, $\mu = 0.15$ and links of 0.2 m this is only $0.86^\circ$. But it adds to $\theta$. The red curve on the right lags behind, 4.9 instead of 5.7 at $5^\circ$, and never exceeds 33. The rule "work in equals work out" fails quietly, just where the clamp is most useful. Real clamps go slightly past the straight position, so that the grip itself keeps them closed.

## Why It Works

For one particle there is nothing to prove. If the forces on it balance, their sum does no work in any small displacement $\delta\mathbf{r}$. If they do not, a displacement in the direction of the resultant gives positive work. So "no work for every small displacement" says the same as "balance".

For a rigid body, a small displacement is a shift $\delta\mathbf{r}_O$ and a turn $\delta\boldsymbol{\theta}$. Summing the work of all forces gives

$$
\delta W = \left(\sum \mathbf{F}\right) \cdot \delta \mathbf{r}_O +
\left(\sum \mathbf{M}_O\right) \cdot \delta \boldsymbol{\theta}
$$

It vanishes for every shift and turn exactly when forces and moments balance. The principle is the old conditions in a new form, not a new law of nature.

The gain comes with several bodies joined together. Choose displacements that the joints allow. Then the forces in a frictionless pin act on both parts, equal and opposite, at a point that moves the same way for both, and their work cancels. The force of a smooth guide is at right angles to the motion and does none. A rigid link keeps its length. A fixed support does not move. All these unknown forces drop out, and only the applied ones remain:

$$
\delta W = 0 \quad \text{for every small movement that the joints allow}
$$

The movement is called **virtual** because it need not happen. It is a thought experiment on the geometry, done at one instant with all forces held at their values. Friction does work, so wherever something slides against friction, that force has to be counted with the applied ones.

If the position of the whole system is given by a few independent numbers $q_1, \dots, q_n$, angles or lengths, then each of them can be varied alone and gives one equation. A machine with one degree of freedom needs one equation, even if it has twenty parts. In practice: write the coordinate of each applied force, measured from a *fixed* point, as a function of $q$; differentiate; add up the work with its signs.

## Energy Landscapes

Weights and springs have a further convenience. Their work depends only on where they start and end, so it can be stored in a function, the **potential energy** $V$:

| Force | Potential energy |
| --- | --- |
| weight $W$ at height $y$ | $Wy$ |
| spring of stiffness $k$, stretched or squeezed by $s$ | $\tfrac{1}{2}ks^2$ |
| torsional spring $k_t$, twisted by $\theta$ | $\tfrac{1}{2}k_t\theta^2$ |

Then $`\delta W = -\delta V`$, and balance means that $V$ does not change for a small movement:

$$
\frac{dV}{dq} = 0
$$

Picture $V(q)$ as a landscape with a ball in it. The ball can rest wherever the ground is level. But in a valley it returns when nudged, and on a summit it rolls away. So the sign of the curvature decides:

- $d^2V/dq^2 > 0$: a valley, **stable**;
- $d^2V/dq^2 < 0$: a summit, **unstable**;
- $d^2V/dq^2 = 0$: look at higher derivatives; this is where something is about to change.

With several coordinates the curvature becomes the matrix of second derivatives, and all its eigenvalues must be positive.

Free-body diagrams cannot make this distinction. A pencil balanced on its tip satisfies every equation of balance.

## The Bar That Buckles

A rigid bar of length $L$ stands on a hinge with a torsional spring $k_t$ and carries a load $P$ on its top. If it tilts by $\theta$, the spring stores energy and the load sinks by $L(1 - \cos\theta)$:

$$
V = \tfrac{1}{2} k_t \theta^2 - PL(1 - \cos \theta),
\qquad \frac{dV}{d\theta} = k_t \theta - PL \sin \theta,
\qquad \frac{d^2V}{d\theta^2} = k_t - PL \cos \theta
$$

The upright bar, $\theta = 0$, is in balance under any load. Its curvature is $k_t - PL$. So it is stable up to the **critical load**

$$
P_{cr} = \frac{k_t}{L}
$$

and unstable beyond. With $k_t = 2$ kN·m/rad and $L = 1$ m, that is 2 kN.

![Energy of the bar for three loads, and its equilibria against the load with and without an initial tilt](../../../scripts/plots/statics_virtual_work_stability/bar_bifurcation.png)

On the left, the valley at zero gets flatter as the load grows, and above 2 kN it turns into a hill between two new valleys. At 2.5 kN the bar rests at $\theta/\sin\theta = P/P_{cr} = 1.25$, which gives $\pm 65^\circ$. On the right the equilibria are drawn against the load. At 2 kN the path forks. This is called a **bifurcation**, and a compressed [column](../strength_materials/buckling.md) does the same, with its bending stiffness in the role of the spring.

The orange curve is the reason to respect a critical load well before it is reached. Real bars are never quite straight. One that leans by $2^\circ$ from the start has no fork at all. It bends from the first newton, reaches $10^\circ$ at 1.61 kN and $20^\circ$ at 1.84 kN. A test on such a bar would show no sudden event at 2 kN, only a structure that has become useless earlier. The perfect bar is the misleading one.

## The Arch That Snaps

Not every loss of stability is a fork. Two bars of $L = 0.5$ m form a flat roof with its top at $B$. The left foot is pinned, the right one slides against a spring of $k = 4$ kN/m that is relaxed when the bars slope at $\theta_0 = 30^\circ$. Press down on the top with $P$.

As the roof flattens to the angle $\theta$, the spring is squeezed by $2L(\cos\theta - \cos\theta_0)$, and the load sits at the height $L\sin\theta$:

$$
V = 2kL^2(\cos \theta - \cos \theta_0)^2 + PL \sin \theta
$$

Setting the derivative to zero gives the load that holds the roof at the angle $\theta$:

$$
P = 4kL(\cos \theta - \cos \theta_0) \tan \theta
$$

At $20^\circ$, for instance, $P = 8000 \times (0.9397 - 0.8660) \times 0.3640 = 214$ N.

![The two-bar arch, its energy for four loads, and the load against the angle with the jump at the limit](../../../scripts/plots/statics_virtual_work_stability/statics_virtual_work_stability.png)

Follow the right panel from $30^\circ$, where the load is zero. The roof carries more as it flattens, up to 221 N at $17.6^\circ$. Beyond that point it carries *less*. A weight does not become lighter to suit it, so past the summit there is no balance nearby, and the roof snaps through to about $-34^\circ$, hanging downwards. The middle panel shows the same event as a landscape. The upper valley, at 100 N still comfortable, is shallow at 180 N and has gone at 240 N.

The summit is where $dP/d\theta = 0$. With $c = \cos\theta$ this works out to $c^3 = \cos\theta_0$, and the largest load is

$$
P^{\ast} = 4kL \sin^3 \theta^{\ast}
$$

The lid of a jam jar clicks this way, and so does the dome of a push button. Flat domes and arches fail this way.

One more look at the panel: at 180 N there are three equilibria, two of them stable. Which one the roof is in depends on its history. The equations of balance cannot tell.

## Bodies That Deform

If the parts are elastic, the internal forces do work as well, and the principle reads: the virtual work of the loads equals the virtual work of the internal forces. Two classics follow.

Take the real movements of a truss with an *imagined* load of one at some point. The work of the imagined load is the deflection we want, and the work inside is the sum over the bars, which gives $`\Delta = \sum NnL/(EA)`$, used in [Structural Analysis](./structural_analysis.md).

Take the real stresses with *imagined* displacements, each non-zero only around one node of a mesh, and every node yields one equation. That is the [weak form](../../numerical/fem/weak_formulation_pde.md) on which the finite element method rests. In [dynamics](../dynamics/lagrangian_mechanics.md) the same idea leads to Lagrange's equations.

## Related Scripts

- [Virtual Work and Stability](../../../scripts/plots/statics_virtual_work_stability/): computes the clamp, the bar and the arch, with their energies, equilibria and limits.
- [Plane Truss Solver](../../../scripts/algorithms/statics_truss_solver/): uses the unit-load form of virtual work to check a truss deflection.

## Exercises

**Exercise 1.** A clamp with equal links at $10^\circ$ is pressed at the knee with 500 N. Find the grip without friction, and the angle that would give 5 kN.

<details>
<summary>Answer</summary>

$500/(2\tan 10^\circ) = 1418$ N. For 5 kN, $\tan\theta = 0.05$ and $\theta = 2.86^\circ$. With the pin friction of the note's example, the effective angle would be $3.72^\circ$ and the grip only 3.84 kN.

</details>

**Exercise 2.** A uniform ladder of 196 N stands on a smooth floor and leans on a smooth wall at $60^\circ$. Use virtual work to find the horizontal force at its foot that holds it.

<details>
<summary>Answer</summary>

The foot is at $x = L\cos\theta$ from the wall, the weight at $y = \tfrac{1}{2}L\sin\theta$. With $P$ pushing towards the wall,

```math
\delta W = -P\,\delta x - W\,\delta y = \left(PL\sin\theta - \tfrac{1}{2}WL\cos\theta\right)\delta\theta = 0
```

so $P = W/(2\tan\theta) = 56.6$ N. The normal forces of floor and wall never appeared.

</details>

**Exercise 3.** A scissor lift has a single pair of crossed arms, each 2 m long, hinged at their middle. It carries 3 kN on its platform. The lower ends are pulled together by a horizontal cylinder. Find its force when the arms slope at $30^\circ$ and at $10^\circ$.

<details>
<summary>Answer</summary>

The platform is at $y = 2\sin\theta$, the sliding foot at $x = 2\cos\theta$. $`-3000\,\delta y - F\,\delta x = 0`$ gives $F = 3000/\tan\theta$: 5.2 kN at $30^\circ$ and 17.0 kN at $10^\circ$. The lift is hardest to start from its lowest position.

</details>

**Exercise 4.** Show that the bar at 2.5 kN is stable in its tilted position.

<details>
<summary>Answer</summary>

There $\theta = 1.131$ rad $= 64.8^\circ$, and $k_t - PL\cos\theta = 2000 - 2500 \times 0.426 = 936$ N·m/rad, which is positive.

</details>

**Exercise 5.** Find all equilibria of the arch under 150 N, and say which are stable.

<details>
<summary>Answer</summary>

Solving $8000(\cos\theta - 0.8660)\tan\theta = 150$ numerically gives $25.0^\circ$ (stable), $8.7^\circ$ (unstable, the top of the ridge between the valleys) and $-33.1^\circ$ (stable, snapped through). The load is below 221 N, so the original position still exists, but a firm enough push can carry the roof over the ridge.

</details>

## References

- Hibbeler, R. C., *Engineering Mechanics: Statics*, 14th ed., Pearson, 2016.
- Meriam, J. L., Kraige, L. G., and Bolton, J. N., *Engineering Mechanics: Statics*, 9th ed., Wiley, 2018.
- Beer, F. P., Johnston, E. R., and Mazurek, D. F., *Vector Mechanics for Engineers: Statics*, 12th ed., McGraw-Hill Education, 2019.
- Lanczos, C., *The Variational Principles of Mechanics*, 4th ed., University of Toronto Press, 1970 (Dover reprint, 1986).
- Timoshenko, S. P., and Gere, J. M., *Theory of Elastic Stability*, 2nd ed., McGraw-Hill, 1961.
- Thompson, J. M. T., and Hunt, G. W., *A General Theory of Elastic Stability*, Wiley, 1973.
- Bažant, Z. P., and Cedolin, L., *Stability of Structures: Elastic, Inelastic, Fracture and Damage Theories*, Oxford University Press, 1991.
