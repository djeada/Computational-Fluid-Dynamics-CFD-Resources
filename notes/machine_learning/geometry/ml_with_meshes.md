# Machine Learning for Mesh Generation

An experienced engineer looks at a new geometry and knows where the cells must go: small ones at the nose, thin ones along the wall, a fine region in the wake. Nobody has computed this. It comes from having seen many flows. Could a network acquire the same eye?

To answer this we first need to know what a good mesh is. Then we can compare three ways of getting one: equal cells, a solver that improves its own mesh, and a model that has learned from earlier cases.

## What Is a Good Mesh?

The same number of cells can give a good or a useless result.

![Twenty equal elements and twenty elements placed by curvature for a thin layer](../../../scripts/algorithms/adaptive_mesh_sizing/mesh_uniform_and_adapted.png)

The problem is the one-dimensional layer $`u'' = \mathrm{Pe}\,u'`$ with $u(0) = 0$ and $u(1) = 1$. The number $\mathrm{Pe}$ compares advection with diffusion, and here it is 300, so the layer is $1/300$ thick. On the left, twenty equal elements cannot see the layer, and the solution oscillates far away from it. On the right, the same twenty elements are placed so that nearly half lie in the layer. The solution is on the curve everywhere. The errors differ by a factor of 350.

Where should the elements be? On an element of length $h$, a straight line differs from a curve by an amount proportional to $h^2|u''|$. More precisely, the squared error collected on one element is

```math
e^2 = \frac{h^5\,u''^2}{120}
```

if the line passes through both end points. Now let $\rho = 1/h$ be the number of elements per length. There are $\rho$ elements per length and each contributes $h^5u''^2$, so we want to minimize $`\int\rho^{-4}u''^2\,\mathrm{d}x`$ while $`\int\rho\,\mathrm{d}x`$, the total number, stays fixed. The best trade is reached when moving an element from one place to another changes nothing, that is, when $\rho^{-5}u''^2$ is the same everywhere:

$$
\rho \propto |u''|^{2/5}
$$

Elements go where the solution bends. The small exponent says that they should not all go there.

**Example.** On $[0, \frac{3}{4}]$ let $|u''| = 1$ and on $[\frac{3}{4}, 1]$ let $|u''| = 32$. The density in the second part must be $32^{2/5} = 4$ times larger. The first part is three times longer, so the elements are shared as $3 : 4$. With four elements we take two and two, with the lengths $0.375$ and $0.125$. The squared error is

$$
\frac{2 \times 0.375^5 + 2 \times 0.125^5 \times 32^2}{120} = 6.4 \times 10^{-4}
$$

Four equal elements have $0.25^5(3 + 32^2)/120 = 8.4 \times 10^{-3}$. The errors themselves are $0.025$ and $0.091$, better by a factor of $3.6$ for nothing but moving two points.

Placing nodes so that each element holds the same share of $\rho$ is called *equidistribution*. It gives the mesh as soon as $\rho$ is known.

### In More Dimensions

In a boundary layer the solution bends strongly across the wall and hardly along it. The cells should be thin in one direction and long in the other. This is described by a matrix $\mathcal{M}$ at each point, the *metric*. An edge $\mathbf{e}$ has the right length if $\mathbf{e}^T\mathcal{M}\mathbf{e} = 1$. With the wanted sizes $h_1$ and $h_2$ in two perpendicular directions,

```math
\mathcal{M} = R\begin{pmatrix}1/h_1^2 & 0\\ 0 & 1/h_2^2\end{pmatrix}R^T
```

where the rotation $R$ contains these directions. The second derivatives of the solution form a matrix as well, and the best metric follows from it just as $\rho$ follows from $u''$ (Loseille and Alauzet, 2011).

Curvature is also not the whole story. If only the drag is wanted, an error far downstream does no harm even if it is large. The *adjoint* solution tells how strongly an error at each place affects the drag. Multiplied with the local residual, it shows where refinement pays (Becker and Rannacher, 2001; Venditti and Darmofal, 2000). So there is no mesh that is best for everything. There is a best mesh for a purpose.

## The Solver Finds It by Itself

The formula has a catch. We need $u''$ to make the mesh, and the mesh to compute $u$. The classical way out is a loop: solve on some mesh, estimate the curvature from the result, make a new mesh, and repeat.

![Error against the number of flow solutions for adaptation from a uniform and from a learned mesh, at two Peclet numbers](../../../scripts/algorithms/adaptive_mesh_sizing/mesh_adaptation_loop.png)

On the left, with $\mathrm{Pe} = 300$ and 40 elements, the loop (red) needs three solutions to come from an error of $0.08$ to $1.2 \times 10^{-4}$. After that little changes.

On the right, with $\mathrm{Pe} = 3000$, the same loop fails. After nine solutions the error is still $0.23$. The first solution oscillates over the whole domain. The loop sees curvature everywhere, refines everywhere, and learns nothing about the layer.

One small change repairs it (violet). The curvature is taken from an upwind solution, which is inaccurate but does not oscillate. After four solutions the error is $4 \times 10^{-5}$. This is a typical experience with adaptation: it works, once somebody has understood why it did not.

You may notice that this is even better than the mesh made from the *exact* curvature (dashed). Our formula minimizes the error of a line drawn through exact values. The solver does not produce exact values. The formula is a good guide and not a theorem about the solver.

## Learning the Mesh

The loop costs several solutions for each new case. If many similar cases have been adapted before, a model can learn the result: from the geometry and the flow conditions to the element size.

In our example a polynomial is fitted to the logarithm of $\rho$ from seven Péclet numbers between 10 and 1000. No neural network is needed for two inputs. Two decisions matter much more than the kind of model.

*Learn the logarithm.* The element sizes range over several powers of ten. With the plain size, an error of a factor of ten in the smallest elements would hardly show in the loss, and these are the ones that count.

*Give it the right variable.* The layer has a thickness of $1/\mathrm{Pe}$. If the model is given the wall distance in units of this thickness, all cases look nearly alike. If it is given the plain position $x$, it must discover this by itself. The training error is then four times larger, and at $\mathrm{Pe} = 3000$ the mesh gives an error of $2 \times 10^{-3}$ instead of $1.2 \times 10^{-4}$. In a real boundary layer the corresponding choice is $y^+$ or the distance divided by the layer thickness ([Boundary Layers in Meshes](../../../practice/mesh_generation/boundary_layers.md)).

![Learned and optimal element sizes, and errors against the number of elements inside and outside the training range](../../../scripts/algorithms/adaptive_mesh_sizing/adaptive_mesh_sizing.png)

On the left, the learned sizes (dashed) follow the optimal ones closely for the first two cases. For $\mathrm{Pe} = 3000$, which lies outside the training range, they wander off in the middle.

In the centre, for $\mathrm{Pe} = 300$, the learned mesh is as good as the optimal one: from 14 elements on, its error is at most $`30\%`$ larger. Equal elements are worse by a factor of a hundred to a thousand and more.

On the right, for $\mathrm{Pe} = 3000$, the learned mesh is up to $8.6$ times worse than the optimal one. That is a large loss, and still far better than equal elements. A learned mesh fails gently. If the size is wrong by a factor of two somewhere, the solution there is less accurate, but it is still a solution of the right equation. This is a great difference from a network that predicts the flow itself. Of all places where a learned model can enter CFD, this is one of the safest.

## Guess, Then Check

Look again at the figure of the loop. The orange curve starts from the learned mesh. At $\mathrm{Pe} = 300$ it is at the goal with the first solution. The classical loop needs three. At $\mathrm{Pe} = 3000$, where the simple loop fails, the learned mesh is right at once, because it never sees an oscillation.

This suggests a combination. The model proposes the first mesh, and the loop improves it. If the guess is good, two or three solutions are saved. If it is bad, the loop repairs it.

The word "repairs" must be used with care, however. The orange curve on the right does not improve in the following cycles. It gets slightly worse, up to $2.4 \times 10^{-4}$, since the loop still estimates the curvature in the unreliable way. A good start does not cure a bad estimator.

What is the gain? Two solutions per case, in our example. The seven training cases also had to be solved, by the loop if there is no exact solution. The model pays off after about ten further cases. In three dimensions, where each solution takes hours and an adjoint has to be solved as well, the gain per case is larger, and so is the price of the training data.

## What Has Been Tried

Huang et al. (2021) treat the size of the cells as a picture. For random two-dimensional shapes in a wind tunnel, a convolutional network receives an image of the shape and returns an image of the mesh density. They used $`20\,000`$ simulations for training. This number should be compared with what the meshes will be used for.

Zhang et al. (2020) let a network predict the cell size at a point from the geometry and the parameters of the equation, and pass it to a standard mesh generator. The targets come from a posteriori error estimates.

Chen and Fidkowski (2020) learn a part of the loop. A network estimates the error of the output, which would otherwise require the adjoint solution, and the ordinary adaptation does the rest.

Yang et al. (2023) see refinement as a game of many moves. Each refinement is an action, and the reward is the reduction of the error. The attraction is that no optimal meshes are needed as examples. A solver is, in every step of the training.

In MeshGraphNets (Pfaff et al., 2021), a [graph network](../neural_networks/graph_neural_networks.md) that predicts the flow also adapts its mesh as the solution moves.

## How to Judge a Learned Mesh

Not by its difference from the target mesh. Two quite different meshes can give the same drag, and two similar ones can differ exactly where it matters. The only test is to solve on it.

Plot the error of the wanted quantity against the number of cells for three families of meshes: the present practice, the classical adaptation, and the learned ones. Compare at the same number of cells. Include cases outside the training range. And look at the cells: a size field that jumps from one place to the next gives distorted cells, whatever its mean error is ([Mesh Quality](../../../practice/mesh_generation/mesh_quality.md)).

Compare also with a good rule. In our example, take "half of the elements, equally spaced, within eight thicknesses of the wall". With 40 elements this gives errors of $4.6 \times 10^{-4}$ and $2.7 \times 10^{-4}$ for the two Péclet numbers. The learned meshes have $0.8 \times 10^{-4}$ and $1.2 \times 10^{-4}$, equal elements $0.08$ and $0.34$. The model beats the rule, but most of the gain comes from the rule. For attached flow over a wing such rules are well known. A learned model has its best chance where the flow itself decides, as with shocks, free shear layers and separation, and where many similar cases follow each other.

## Related Scripts

- [Adaptive Mesh Sizing](../../../scripts/algorithms/adaptive_mesh_sizing/): equal, optimal and learned meshes for the thin layer, the classical loop, and the choice of the input.
- [GNN Message Passing on a Cylinder Mesh](../../../scripts/plots/gnn_message_passing/): networks that work on a mesh.

## Exercises

**Exercise 1.** Repeat the four-element example with one element in the first part and three in the second. Is this better?

<details>
<summary>Answer</summary>

The lengths are $0.75$ and $0.0833$. The squared error is $(0.75^5 + 3 \times 0.0833^5 \times 1024)/120 = (0.2373 + 0.0123)/120 = 2.1 \times 10^{-3}$, or an error of $0.046$.

It is worse than two and two ($0.025$). Too much refinement in one place starves the other.

</details>

**Exercise 2.** Five cells have the residuals $0.8, 0.1, 0.5, 0.05, 0.3$, and the adjoint gives them the weights $0.1, 2, 0.4, 1, 0.05$. The contribution to the error in drag is the product. Refine the smallest number of cells that hold $`60\%`$ of the total (Dörfler, 1996). Which are they? What would the residual alone have suggested?

<details>
<summary>Answer</summary>

The products are $0.08, 0.2, 0.2, 0.05, 0.015$ with the sum $0.545$. Cells 2 and 3 together hold $0.4$, which is $`73\%`$, and one of them alone is not enough.

By its residual, cell 1 would have come first. But its error hardly affects the drag.

</details>

**Exercise 3.** Cell sizes between $10^{-4}$ m and $10^{-1}$ m are scaled to $[0, 1]$, once linearly and once by their logarithm. Where do $10^{-3}$ m and $10^{-2}$ m end up?

<details>
<summary>Answer</summary>

Linearly at $0.009$ and $0.099$, logarithmically at $0.333$ and $0.667$.

In the linear scale everything below 1 cm is squeezed into the lowest tenth. A model that confuses $10^{-4}$ with $10^{-3}$ is off by $0.009$ and would be called accurate.

</details>

**Exercise 4.** In a region of $1 \times 0.5$ m the wanted sizes are $0.01$ m along $x$ and $0.1$ m along $y$. Is the edge $(0.01, 0.05)$ m too long or too short? About how many triangles fill the region, if a triangle with three edges of length 1 has the area $\sqrt3/4$?

<details>
<summary>Answer</summary>

$\mathbf{e}^T\mathcal{M}\mathbf{e} = (0.01/0.01)^2 + (0.05/0.1)^2 = 1.25$, so its length is $1.12$ and it is slightly too long.

Measured in the wanted sizes, the region is $100 \times 5$ units large, with the area 500. This makes $500/0.433 = 1155$ triangles.

</details>

**Exercise 5.** For $\mathrm{Pe} = 300$, 320 equal elements give an error of $2.44 \times 10^{-3}$, and 80 adapted ones $1.73 \times 10^{-5}$. How many equal elements would match the 80, if the error falls with the square of the number? What if the same layer covers a wall in three dimensions?

<details>
<summary>Answer</summary>

$320\sqrt{2.44 \times 10^{-3}/1.73 \times 10^{-5}} = 3800$, which is 48 times more.

In three dimensions, equal cells have to be small in all directions, so the factor enters three times: $48^3 \approx 10^5$. Cells that are thin only across the layer need the factor once. This is why boundary layers are meshed with flat prisms.

</details>

## References

- Becker, R., & Rannacher, R., "An optimal control approach to a posteriori error estimation in finite element methods", *Acta Numerica* 10, 1–102, 2001.
- Venditti, D. A., & Darmofal, D. L., "Adjoint error estimation and grid adaptation for functional outputs: application to quasi-one-dimensional flow", *Journal of Computational Physics* 164(1), 204–227, 2000.
- Dörfler, W., "A Convergent Adaptive Algorithm for Poisson's Equation", *SIAM Journal on Numerical Analysis* 33(3), 1106–1124, 1996.
- Loseille, A., & Alauzet, F., "Continuous mesh framework part I: well-posed continuous interpolation error", *SIAM Journal on Numerical Analysis* 49(1), 38–60, 2011.
- Zhang, Z., Wang, Y., Jimack, P. K., & Wang, H., "MeshingNet: A New Mesh Generation Method Based on Deep Learning", International Conference on Computational Science (ICCS), Lecture Notes in Computer Science 12139, Springer, 2020.
- Chen, G., & Fidkowski, K. J., "Output-based error estimation and mesh adaptation using convolutional neural networks: application to a scalar advection-diffusion problem", AIAA SciTech 2020 Forum, 2020.
- Huang, K., Krügener, M., Brown, A., Menhorn, F., Bungartz, H.-J., & Hartmann, D., "Machine Learning-Based Optimal Mesh Generation in Computational Fluid Dynamics", arXiv:2102.12923, 2021.
- Yang, J., Dzanic, T., Petersen, B., Kudo, J., Mittal, K., Tomov, V., Camier, J.-S., Zhao, T., Zha, H., Kolev, T., Anderson, R., & Faissol, D., "Reinforcement Learning for Adaptive Mesh Refinement", International Conference on Artificial Intelligence and Statistics (AISTATS), 2023.
- Lorsung, C., & Barati Farimani, A., "MeshDQN: A deep reinforcement learning framework for improving meshes in computational fluid dynamics", *AIP Advances*, 2023, doi:10.1063/5.0138039.
- Pfaff, T., Fortunato, M., Sanchez-Gonzalez, A., & Battaglia, P. W., "Learning Mesh-Based Simulation with Graph Networks", International Conference on Learning Representations (ICLR), 2021.
