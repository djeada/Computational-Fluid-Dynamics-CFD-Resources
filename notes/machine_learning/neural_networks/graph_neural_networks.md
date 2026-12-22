# Graph Neural Networks for CFD

A mesh around a car has a million cells, tiny ones at the wall and large ones far away. A network made for pictures cannot read it, because a picture has rows and columns and a mesh has not. We could interpolate everything onto a regular grid, and lose exactly the fine cells near the wall that made the mesh expensive.

A *graph neural network* (GNN) works on the mesh as it is. It knows only two things: which nodes there are, and which of them are neighbours. In each layer every node listens to its neighbours and updates its own state. Anyone who has written a finite-volume code will find this familiar. A cell, too, looks at its neighbours, adds up the fluxes through its faces, and updates itself. We start with this similarity, because it explains both what these networks can do and what they cannot.

## Messages on Four Nodes

Take four nodes in a row, $a - b - c - d$, with the values $h = (8, 0, 0, 0)$. Along each edge a *message* is sent, proportional to the difference of the values at its ends:

```math
m_{uv} = w\,(h_u - h_v),
\qquad h_v \leftarrow h_v + \sum_{u}m_{uv}
```

The sum runs over the neighbours $u$ of $v$. The number $w$ is the same for all edges.

**Example, forward.** Let $w = \frac{1}{4}$. In the first layer only the edge $ab$ has a difference. The message to $b$ is $2$ and the one to $a$ is $-2$, so $h = (6, 2, 0, 0)$. In the second layer $b$ receives $1$ from $a$ and $-\frac{1}{2}$ from $c$, and we get $h = (5, 2.5, 0.5, 0)$.

This is heat conduction in a rod. Note two things. The sum is still 8, because each message is added at one end and subtracted at the other. And node $d$ knows nothing yet. News travels one edge per layer.

**Example, learning.** Suppose that the true state after one step is $(5, 3, 0, 0)$. What should $w$ be? The network predicts $(8 - 8w, 8w, 0, 0)$. The loss is half the sum of squared errors, and its derivative is

```math
\frac{\mathrm{d}\ell}{\mathrm{d}w} = -8\,(8 - 8w - 5) + 8\,(8w - 3) = 128w - 48
```

At $w = \frac{1}{4}$ this is $-16$, so $w$ must grow. With a learning rate of $0.005$ the next value is $0.33$, and the derivative vanishes at $w = 0.375$.

Both nodes contribute to the derivative of the *same* number. This sharing is the reason why the network can be used on any mesh. It learns what happens on an edge, not what happens at node 4711.

## From Rod to Mesh

A real network replaces each piece by something more general. A node $v$ carries a list of numbers $`\mathbf{h}_v`$, typically a hundred or so, instead of one. An edge has a state $`\mathbf{e}_{uv}`$ of its own. The message and the update are small neural networks, $\phi^E$ and $\phi^V$:

$$
\mathbf{e}_{uv} \leftarrow \mathbf{e}_{uv} +
\phi^E(\mathbf{e}_{uv}, \mathbf{h}_u, \mathbf{h}_v),
\qquad \mathbf{h}_v \leftarrow \mathbf{h}_v +
\phi^V\Big(\mathbf{h}_v, \sum_u\mathbf{e}_{uv}\Big)
$$

Before the first layer, an *encoder* translates the physical data into these lists. For a node they are its type (fluid, wall, inlet), the boundary values, and in unsteady problems the present velocity and pressure. For an edge they are the vector from one end to the other and its length. After the last layer, a *decoder* turns $\mathbf{h}_v$ into the wanted quantity. This arrangement is used by Sanchez-Gonzalez et al. (2020) for particles and by Pfaff et al. (2021) for meshes, where it is called MeshGraphNets.

Some properties come for free. Renumbering the nodes changes nothing, because a sum does not depend on the order. Moving the whole mesh changes nothing, because only differences of positions are used. Rotation is not free, since the edge vectors rotate with the mesh. One can train on rotated copies, or describe the vectors relative to the flow direction.

The nodes may be the vertices of the mesh or its cells. If the data come from a cell-centred solver, cells are the natural choice. The edges are then the faces, and their area and normal belong into the edge data.

## A Layer Is a Scheme

The four-node example is no coincidence. A finite-volume scheme for the diffusion of $h$ with the diffusivity $\kappa$ reads

```math
h_v \leftarrow h_v + \frac{\kappa\,\Delta t}{A_v}\sum_uw_{uv}(h_u - h_v)
```

where $A_v$ is the area that belongs to node $v$ and $w_{uv}$ depends on the shapes of the two triangles at the edge. This is a message-passing layer with fixed weights.

![A blob of heat spreading on a mesh around a cylinder by message passing, and its variance against time](../../../scripts/plots/gnn_message_passing/gnn_message_passing_diffusion.png)

The figure applies 438 such layers on an unstructured mesh with 1326 nodes. In the open plane the variance of the blob would grow as $\sigma_0^2 + 2\kappa t$, and it does (last panel). It falls behind when the heat reaches the cylinder, which is insulated. The total amount changes by $2 \times 10^{-16}$, which is rounding error.

So a graph network *can* represent a solver. Whether it learns one is a different question.

## What Leaves Must Arrive

In a finite-volume scheme each face has one flux. It is subtracted on one side and added on the other, and the total is conserved whatever the flux is. In the general layer above, the message from $u$ to $v$ and the one from $v$ to $u$ are computed separately. Nothing makes them opposite.

In the four-node example, let the message to $b$ be $`10\%`$ too large and the one to $a$ exact. After one step the state is $(6, 2.2, 0, 0)$, and heat has been created from nothing.

![Total amount and error of the field for two kinds of message errors](../../../scripts/plots/gnn_message_passing/gnn_conservation.png)

To imitate a network after training, the figure puts random errors of $`5\%`$ on the weights of the exact scheme. If the two directions of an edge have different errors (red), the total drifts by $`1.3\%`$ and is still rising at the end. If they share the error (blue), the total stays exactly constant. Look at the right panel, too. The individual messages are equally wrong in both cases, but the error of the field at the end is $`2.0\%`$ in the first case and $`0.75\%`$ in the second.

The remedy costs nothing. Compute one message per edge and use it with opposite signs at the two ends. For a network $\mathbf{g}$ that is not symmetric, the combination $\mathbf{g}(\mathbf{h}_u, \mathbf{h}_v) - \mathbf{g}(\mathbf{h}_v, \mathbf{h}_u)$ has this property.

## One Edge per Layer

Node $d$ in the first example had to wait for three layers. On a real mesh this becomes the main difficulty.

![Nodes reached from one point in the wake after 2 and 8 layers, and the share of the mesh reached against the number of layers](../../../scripts/plots/gnn_message_passing/gnn_message_passing.png)

The star is a node just behind the cylinder. After 2 layers it has heard from the blue nodes on the left, after 8 layers from those in the middle. These are 148 of 1326 nodes, and none is farther away than $0.85$ diameters. The mesh is finest near the body, so the hops are shortest where most happens. It takes 35 layers to reach the whole mesh. And this is a small mesh in two dimensions.

Is this a problem? It depends on the physics. In a compressible flow, signals travel with a finite speed $a$. In one step $\Delta t$ they cover the distance $a\Delta t$, and the network needs at least $a\Delta t/\Delta x$ layers. This is the Courant condition, and an explicit scheme has the same limit.

In an incompressible flow the pressure obeys a Poisson equation, and each point depends on every other *at once*.

![Pressure field of a point source around a cylinder, and the error of several methods against the number of layers](../../../scripts/plots/gnn_message_passing/gnn_pressure_reach.png)

Here a single source behind the cylinder creates a pressure that is felt everywhere (left). How well can a network with $k$ layers do, if it is given the source and asked for the pressure? A node that is more than $k$ hops away from the source does not know that there is one. The best it can say is zero. This gives the red curve on the right, a limit that no training can beat. With 8 layers the error is at least $`56\%`$, with 15 layers $`29\%`$, and only from 28 layers on does the limit lie below $`10\%`$.

It is a limit, not a promise. The other two curves show what classical methods achieve that also ask the neighbours once per step. Jacobi iteration (violet) has reached an error of $`90\%`$ after 30 steps. Conjugate gradients (blue), which in addition form two sums over all nodes in each step, reach $`25\%`$. A network would have to be better than both to come near the red line.

Solvers overcame this long ago with multigrid, and networks do the same. The graph is coarsened several times, messages are passed on each level, and the results are combined. A hop on a level whose edges are eight times longer covers eight times the distance. The graph U-Net (Gao and Ji, 2019) is of this type.

Simply stacking more layers has another drawback. Each layer mixes a node with its neighbours, and after many of them all nodes look alike. This is called *over-smoothing*. For the diffusion layer it is plain physics: the final state of heat conduction is a constant.

## Step after Step

For unsteady flow the network predicts the change over one time step and is then applied to its own result, hundreds of times. A small error in each step does not stay small. If each step adds at most $\varepsilon$ and multiplies existing errors by at most $\rho$, then after $n$ steps

```math
\text{error} \le \varepsilon\,(1 + \rho + \rho^2 + \cdots + \rho^{n-1}) = \varepsilon\,
\frac{\rho^n - 1}{\rho - 1}
```

**Example.** Let $\varepsilon = 0.01$ and $n = 100$. For $\rho = 0.98$ the bound is $0.43$. For $\rho = 1$ it is $1$. For $\rho = 1.02$ it is $3.1$. A network with an excellent error of one percent per step can be useless after a hundred, and two percent of amplification make the difference.

A classical scheme has the same formula, with two advantages. Its $\rho$ can be analysed beforehand, and its $\varepsilon$ falls when the time step is reduced.

The network also meets a second difficulty. It has been trained on exact states and now receives its own, slightly wrong ones, which look like nothing in the training data. Two remedies are in use. One adds random noise to the training inputs while the target stays clean, so that the network learns to correct small deviations (Sanchez-Gonzalez et al., 2020; Pfaff et al., 2021). The other trains through several steps at once ([Keeping the Solver](intro.md#keeping-the-solver)). When judging such a model, look at long runs: the shedding frequency, the mean flow, the total mass. The one-step error says very little.

## What It Costs

The number of parameters does not depend on the mesh, but the memory does. To compute gradients, the states of all layers have to be stored. A tetrahedral mesh with a million nodes has about 14 million directed edges. With 128 numbers per node and edge, 15 layers and 4 bytes per number, this makes

$$
15 \times (1 + 14) \times 10^6 \times 128 \times 4\ \text{bytes} = 115\ \text{GB}
$$

Industrial meshes have a hundred times as many nodes. In practice the network is therefore trained on parts of the mesh, on a coarser one, or only on the surface. This brings back a question that we had hoped to avoid: does what was learned on a coarse mesh hold on a fine one?

It does not hold by itself. In the diffusion scheme the weights contain the geometry of the edge, and refining the mesh changes them in the right way. A trained network has seen only certain edge lengths. Shorter ones are inputs outside its training range.

When is a graph network the right tool, then? It fits data on unstructured meshes that differ from case to case, and quantities that are decided locally or on the surface. If all cases share one mesh, POD with kriging of the coefficients is simpler and should be tried first ([POD](../../numerical/pod/pod_intro.md)). If the pressure of an incompressible flow is wanted, something must carry information across the domain, be it coarse levels or a real Poisson solver.

## Related Scripts

- [GNN Message Passing on a Cylinder Mesh](../../../scripts/plots/gnn_message_passing/): the reach of the layers, diffusion as message passing, conservation, and the pressure experiment.
- [Surrogate Input Representations](../../../scripts/plots/surrogate_input_representations/): an airfoil as a mesh graph and in three other forms.

## Exercises

**Exercise 1.** Carry out a third layer in the four-node example. What is the state after very many layers? How large may $w$ be before the values begin to oscillate?

<details>
<summary>Answer</summary>

From $(5, 2.5, 0.5, 0)$ the messages are $0.625$ along $ab$, $0.5$ along $bc$ and $0.125$ along $cd$. The new state is $(4.375, 2.625, 0.875, 0.125)$, with the sum 8.

In the end all nodes have the mean, $2$. An inner node becomes $(1 - 2w)h_v + w(h_u + h_{u'})$. For $w > \frac{1}{2}$ its own value enters with a negative sign, and the values may overshoot. This is the stability limit of the explicit scheme.

</details>

**Exercise 2.** The lists at the nodes have 64 numbers and an edge has 3. Let $\phi^E$ be a single linear layer with bias from $`(\mathbf{h}_v, \mathbf{h}_u, \mathbf{e}_{uv})`$ to 64 numbers, and $\phi^V$ one from $\mathbf{h}_v$ and the sum of messages to 64 numbers. How many parameters do 10 layers have? How many on a mesh with twice as many nodes?

<details>
<summary>Answer</summary>

$\phi^E$ has $(131 + 1) \times 64 = 8448$ parameters and $\phi^V$ has $(128 + 1) \times 64 = 8256$. Ten layers have $`167\,040`$, on any mesh.

</details>

**Exercise 3.** Near a car the edges are 5 mm long. How many layers does it take to carry information 2 m down the wake? On a coarse level the edges are 1.28 m long. How many hops are needed there, and how many levels, if each one makes the edges four times longer?

<details>
<summary>Answer</summary>

Without coarse levels it takes 400 layers. Since $1.28/0.005 = 256 = 4^4$, four coarsenings are needed, and on the last level two hops span the distance.

</details>

**Exercise 4.** A node receives the messages 1, 4 and 2. Form the sum, the mean and the maximum. The mesh is refined, and each message now arrives twice. Which results change? What does the finite-volume scheme do about this?

<details>
<summary>Answer</summary>

The sum goes from 7 to 14. The mean, $2.33$, and the maximum, 4, stay the same. A network that uses sums reacts to the refinement as if the flow had changed.

The finite-volume scheme uses a sum as well, but each flux is multiplied by the area of its face. If the faces are halved, the sum stays the same. So the sum is right if the weights know the geometry, and wrong if they do not.

</details>

**Exercise 5.** In the pressure experiment, suppose that a network is trained and tested on sources at the same place. Can it beat the red limit? Would you trust it?

<details>
<summary>Answer</summary>

Yes. If the source is always at the same place, distant nodes need no message. They can learn the answer by heart, from their node type or from the shape of the mesh around them.

The network has then learned one solution and not how pressure works. With the source elsewhere, or on another mesh, it fails. The test would show this only if it contained such cases.

</details>

## References

- Battaglia, P. W., Hamrick, J. B., Bapst, V., et al., "Relational inductive biases, deep learning, and graph networks", arXiv:1806.01261, 2018.
- Gilmer, J., Schoenholz, S. S., Riley, P. F., Vinyals, O., & Dahl, G. E., "Neural Message Passing for Quantum Chemistry", *Proceedings of the 34th International Conference on Machine Learning (ICML)*, PMLR 70, pp. 1263–1272, 2017.
- Kipf, T. N., & Welling, M., "Semi-Supervised Classification with Graph Convolutional Networks", *International Conference on Learning Representations (ICLR)*, 2017.
- Hamilton, W. L., Ying, R., & Leskovec, J., "Inductive Representation Learning on Large Graphs", *Advances in Neural Information Processing Systems* 30, 2017.
- Sanchez-Gonzalez, A., Godwin, J., Pfaff, T., Ying, R., Leskovec, J., & Battaglia, P. W., "Learning to Simulate Complex Physics with Graph Networks", *Proceedings of the 37th International Conference on Machine Learning (ICML)*, PMLR 119, pp. 8459–8468, 2020.
- Pfaff, T., Fortunato, M., Sanchez-Gonzalez, A., & Battaglia, P. W., "Learning Mesh-Based Simulation with Graph Networks", *International Conference on Learning Representations (ICLR)*, 2021.
- Gao, H., & Ji, S., "Graph U-Nets", *Proceedings of the 36th International Conference on Machine Learning (ICML)*, PMLR 97, pp. 2083–2092, 2019.
- Fey, M., & Lenssen, J. E., "Fast Graph Representation Learning with PyTorch Geometric", ICLR Workshop on Representation Learning on Graphs and Manifolds, 2019.
- Wang, M., Zheng, D., Ye, Z., et al., "Deep Graph Library: A Graph-Centric, Highly-Performant Package for Graph Neural Networks", arXiv:1909.01315, 2019.
- Versteeg, H. K., & Malalasekera, W., *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*, 2nd edition, Pearson Education, 2007.
