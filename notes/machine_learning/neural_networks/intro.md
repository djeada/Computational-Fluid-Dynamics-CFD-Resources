# Neural-Network Surrogates for Aerodynamics

A designer drags a control point, and the pressure on the car body changes while the mouse is still moving. Behind the picture is no solver. A neural network has seen some hundreds of simulated cars and guesses what the solver would say about this one.

Such a model is a *surrogate*, a cheap stand-in for an expensive computation. To build one we have to answer three questions. How do we describe a shape to a network, which accepts only lists of numbers? How do we measure whether its answers are good enough? And how many answers must it give before it has earned back what its training data have cost? This note takes them in turn. For classical surrogates with a few inputs, see [Surrogate Models](../../numerical/surrogates/intro.md). How networks are built and trained is explained in [Neural Networks](../fundamentals/neural_networks.md).

## Describing a Shape

A flow speed is a number. A car is not. Here is one airfoil, described in four ways.

![An airfoil as five parameters, as a distance field on a grid, as a cloud of points, and as a mesh](../../../scripts/plots/surrogate_input_representations/surrogate_input_representations.png)

*Parameters* (top left). Three numbers fix the shape of this NACA 2412 section: camber, position of the camber, thickness. Two more describe the flow. A small network, or [kriging](../../numerical/surrogates/kriging.md), can do the rest. This is the shortest description, and it needs the fewest simulations. Its limit is just as clear. The model knows NACA sections and nothing else. If someone adds a flap, there is no number for it.

*A grid* (top right). Each cell stores its distance to the surface, negative inside the body. Any shape can be written like this, and convolutional networks are made for such pictures. But look at the trailing edge. The orange contour, which is all the network can see, ends before the dashed line of the real airfoil does. Over the last $`9\%`$ of the chord the section is thinner than a cell, and it has vanished. Finer grids help, but in three dimensions each halving of the cell size costs a factor of eight. A car of 5 m on 128 cells has cells of 4 cm, thicker than most spoiler lips. The boundary layer is lost altogether.

*A cloud of points* (bottom left) keeps the exact surface and says nothing about which points are neighbours. The points have no order either, so the network must give the same answer when they are shuffled. PointNet (Qi et al., 2017) does this by applying the same small network to each point and taking the maximum over all points.

*A mesh* (bottom right) keeps the surface, the neighbours, and the fine resolution where it is needed. It is the natural description for data from a CFD solver, and [graph networks](graph_neural_networks.md) work on it. It is also the most expensive one.

There is no best choice. The rule is to take the shortest description that contains everything that matters for the flow. How to find short descriptions for families of shapes is the subject of [ML on CAD](../geometry/ml_on_cad.md).

## What Comes Out

The output may be a single coefficient or a whole field. For a coefficient, each simulation gives one training example. For a field, each cell gives one, and it is tempting to count them all. A hundred cars with a million surface cells each are still only a hundred cars.

Fields have an advantage all the same. A pressure map shows *where* the drag comes from, and a wrong one can often be recognized by eye. A wrong drag coefficient looks like any other number.

The usual network for fields on a grid is the *U-Net* (Ronneberger et al., 2015). It shrinks the picture step by step, so that distant points can influence each other, and then enlarges it again. At each size, the details from the way down are handed over to the way up. Thuerey et al. (2020) trained such networks on simulated flows around airfoils and report a mean error of less than $`3\%`$ in pressure and velocity on airfoils that were not in the training set. We have to ask what such a number means.

## Which Error?

### Cells Are Not Areas

**Example.** A profile through a boundary layer has 100 cells. Eighty of them lie in the layer, which takes up $`1\%`$ of the height. A model is wrong by $0.01$ in the layer and by $0.1$ outside. The mean over the cells gives the root-mean-square error

$$
\sqrt{0.8 \times 0.01^2 + 0.2 \times 0.1^2} = 0.046
$$

The mean over the height gives $\sqrt{0.01 \times 0.01^2 + 0.99 \times 0.1^2} = 0.100$. The error is twice as large, for the same model.

If the training minimizes the first measure, the network spends its effort where the cells are, and not where the flow is. Weights proportional to the cell volumes remove this accident of the mesh. Whether they are the right weights is another question. For friction the layer is what counts, and then one should say so in the loss.

### Fields Are Not Forces

**Example.** A blunt body has a front face and a rear face of the same area as the reference area. Its pressure drag is the difference of the mean pressure coefficients, $C_D = C_{p,\text{front}} - C_{p,\text{rear}}$. Model A predicts pressures that are too high by $0.02$ everywhere. Model B is too high by $0.02$ on the front and too low by $0.02$ on the rear.

Both have the same error in the field, $0.02$ at every point. Model A gets the drag exactly right. Model B is wrong by $0.04$, which is 400 drag counts, and useless.

So the error of a field says little about the error of a force. What matters is whether the error is correlated with the direction of the surface. Forces have to be checked separately, and it often helps to include them in the loss.

### Compared with What?

A designer who compares two mirrors wants to see a difference of a few counts. A model with an error of $`3\%`$ on a drag of $0.300$ is off by 90 counts. It cannot see mirrors, however fast it is. This does not make it worthless. Often the errors for two similar shapes are similar, too, and cancel in the difference. But that must be tested on pairs of similar shapes, and it is rarely reported.

There is a floor below all this. The network learns what the solver says, not what the air does. If the training data place the separation 5 cm too far back, so will the network.

## Keeping the Solver

Between "only solver" and "only network" there is a wide middle ground, and it is often the better place to be.

*Learn the difference.* Suppose a panel method gives a lift coefficient of $0.44$ and $0.88$ at $4^\circ$ and $8^\circ$, and an expensive simulation gives $0.42$ and $0.80$. The corrections are $-0.02$ and $-0.08$. A model of the correction can be wrong by $`25\%`$ and still leave an error of only $0.02$ at $8^\circ$, where a model of the lift itself would be wrong by $0.2$. The cheap method has already done most of the work. The classical version of this idea is [hierarchical kriging](../../numerical/surrogates/hierarchical_kriging.md).

*Learn a part.* The network replaces the turbulence model and the solver does the rest ([ML Turbulence Closures](../flow/ml_turbulence_closures.md)). Mass and momentum are then conserved by the scheme, whatever the network says.

*Correct a coarse solution.* A solver $S$ on a coarse mesh takes a time step, and a network adds what the coarse mesh has missed:

$$
\mathbf{u}^{n+1} = S(\mathbf{u}^n) + c_{\boldsymbol\theta}\big(S(\mathbf{u}^n)\big)
$$

Here $c_{\boldsymbol\theta}$ is the network. There is a trap in this formula. If the network is trained on single steps, it sees only perfect states as input. In use it sees its own results, which are slightly wrong, and has never learned what to do with those. Um et al. (2020) therefore train through many steps of the solver at once, so that the network meets the consequences of its own errors, and report stable runs over several hundred steps.

*Start from the guess.* The simplest combination needs no trust at all. The predicted field is used as the initial condition of the solver. A good guess saves iterations and a bad one costs some. The converged answer is the same.

## Does It Pay?

Let one simulation cost $c$. We need $N$ of them for training and $N_t$ for testing, the training costs $T$, and at the end the best $N_c$ designs are confirmed with the solver. An evaluation of the network is practically free. Answering $Q$ questions by simulation costs $Qc$. The surrogate costs the same amount, however many questions there are:

$$
Q^\star = N + N_t + N_c + \frac{T}{c}
$$

For fewer than $Q^\star$ questions the solver is the cheaper choice.

![Cost of simulating every design and cost of a surrogate, against the number of designs](../../../scripts/plots/ml_learning_paradigms/surrogate_break_even.png)

**Example.** A run takes 500 core-hours. With 200 runs for training, 20 for testing and 100 core-hours of training, the horizontal line in the figure lies at $`110\,100`$ core-hours. It meets the blue line at 220 designs. For ten thousand designs, the surrogate is 45 times cheaper. Both axes are logarithmic, so the distance between the lines on the left is as real as that on the right: for ten designs the surrogate is 22 times more *expensive*.

The training itself hardly matters here. What counts is the number of runs, and this is where good [sampling](../../numerical/surrogates/one_stage_sampling.md) saves money.

There is a competitor that is easily forgotten. If the goal is a single improved design, an optimizer with adjoint gradients may need 40 steps, each costing one flow solution and one adjoint solution of about the same price. That is 80 runs, less than the training data, and the number hardly depends on how many design variables there are. A surrogate makes sense when the questions are many and different: when several teams use it, when the whole design space is to be explored, when uncertain inputs require thousands of samples, or when the answer must come while the mouse is moving.

## When It Goes Wrong

A network answers every question in the same time and with the same confidence. Three situations are typical.

The shape is of a new kind. A model trained on sedans is asked about a pickup. The input has the right format, and the output is a drag coefficient like any other. How to notice this is discussed in [Training and Validation](../fundamentals/training_and_validation.md).

The flow changes its character. Between two training shapes, the separation line jumps from one edge to another. The network connects them smoothly and predicts a flow that exists on neither side.

An optimizer has been let loose on it. It searches for low drag, and it finds the designs where the model is wrong in the favourable direction. The remedy is to run the solver for the proposed design, add the result to the data, and repeat ([Adaptive Sampling](../../numerical/surrogates/adaptive_sampling.md)).

## Related Scripts

- [Surrogate Input Representations](../../../scripts/plots/surrogate_input_representations/): the four descriptions of an airfoil.
- [Learning Paradigms on Flow Data](../../../scripts/plots/ml_learning_paradigms/): the break-even cost.
- [MLP Regression](../../../scripts/algorithms/mlp_regression/): a network against kriging and a quadratic for three inputs.
- [Drag Coefficient Prediction](../../../scripts/plots/drag_coefficient_prediction/): parity and error plots of two synthetic surrogates.

## Exercises

**Exercise 1.** A network maps 8 geometry parameters through layers of 128, 128 and 64 neurons to drag and lift. How many parameters does it have? There are 120 simulated designs. What would you try first?

<details>
<summary>Answer</summary>

The layers have $9 \times 128 = 1152$, $`129 \times 128 = 16\,512`$, $129 \times 64 = 8256$ and $65 \times 2 = 130$ parameters, in total $`26\,050`$. The data contain 240 numbers.

Kriging or a quadratic, and a much smaller network. A quadratic in 8 variables has 45 coefficients for each output, which is already a lot for 120 points.

</details>

**Exercise 2.** One run takes 8 hours on 64 cores. A surrogate needs 120 runs for training, 20 for testing and 10 for confirming the final designs, and the training costs 5000 core-hours. Find $Q^\star$. An optimization needs 2000 evaluations. How much cheaper is the surrogate? What if a gradient-based optimization needs 40 steps at two runs each?

<details>
<summary>Answer</summary>

One run costs 512 core-hours, and $Q^\star = 150 + 5000/512 = 160$.

The surrogate route costs $`160 \times 512 = 81\,800`$ core-hours instead of $`1\,024\,000`$, which is 12.5 times less.

The gradient method needs 80 runs, half of $Q^\star$. For this single task it wins.

</details>

**Exercise 3.** A network of $3 \times 3$ convolutions works on a grid of $128 \times 128$ cells. After one layer a cell depends on a $3 \times 3$ patch, and each further layer adds one cell on each side. How many layers are needed until a cell can feel the whole width of 128 cells? Why does it help to shrink the picture in between?

<details>
<summary>Answer</summary>

After $L$ layers the patch is $2L + 1$ cells wide, so $L = 64$ layers are needed.

If the picture is halved, one cell of the small picture covers two of the original, and each layer adds twice the distance. After four halvings a layer reaches 16 cells further on each side. In a U-Net with two convolutions per level, the patch grows to 5, 14, 32, 68 and 140 cells at the end of the first five levels. Ten layers do what would otherwise take 64. Pressure needs this, since it depends on the whole flow.

</details>

**Exercise 4.** The drag of a family of cars varies between $0.26$ and $0.34$. A model that ignores its input and always answers $0.30$ has which largest relative error? What does this say about a report that quotes "less than $`5\%`$ mean error"?

<details>
<summary>Answer</summary>

The largest error is $`0.04/0.26 = 15\%`$. If the drag is spread evenly over the interval, the mean error is $0.02$, or about $`7\%`$.

A model with $`5\%`$ mean error is thus only slightly better than one that has learned nothing. The error should be compared with the spread of the data, or with this trivial model.

</details>

**Exercise 5.** In the blunt-body example, a third model has a random error with standard deviation $0.02$ in each of 100 equal panels on the front and 100 on the rear, all independent. What is the standard deviation of its error in drag? Why are real networks worse?

<details>
<summary>Answer</summary>

The mean over 100 panels has the standard deviation $0.02/\sqrt{100} = 0.002$. The difference of two such means has $0.002\sqrt{2} = 0.0028$, or 28 counts.

The errors of a real network are not independent from panel to panel. If the pressure behind an edge is too low, it is too low in the whole region, and nothing averages out. Models A and B are the extreme cases.

</details>

## References

- Guo, X., Li, W., & Iorio, F., "Convolutional Neural Networks for Steady Flow Approximation", *Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining*, pp. 481–490, 2016.
- Thuerey, N., Weißenow, K., Prantl, L., & Hu, X., "Deep Learning Methods for Reynolds-Averaged Navier–Stokes Simulations of Airfoil Flows", *AIAA Journal* 58(1), pp. 25–36, 2020.
- Ronneberger, O., Fischer, P., & Brox, T., "U-Net: Convolutional Networks for Biomedical Image Segmentation", *Medical Image Computing and Computer-Assisted Intervention (MICCAI)*, Lecture Notes in Computer Science 9351, pp. 234–241, Springer, 2015.
- Qi, C. R., Su, H., Mo, K., & Guibas, L. J., "PointNet: Deep Learning on Point Sets for 3D Classification and Segmentation", *IEEE Conference on Computer Vision and Pattern Recognition (CVPR)*, pp. 652–660, 2017.
- Raissi, M., Perdikaris, P., & Karniadakis, G. E., "Physics-informed neural networks: A deep learning framework for solving forward and inverse problems involving nonlinear partial differential equations", *Journal of Computational Physics* 378, pp. 686–707, 2019.
- Um, K., Brand, R., Fei, Y. R., Holl, P., & Thuerey, N., "Solver-in-the-Loop: Learning from Differentiable Physics to Interact with Iterative PDE-Solvers", *Advances in Neural Information Processing Systems* 33, 2020.
- Kochkov, D., Smith, J. A., Alieva, A., Wang, Q., Brenner, M. P., & Hoyer, S., "Machine learning–accelerated computational fluid dynamics", *Proceedings of the National Academy of Sciences* 118(21), e2101784118, 2021.
- Duraisamy, K., Iaccarino, G., & Xiao, H., "Turbulence Modeling in the Age of Data", *Annual Review of Fluid Mechanics* 51, pp. 357–377, 2019.
- Brunton, S. L., Noack, B. R., & Koumoutsakos, P., "Machine Learning for Fluid Mechanics", *Annual Review of Fluid Mechanics* 52, pp. 477–508, 2020.
- Goodfellow, I., Bengio, Y., & Courville, A., *Deep Learning*, MIT Press, 2016.
