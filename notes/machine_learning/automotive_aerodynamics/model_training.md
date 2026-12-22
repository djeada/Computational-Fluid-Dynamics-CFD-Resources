# Training and Evaluating Surrogates Across Vehicle Designs

Two models predict the drag of 60 cars. One has $R^2 = 0.9998$, the other $0.9979$. In the usual plot of prediction against truth both lie on the diagonal, and nobody would lose sleep over the difference. Yet the second one makes good cars look worse than they are and bad cars better, and it cannot be used to choose between two mirrors.

This note is about the step from "the training has converged" to "the model may be used". Losses, optimizers, splits and cross-validation in general are covered in [Training and Validation](../fundamentals/training_and_validation.md). Here the question is what is special about cars: small differences, few and expensive samples, large surfaces, and new shapes that are not like the old ones.

## Looking at Errors in the Right Units

![Parity plot and error plot of two synthetic drag models](../../../scripts/plots/drag_coefficient_prediction/drag_coefficient_prediction.png)

These are the two models. The data are synthetic: the drag coefficients spread evenly from $0.26$ to $0.34$. Both models have the same random error. Model B also has an offset and a slope of $0.96$. (One count is $0.0001$ in this figure, as in aeronautics. In the rest of the note it is $0.001$.)

On the left nothing is to be seen. The range of the axis is 80 automotive counts, and errors of one or two are thinner than the symbols. $R^2$ has the same weakness, since it compares the error with the spread of the test cars:

$$
R^2 = 1 - \frac{\mathrm{RMSE}^2}{\mathrm{var}(C_d)}
$$

A set of very different cars makes every model look good. On the right the errors themselves are drawn. Model A scatters about zero, with an RMSE of $0.0003$. Model B follows a line: up to $0.0023$ too high for the best cars and $0.0017$ too low for the worst.

A slope below one is the typical fault of a model with too little data or too much regularization. In doubt it predicts the average. This flattens all differences, and differences are what we want. So always plot the *error* against the true value, and fit a line to it.

## Getting the Order Right

Often nobody asks for the drag, only for the better of two cars. Let their true difference be $\Delta$, and let the model err by independent random amounts with standard deviation $\sigma$. The error of the difference has the standard deviation $`\sqrt2\,\sigma`$, so the wrong car wins with the probability

```math
P = \Phi\left(-\frac{\Delta}{\sqrt2\,\sigma}\right)
```

where $\Phi$ is the normal distribution function.

**Example.** For $\sigma = 3$ counts and $\Delta = 5$ the argument is $-1.18$, and $`P = 12\%`$. For $\Delta = 2$ it is 32%, not much better than a coin.

In practice it is often less bad, because the errors for two similar cars are not independent. A model that is 4 counts too high for one is probably too high for its sister. If the correlation is $\rho$, the $`\sqrt2\,\sigma`$ becomes $\sigma\sqrt{2(1 - \rho)}$. With $\rho = 0.8$ the 12% become $`0.4\%`$. So test directly: take pairs of similar cars from the test set and count how often the order is right. This one number says more to a designer than all the others.

## Start Simple

The first model should be one that can be fitted in a minute.

1. *The average* of the training cars. Its error is the standard deviation of the drag, and everything else is measured against it.
2. *A linear fit* in the design parameters. For small changes around one car it is often surprisingly good.
3. *Kriging* in the design parameters. With up to about a thousand cars and twenty parameters it is hard to beat, and it brings its own error bar.
4. *A network* that sees the surface itself.

Each step must justify itself on the same test set. A graph network with a million weights that beats the linear fit by a tenth of a count has not earned its keep.

The step from 3 to 4 has a different reason. Parameters exist only within one family of shapes. The thirteen sliders of a sedan do not describe an SUV. If the model is to accept any car, its input must be the shape, as points, a distance field or a mesh.

![One airfoil as five parameters, a distance field, a point cloud and a mesh graph](../../../scripts/plots/surrogate_input_representations/surrogate_input_representations.png)

The figure shows these forms for an airfoil, where they are easier to see. Five parameters are compact but can only describe airfoils of one family. The grid of distances takes any shape but loses the thin trailing edge between its points. The cloud of points keeps the edge but does not know which points are neighbours. The graph knows it, and is the largest. [Graph networks](../neural_networks/graph_neural_networks.md) and [neural operators](../neural_networks/neural_operators.md) have their own notes.

A network on shapes sees no more cars than the kriging model does. It has 500 examples of an input with thousands of values. That it works at all rests on what is built in: that the numbering of points does not matter, that nearby points belong together, and that a car shifted sideways has the same drag. What is not built in must be learned from the few examples or be added by copies. Mirrored cars are such copies. They are not new cars, and they must stay on the same side of the split.

### Learning Only the Difference

If a cheap estimate exists, let the network learn only the correction. The estimate can be the baseline car, a coarse simulation or the linear fit. If the drag varies by 25 counts among the cars and a linear fit leaves 6, a network that explains 80% of the *variance* of the rest has an error of $6\sqrt{0.2} = 2.7$ counts. To reach the same without help it would have to explain $`1 - (2.7/25)^2 = 98.8\%`$ of the variance.

## Learning a Field

For a surface pressure the loss is a sum over faces, and it needs weights. Meshes crowd at edges. With a plain average the network works for the edges ([the example](datasets.md#data-decimation) shows by how much). Weighted by area,

```math
\mathcal{L}_p = \frac{\sum_iA_i\left(\hat C_{p,i} - C_{p,i}\right)^2}{\sum_iA_i}
```

it works for the car. But small errors of one sign can still [add up to a wrong drag](output_data.md#errors-that-cancel-and-errors-that-do-not). So add the integral:

```math
\mathcal{L} = \mathcal{L}_p + \lambda\left(\hat C_d - C_d\right)^2
```

How large should $\lambda$ be? Compare sizes. If the field has typical errors of $0.03$, then $\mathcal{L}_p \approx 9 \times 10^{-4}$. A drag error of 3 counts has the square $9 \times 10^{-6}$. With $\lambda = 100$ both terms pull equally. With $\lambda = 1$ the second one is decoration.

Give the results in several numbers: the relative error of the field, the error of the integrated drag with its mean, and a picture of the *worst* car of the test set, not of the best.

## New Cars

The hardest question comes last. How good is the model on a car that is not a variant of the known ones?

[Datasets](datasets.md#splitting-by-geometry-family) shows a case in which the error rises from $1.7$ to $26.8$ counts from one family of designs to the other. No loss function would have prevented it. The model had simply never been there. Three things can be done.

*Measure it.* Leave out one whole base car at a time, train on the rest, and test on it. With five base cars this gives five numbers, and their scatter is informative too. If they are 3, 4, 3, 5 and 19, find out what is special about the fifth.

*Notice it in use.* Before trusting a prediction, ask how far the new car is from the training cars. For parameters, use the uncertainty of the kriging model. For shapes, train several networks from different starting weights and look at their disagreement. Agreement is no proof, because networks trained on the same data can share the same mistake. But disagreement is a clear warning.

*Learn quickly.* A model trained on five old cars can be adapted to a new one with a few runs. Keep most of the network and refit the last layer, or put a small kriging model on top that learns the difference. A sensible test compares this with the obvious alternative: a kriging model trained *only* on the few runs of the new car. If transfer does not win, nothing was transferred.

Published results show the size of the problem. For the same kinds of network, $R^2$ is about $0.9$ on DrivAerNet, with one body type, and about $0.6$ on DrivAerNet++, with several ([overview](ml_process.md#what-models-achieve)). Part of this comes from the harder task and part from the measure itself, which depends on the spread of the test cars. This is another reason to ask for counts.

## Before It Is Handed Over

A model for others needs a page of text. It says for which cars it was made and with which ranges, the solver whose results it reproduces, the test errors in counts, both within known families and on a car left out, the noise of the labels, the comparison with the simple models, and a list of what it cannot do.

Then use it as it will be used. Take ten designs that a designer would try next week, predict, simulate, compare. It is the only test that nobody can tune for.

## Related Scripts

- [Drag Coefficient Prediction](../../../scripts/plots/drag_coefficient_prediction/): compares models A and B.
- [Cross-Design Generalization](../../../scripts/plots/cross_design_generalization/): trains on one family of designs and tests on another.
- [Surrogate Input Representations](../../../scripts/plots/surrogate_input_representations/): draws the four forms of input.
- [Dataset Split Leakage](../../../scripts/algorithms/dataset_split_leakage/): shows how the split changes the measured error.

## Exercises

1. A model has $\sigma = 4$ counts, and the errors of similar cars are correlated with $\rho = 0.75$. Two cars differ by 5 counts. With which probability is their order wrong? And for two unrelated cars?

   <details><summary>Answer</summary>

   Similar cars: $4\sqrt{0.5} = 2.83$, argument $-1.77$, $`P = 3.9\%`$. Unrelated cars: $4\sqrt2 = 5.66$, argument $-0.88$, $`P = 19\%`$.

   </details>

2. The errors of a model follow the line $`\hat C_d - C_d = -0.15\,(C_d - 0.30)`$. Two cars have a true difference of 12 counts. Which difference does the model give? Does the slope alone change the order? How would you correct the model?

   <details><summary>Answer</summary>

   $0.85 \cdot 12 = 10.2$ counts. The order stays, since the slope $0.85$ is positive. But the random error now counts for more, relative to the smaller difference. The correction $C_d = 0.30 + (\hat C_d - 0.30)/0.85$ must be fitted on validation cars, not on the test set. It also enlarges the random error by $1/0.85$.

   </details>

3. The training cars have a drag of $0.300 \pm 0.020$ (one standard deviation). Three models have test RMSEs of 21, 7 and 6 counts: the average, a linear fit and a graph network. The labels have a random error of 5 counts. Compare the true errors of the last two.

   <details><summary>Answer</summary>

   $\sqrt{49 - 25} = 4.9$ and $\sqrt{36 - 25} = 3.3$ counts. The network reduces the true error by a third, although the measured one falls only by a seventh. Better labels in the *test set*, say five repetitions for 20 cars, would make this visible.

   </details>

4. A field loss is $\mathcal{L}_p = 4 \times 10^{-4}$, and the integrated drag is off by 6 counts, always too high. Which $\lambda$ gives both terms the same weight? Why might the drag error vanish quickly in training and still be large in testing?

   <details><summary>Answer</summary>

   $\lambda = 4 \times 10^{-4}/3.6 \times 10^{-5} = 11$. The drag is one number per car. A network can meet a few hundred such numbers by tiny shifts of the whole field, learned by heart for each car. Watch the integrated drag on validation cars.

   </details>

## References

- M. M. Bronstein, J. Bruna, T. Cohen and P. Veličković, "Geometric deep learning: Grids, groups, graphs, geodesics, and gauges", arXiv:2104.13478, 2021.
- M. Elrefaie, F. Morar, A. Dai and F. Ahmed, "DrivAerNet++: A large-scale multimodal car dataset with computational fluid dynamics simulations and deep learning benchmarks", *NeurIPS 2024, Datasets and Benchmarks Track*, arXiv:2406.09624, 2024.
- T. Hastie, R. Tibshirani and J. Friedman, *The Elements of Statistical Learning*, 2nd ed., Springer, 2009.
- S. J. Pan and Q. Yang, "A survey on transfer learning", *IEEE Transactions on Knowledge and Data Engineering* 22(10), 1345–1359, 2010.
- T. Pfaff, M. Fortunato, A. Sanchez-Gonzalez and P. W. Battaglia, "Learning mesh-based simulation with graph networks", *International Conference on Learning Representations*, 2021.
- J. Quiñonero-Candela, M. Sugiyama, A. Schwaighofer and N. D. Lawrence (eds.), *Dataset Shift in Machine Learning*, MIT Press, 2009.
