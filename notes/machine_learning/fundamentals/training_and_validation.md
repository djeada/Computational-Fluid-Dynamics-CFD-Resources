# Training and Validation

A colleague shows a drag model with an error of two counts. It has learned from two hundred simulations: forty cars, each at five yaw angles. Some of the two hundred were set aside for the test, chosen at random. Next week the model meets a new car and is wrong by six counts. Nobody made a mistake in the code. What went wrong?

The number was an answer to another question. A model can only be judged on cases that resemble its future use and that had no influence on it, not even indirectly. This sounds easy and is violated in many ways, some of them hard to notice. This note is about finding the error of a model before reality does. The models themselves are described in [Neural Networks](neural_networks.md) and in the notes on [surrogates](../../numerical/surrogates/intro.md).

## Three Models and Four Points

**Example.** Four runs at $x = 0, 1, 2, 3$ gave $y = 1, 3, 2, 4$. We try three models: the mean, a straight line, and a cubic. The line that fits best is $1.3 + 0.8x$, and the cubic goes through all four points. The *training errors*, taken at the points themselves, are

$$
\text{mean: } 1.12,
\qquad \text{line: } 0.67,
\qquad \text{cubic: } 0
$$

as root mean squares. By this measure the cubic is perfect. Of course it is: with four numbers to choose and four points, it could not fail. The same would hold for four random numbers.

So we hide one point at a time, fit the model to the other three, and predict the hidden one. This is *leave-one-out* cross-validation. Without the first point, a parabola through the other three predicts $7$ at $x = 0$, where the value is $1$. The errors are now

$$
\text{mean: } 1.49,
\qquad \text{line: } 1.15,
\qquad \text{cubic: } 4.47
$$

The best model by training error is the worst one. The line wins. It also has the honest error of about $1.2$, almost twice what the training error promised.

## Bias and Variance

Why does a more flexible model get worse? Imagine that we could repeat the whole experiment many times. Each time the noise in the data is different, and so is the fitted curve. At a given $x$, the prediction $\hat f(x)$ scatters around some average. Let $f$ be the truth, $\sigma^2$ the variance of the noise, and $\mathbb{E}$ the average over the experiments. The expected squared error on a new measurement is

$$
\mathbb{E}\Big[\big(y - \hat f\big)^2\Big] = \underbrace{\sigma^2}_{\text{noise}} +
\underbrace{\Big(f - \mathbb{E}\big[\hat f\big]\Big)^2}_{\text{bias}^2} +
\underbrace{\mathbb{E}\Big[\big(\hat f - \mathbb{E}\big[\hat f\big]\big)^2\Big]}_{\text{variance}}
$$

To see this, insert $f$ and $\mathbb{E}[\hat f]$ between $y$ and $\hat f$ and multiply out. The mixed terms average to zero, since the new noise knows nothing about the old.

The *bias* is the error of the average model: a line cannot follow a wave, however often we repeat the experiment. The *variance* measures how much the model depends on the particular noise it has seen. A flexible model has little bias and much variance.

![Polynomials of degree 1, 7 and 15 through twenty samples, the errors against the degree, and their split into bias and variance](../../../scripts/plots/bias_variance_tradeoff/bias_variance_tradeoff.png)

Twenty noisy samples with $\sigma = 0.2$ are fitted by polynomials of degree 0 to 15. On the left, degree 1 (violet) misses the wave. Degree 7 (orange) follows it. Degree 15 (red) runs through nearly every sample and flies off near the ends.

In the middle, look at the blue curve first. The training error can only fall, from $0.76$ to $0.04$. At degree 7 it is $0.09$, already far below the noise, and it gives no hint where to stop. The error on 500 new points (orange) falls to $0.23$, stays flat and rises again after degree 13. Leave-one-out (green), which sees nothing but the twenty samples, is ragged but has its minimum at degree 7.

On the right, the same story is averaged over 400 repetitions. The bias falls from $0.53$ to $0.002$, the variance rises from $0.002$ to $0.37$, and the sum has its minimum at degree 7.

For least squares the variance is known exactly. If $p$ coefficients are fitted to $N$ samples and the bias is negligible, then on average over the sample points

$$
\text{training error}^2 = \sigma^2\left(1 - \frac{p}{N}\right),
\qquad \text{error on new data}^2 = \sigma^2\left(1 + \frac{p}{N}\right)
$$

Each coefficient uses up one sample's worth of noise. What the training error gains, new data lose. The ratio $p/N$ is the number to watch. Large networks with $p > N$ are the exception: they can generalize well in spite of it, because gradient descent from small weights prefers smooth solutions (Belkin et al., 2019). With a few hundred CFD runs one should not count on this.

## Cross-Validation

Leave-one-out needs $N$ fits, which is too much for networks. In *k-fold* cross-validation the data are split into $k$ parts, usually 5 or 10. Each part is predicted by a model trained on the others. All data serve for training and for testing, but never at the same time.

For a linear model leave-one-out is free. If the fitted values are $\hat{\mathbf y} = H\mathbf{y}$ with a fixed matrix $H$, then

$$
y_i - \hat f^{(-i)}(x_i) = \frac{y_i - \hat y_i}{1 - H_{ii}}
$$

where $\hat f^{(-i)}$ is the model without sample $i$. In the example above the line has $H_{11} = 0.7$ at the end point. The residual there is $-0.3$, so the honest error is $-0.3/0.3 = -1$. The number $H_{ii}$ says how strongly a sample pulls the fit towards itself, and end points pull hard. Kriging has [a similar formula](../../numerical/surrogates/radial_basis_functions.md#leaving-one-out-for-free).

## How to Fool Oneself

### Siblings

Back to the forty cars. When cases are assigned to the test at random, a test case almost always has a sibling in training: the same car at another yaw angle. Interpolating over yaw is easy. The test never asks for a new car.

![Error with a random split, a split by car, and on really new cars; validation error of the best of many models](../../../scripts/plots/bias_variance_tradeoff/misleading_validation.png)

The left panel shows an experiment with an invented drag formula of six shape parameters and yaw, where the truth is known. With 40 cars the random split (red) reports an error of $2.1$ counts. On really new cars (dashed) it is $5.9$. Splitting *by car* (blue), so that all five yaw angles of a car are on the same side, gives $6.2$, close to the truth and a little on the safe side.

Look also at how the curves move. From 10 to 160 cars the true error falls from $8.9$ to $2.4$, while the random split only goes from $2.6$ to $1.5$. Whoever looks at the red curve concludes that more cars are not worth the money.

The rule is to split by whatever will be new in use. For a new geometry, split by geometry. For the future of an unsteady flow, train on the early part and test on the late part, with a gap in between that is longer than the memory of the flow. If neighbouring snapshots are distributed at random, each test snapshot has a near copy in training. Nodes of one mesh are not independent samples either.

### The Best of Many

The second trap is quieter. We try a hundred settings of a network and keep the one with the smallest validation error. The right panel shows what this does to the number. Here all models are equally good and have a true error of exactly 1. With ten validation points (red), the best of ten models appears to have an error of $0.65$ and the best of a hundred $0.48$. It was merely lucky on those ten points. With 160 points the best of a hundred still looks $`14\%`$ better than it is.

This is why one needs a third set. The *training* set fits the weights. The *validation* set makes the choices: the size of the network, the learning rate, when to stop. The *test* set is used once, at the end, for the number in the report. If we look at the test error and then change the model, the test set has become a validation set, and we need a new one.

### Leaks

Information can also slip in through preprocessing. If the inputs are scaled with the mean of all data, or the POD modes are computed from all snapshots, the test set has influenced the model. Everything that is computed from data belongs inside the training part, and inside each fold of a cross-validation.

## Holding a Model Back

When training error and validation error are both large and close together, the model is too stiff. A larger network, better inputs or longer training help. When the training error is much smaller than the validation error, the model has too much freedom. More data are the best cure. Otherwise the freedom has to be reduced, at the price of some bias.

*Weight decay* adds $\lambda\lVert\boldsymbol\theta\rVert^2$ to the loss, so that large weights, which make steep steps, have to pay for themselves. For a linear model with the matrix $X$ of inputs this is *ridge regression*, with the solution $\hat{\boldsymbol\theta} = (X^TX + \lambda I)^{-1}X^T\mathbf{y}$.

*Early stopping* keeps the weights from the epoch with the smallest validation error. For the lift curve in [Neural Networks](neural_networks.md) this was epoch 482 of 2000. After that, the training error went on falling and the validation error did not.

*Dropout* switches off a random part of the neurons in each training step (Srivastava et al., 2014), so that none can rely on a particular other one.

*Known symmetry* is worth more than any of these. A car at yaw angle $-\beta$ is the mirror image of the car at $\beta$, if it is symmetric. Adding the mirrored cases doubles the data for nothing.

How large $\lambda$ and the other settings should be is decided on the validation set. If several of them are searched at once, random trials beat a regular grid (Bergstra and Bengio, 2012). A grid of $5 \times 5$ trials tests only five values of each setting. Twenty-five random trials test twenty-five.

## Which Error?

The root-mean-square error should be stated in units that mean something, such as drag counts (one count is $\Delta C_D = 10^{-4}$), next to the largest error. A designer does not pick an average design. An optimizer even looks for the places where the model is wrong in the attractive direction.

The coefficient of determination compares the error with the spread of the data,

$$
R^2 = 1 - \frac{\sum_i(\hat y_i - y_i)^2}{\sum_i(y_i - \bar y)^2}
$$

where $\bar y$ is the mean. It depends on the spread as much as on the model. If the test cars range from sports car to van, $R^2 = 0.95$ is easy and may still mean errors of ten counts ([Drag Coefficient Prediction](../../../scripts/plots/drag_coefficient_prediction/)).

For fields, the squares should be weighted with the cell volumes. Otherwise the thousands of tiny cells at the wall decide everything. And whatever the number, compare it with three others: the error of a simple model such as a line or kriging on the same split, the noise or discretization error of the simulations themselves, and the accuracy that the decision needs.

## Knowing When Not to Answer

A model returns a number for every input, sensible or not. We would like a warning. One idea is an *ensemble*: train several networks from different random starts and take their spread as the uncertainty (Lakshminarayanan et al., 2017).

Let us test it on the lift curve. Five networks were trained on angles from $-10^\circ$ to $25^\circ$. At $5^\circ$ they predict $0.526 \pm 0.003$, and the truth is $0.547$. At $-25^\circ$, far outside, they predict $-1.45 \pm 0.14$. The spread has grown by a factor of 50, so there is a warning. But the truth is $-2.74$, nine standard deviations away. The five networks share the same data and the same preference for flat extrapolation, and so they share the error. The spread tells us *that* we should worry. It does not tell us how much. [Kriging](../../numerical/surrogates/kriging.md) gives an error estimate as well, and it rests on assumptions of its own.

Whether the error bars are right can be checked: of the test values, about $`95\%`$ should lie inside the $`95\%`$ intervals. This check, too, holds only for inputs like those in the test set.

It is also useful to measure how far a query is from the data. A range check for each input is a start, but it misses combinations. Suppose two inputs always rose and fell together in the training set. A query with one high and the other low passes both range checks, and nothing like it has ever been seen (Exercise 4).

With many inputs, almost every query is a kind of extrapolation. Take 200 random points in a unit cube and ask whether a new random point lies inside their convex hull, that is, between them. In two dimensions this happens in about $`95\%`$ of the cases, in four dimensions in $`60\%`$, in six in $`20\%`$, and in ten in one or two percent.

## What a Report Should Say

A reader can judge a model if the report answers five questions. Where do the data come from, and how accurate are they? What was the split, and by what was it grouped? What was tuned, and on which set? How large are the typical and the largest error on the untouched test set, in physical units, and how do they compare with a simple model? And how much did the data cost? The last question decides [whether the model was worth building](../neural_networks/intro.md).

## Related Scripts

- [Bias-Variance Trade-off](../../../scripts/plots/bias_variance_tradeoff/): the polynomial fits, the split by car and the best of many models.
- [MLP Regression](../../../scripts/algorithms/mlp_regression/): the lift-curve networks used for early stopping and for the ensemble.
- [Cross-Design Generalization](../../../scripts/plots/cross_design_generalization/): a model trained on one family of designs and tested on another.
- [Drag Coefficient Prediction](../../../scripts/plots/drag_coefficient_prediction/): how a high $R^2$ can hide large errors.

## Exercises

**Exercise 1.** Five test cars have the drag coefficients $0.285, 0.312, 0.298, 0.341, 0.276$. A model predicts $0.290, 0.305, 0.301, 0.322, 0.281$. Compute the root-mean-square error and the largest error in counts, and $R^2$. Would you use the model to compare two spoilers that differ by 30 counts?

<details>
<summary>Answer</summary>

The errors are $50, -70, 30, -190$ and $50$ counts. The root mean square is $97$ counts and the largest error $190$.

The mean of the data is $0.3024$ and the sum of squared deviations is $0.002601$. The sum of squared errors is $0.000469$, so $R^2 = 0.82$.

No. The value $0.82$ sounds good, but the typical error is three times the difference we want to see. The largest error occurs for the car with the highest drag, which suggests that the model pulls extremes towards the mean.

</details>

**Exercise 2.** A polynomial of degree 7 is fitted to 20 samples with $\sigma = 0.2$. Neglecting the bias, what root-mean-square errors do you expect on the training data and on new data at the same points? How many samples are needed for the two to agree within $`10\%`$?

<details>
<summary>Answer</summary>

With $p = 8$, $p/N = 0.4$. The training error is $0.2\sqrt{0.6} = 0.155$ and the error on new data $0.2\sqrt{1.4} = 0.237$. The second is 1.5 times the first.

We need $\sqrt{(1 + q)/(1 - q)} \le 1.1$ for $q = p/N$, or $q \le 0.21/2.21 = 0.095$. That is 85 samples, about ten per coefficient.

</details>

**Exercise 3.** Forty cars were each simulated at five yaw angles, and 40 of the 200 cases are drawn at random as a test set. What is the probability that a given test case has none of its four siblings in training?

<details>
<summary>Answer</summary>

All four siblings must be among the other 39 test cases, out of 199:

```math
\frac{39 \times 38 \times 37 \times 36}{199 \times 198 \times 197 \times 196} = 0.0013
```

Among 40 test cases we expect $0.05$ that come from an unseen car. The test says nothing about new cars. It should consist of all five cases of eight cars.

</details>

**Exercise 4.** Two scaled inputs have mean 0, variance 1 and correlation $0.8$ in the training set. The distance that takes the correlation into account is $d^2 = \mathbf{x}^T\Sigma^{-1}\mathbf{x}$ with the covariance matrix $\Sigma$, and $`95\%`$ of normally distributed data have $d^2 < 5.99$. Check the queries $(1.5, 1)$ and $(1.5, -1)$.

<details>
<summary>Answer</summary>

Inverting the $2 \times 2$ matrix gives $`d^2 = (x_1^2 - 1.6\,x_1x_2 + x_2^2)/0.36`$.

For $(1.5, 1)$ this is $(2.25 - 2.4 + 1)/0.36 = 2.4$, which is ordinary. For $(1.5, -1)$ it is $(2.25 + 2.4 + 1)/0.36 = 15.7$, far outside. Both points are equally far from the mean and pass every range check.

</details>

**Exercise 5.** In the four-point example, find the leave-one-out error of the mean at each point from the formula with $H_{ii}$. Why is it larger than the training error by the same factor everywhere?

<details>
<summary>Answer</summary>

For the mean, every fitted value is $\frac{1}{4}\sum_j y_j$, so $H_{ii} = 1/4$ for all $i$. The residuals $-1.5, 0.5, -0.5, 1.5$ are divided by $0.75$ and become $-2, 0.67, -0.67, 2$. The root mean square rises from $1.12$ to $1.49$.

Each point has the same influence on the mean, wherever it lies. For the line the influence depends on the position: $H_{ii}$ is $0.7$ at the ends and $0.3$ in the middle. The sum of all $H_{ii}$ is the number of coefficients, $1$ for the mean, $2$ for the line and $4$ for the cubic. There each $H_{ii} = 1$, and the formula fails with $0/0$.

</details>

## References

- Hastie, T., Tibshirani, R., and Friedman, J., *The Elements of Statistical Learning*, 2nd ed., Springer, 2009.
- Goodfellow, I., Bengio, Y., and Courville, A., *Deep Learning*, MIT Press, 2016.
- Srivastava, N., Hinton, G., Krizhevsky, A., Sutskever, I., and Salakhutdinov, R., "Dropout: A Simple Way to Prevent Neural Networks from Overfitting", *Journal of Machine Learning Research* 15, 1929-1958, 2014.
- Bergstra, J., and Bengio, Y., "Random Search for Hyper-Parameter Optimization", *Journal of Machine Learning Research* 13, 281-305, 2012.
- Snoek, J., Larochelle, H., and Adams, R. P., "Practical Bayesian Optimization of Machine Learning Algorithms", *Advances in Neural Information Processing Systems* 25, 2012.
- Lakshminarayanan, B., Pritzel, A., and Blundell, C., "Simple and Scalable Predictive Uncertainty Estimation using Deep Ensembles", *Advances in Neural Information Processing Systems* 30, 2017.
- Gal, Y., and Ghahramani, Z., "Dropout as a Bayesian Approximation: Representing Model Uncertainty in Deep Learning", *Proceedings of the 33rd International Conference on Machine Learning*, PMLR 48, 1050-1059, 2016.
- Belkin, M., Hsu, D., Ma, S., and Mandal, S., "Reconciling Modern Machine-Learning Practice and the Classical Bias-Variance Trade-off", *Proceedings of the National Academy of Sciences* 116(32), 15849-15854, 2019.
- Rasmussen, C. E., and Williams, C. K. I., *Gaussian Processes for Machine Learning*, MIT Press, 2006.
