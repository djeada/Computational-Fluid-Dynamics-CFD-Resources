# Introduction to Machine Learning for CFD

A simulation of a car takes a night. The wind tunnel is booked for next month, the designer has forty variants, and a computer somewhere holds the results of three hundred earlier runs. Must the solver start from nothing each time? It seems wasteful. Those three hundred runs surely contain something about the new variants.

*Machine learning* is the attempt to use them. Instead of deriving the answer from equations, we choose a formula with free parameters and adjust these until the formula reproduces known answers. Then we hope that it also holds for new ones. Everything interesting is in this hope. This note explains what kinds of tasks can be learned, where they occur in CFD, and when the hope is justified.

## Learning Is Fitting

**Example.** Four runs with a spoiler in the positions $x = 1, 2, 3, 4$ gave the drag coefficients $0.34, 0.31, 0.30, 0.27$. We choose the formula $\hat y = wx + b$ and look for the $w$ and $b$ that make the sum of squared errors as small as possible.

The means are $\bar x = 2.5$ and $\bar y = 0.305$. The slope is the sum of the products of the deviations divided by the sum of squares:

$$
w = \frac{\sum(x_i - \bar x)(y_i - \bar y)}{\sum(x_i - \bar x)^2} = \frac{-0.11}{5} = -0.022,
\qquad b = \bar y - w\bar x = 0.36
$$

The errors at the four points are at most $0.006$. For the position $x = 2.5$ the formula says $0.305$, and we would believe it.

This is machine learning, complete with training data, a model, a loss and a prediction. A neural network differs in having thousands of parameters instead of two, and in that the minimum has to be found step by step instead of by a formula ([Neural Networks](fundamentals/neural_networks.md)).

Now ask for $x = 5$. The formula says $0.25$, without hesitation. But no spoiler was ever tested there. Perhaps the flow separates, and the drag jumps. Nothing in the four numbers can tell us, and nothing in the formula warns us.

## Inside and Outside

The next figure shows the same problem with a richer model. The drag of a car depends on the slant angle of its rear window. The curve used here is invented but has the well-known shape: the drag rises, reaches a peak near $30^\circ$, and falls when the flow separates. The samples end at $25^\circ$.

![A line, a quadratic and a Gaussian process fitted to samples below 25 degrees, and their predictions up to 40 degrees](../../scripts/plots/ml_learning_paradigms/learning_beyond_the_data.png)

Look at the gray region first. The three models, a line, a quadratic and a Gaussian process, are nearly the same there. Their errors are $0.006$, $0.003$ and $0.003$.

To the right they go separate ways. The quadratic continues upwards and is wrong by $0.11$ at $40^\circ$. The Gaussian process, better known to engineers as [kriging](../numerical/surrogates/kriging.md), returns to the mean of the data. The line happens to come out best, with an error of $0.025$ against $0.051$ and $0.034$. This is luck. It says nothing in favour of lines.

No amount of skill in fitting could have predicted the peak, because no sample had seen it. Only the Gaussian process shows some doubt: its band widens. Even so, at $30^\circ$ the truth lies on the very edge of the band. A wide band means "I do not know" and should be read that way.

This is the main limitation of the whole field. A learned model interpolates between what it has seen. Separation, transition and shocks are exactly the events where the behaviour changes, and a model that has not been trained on both sides of such an event will not foresee it.

## Kinds of Learning

![Regression of drag, classification of laminar and turbulent flow, and clustering of wakes into three groups](../../scripts/plots/ml_learning_paradigms/ml_learning_paradigms.png)

*Regression* (left) predicts a number, or many numbers, such as a pressure field. The examples come with the right answers, and the loss is usually the squared error.

*Classification* (centre) predicts a label. Here each point is a boundary layer, described by the Reynolds number and the turbulence of the free stream, and it is either laminar or turbulent. The model computes a score $s = \mathbf{w}^T\mathbf{x} + b$ and turns it into a probability $1/(1 + e^{-s})$. Where $s = 0$ the probability is one half, and this is the orange line. It is close to the rule that generated the data (dashed), though the two groups overlap. Points on the wrong side are unavoidable: the labels themselves are noisy near the boundary.

Both of these are called *supervised*, because somebody supplied the answers. Often there are none.

*Clustering* (right) looks for groups in data without labels. Each point is a wake with its mean drag and the strength of its lift fluctuations. The method *k-means* repeats two steps: assign each point to the nearest group centre, then move each centre to the mean of its points.

**Example.** Five wakes have lift fluctuations of $0.02, 0.05, 0.12, 0.30, 0.34$. We want two groups and start with the first two values as centres. Only $0.02$ is closest to the first centre, so the new centres are $0.02$ and $0.2025$. Now $0.05$ changes sides, and the centres become $0.035$ and $0.253$. Next $0.12$ changes sides, which gives $0.063$ and $0.32$. After that nothing changes. The groups are the three weak and the two strong wakes.

We told the method that there are two groups. It would have found two in any data, even without any structure. Whether the groups mean something is for us to decide.

Another task without labels is to describe large data by a few numbers. [Proper orthogonal decomposition](../numerical/pod/pod_intro.md) does this with a linear formula, an autoencoder with a neural network ([Flow Feature Extraction](flow/feature_extraction.md)).

*Reinforcement learning* is of a different kind. There are no data to begin with. A controller tries an action, such as blowing through a slot, the flow responds, and the controller receives a reward, say the drag it has saved. It is told how good the result was, but not what would have been better. It must find out by trying, over thousands of attempts, each of which is a simulation. Rabault et al. (2019) reduced the drag of a cylinder in a two-dimensional laminar flow in this way.

## Where It Enters CFD

Learned models appear at every stage of a simulation. They differ most in what happens when they are wrong.

*Before the solver*, they can describe shapes with a few numbers ([ML on CAD](geometry/ml_on_cad.md)) or suggest where the mesh should be fine ([ML with Meshes](geometry/ml_with_meshes.md)). A bad suggestion costs accuracy or time, but the solver still solves the right equations.

*Inside the solver*, they can replace the turbulence model ([ML Turbulence Closures](flow/ml_turbulence_closures.md)) or correct a coarse time step ([Flow Dynamics](flow/flow_dynamics.md)). Here errors feed back. The model changes the flow, and the changed flow is the next input of the model. A closure that is accurate on stored data can make the simulation diverge.

*Instead of the solver*, they map a design directly to forces or fields: [neural surrogates](neural_networks/intro.md), [neural operators](neural_networks/neural_operators.md) and [graph networks](neural_networks/graph_neural_networks.md). This is where the largest savings are, and nothing guards the result. Mass need not be conserved.

*After the solver*, they find structures in fields, sharpen coarse data, or clean up [measured images](flow/particle_image_velocimetry.md). The danger here is a picture that looks right. A network trained to add small vortices will add them, whether they were there or not ([Super-Resolution](flow/superresolution_and_flow_cleansing.md)).

## How Much Physics?

A model that knows nothing but examples needs many of them. Knowledge that we already have can be put in at several places.

The cheapest is the *input*. If the drag coefficient depends only on the Reynolds number, a model that receives speed, length and viscosity separately has to discover this from data. A model that receives $Re$ gets it for free, and with it all combinations that were never run. The *output* can also be chosen well: a network that predicts a stream function $\psi$ and sets $u = \partial\psi/\partial y$, $v = -\partial\psi/\partial x$ conserves mass in two dimensions, however badly it is trained.

The equations can also enter the *loss*. The network is then punished for violating them at chosen points. This is the idea of [physics-informed networks](neural_networks/pinns.md). The equations hold only as well as the training has succeeded.

The strongest form keeps the *solver* and learns only a part of it. Conservation then comes from the scheme (Um et al., 2020; Kochkov et al., 2021).

## Is It Worth It?

A surrogate has to be paid for before it answers its first question. If one simulation costs $C$, the model needs $N$ of them and the training costs $T$, then it has cost as much as

$$
Q^\star = \frac{NC + T}{C}
$$

direct simulations. With 220 runs of 500 core-hours each and 100 core-hours of training, $Q^\star = 220$. For forty variants it would be cheaper to run them all, and the answers would be better. For ten thousand evaluations in an uncertainty study the surrogate is 45 times cheaper. The note on [neural surrogates](neural_networks/intro.md) looks at this more closely.

The three hundred old runs from the beginning are a different matter. They have been paid for already. But were they made with the same mesh, the same turbulence model and the same reference area? In practice this question takes more time than the learning.

## A Sensible Order

1. Write down what goes in, what comes out, how accurate it must be, and how often it will be asked. Compare the last number with $Q^\star$.
2. Fix the solver settings, and estimate the error of the simulations themselves. The model cannot be better than its data. It learns the errors of the turbulence model as faithfully as the physics.
3. Decide how the model will be tested before training it. New cars in use mean new cars in the test ([Training and Validation](fundamentals/training_and_validation.md)).
4. Start with something simple: the mean, a line, kriging. With a few inputs and up to a few hundred runs, kriging is hard to beat and reports its uncertainty.
5. Move to a neural network when the simple model is demonstrably not good enough. That is most likely when inputs or outputs are fields and the data are many.
6. Confirm the final design with the solver.

## Related Scripts

- [Learning Paradigms on Flow Data](../../scripts/plots/ml_learning_paradigms/): regression, classification and clustering on synthetic data, the models beyond their data, and the break-even cost.
- [Kriging Interpolation](../../scripts/algorithms/kriging_interpolation/): the simple model to try first.
- [Bias-Variance Trade-off](../../scripts/plots/bias_variance_tradeoff/): what happens when a model has too many parameters.

## Exercises

**Exercise 1.** What kind of learning is each of these? (a) The lift of a wing from 500 runs at different angles of attack. (b) Deciding whether a snapshot is laminar or turbulent, from 2000 labelled examples. (c) Finding recurring states in 10 000 snapshots. (d) Choosing the strength of a jet, step by step, to reduce drag.

<details>
<summary>Answer</summary>

(a) Regression. (b) Classification. (c) Clustering, since nobody has said what the states are. (d) Reinforcement learning, since the feedback is a reward and not the correct action.

</details>

**Exercise 2.** A fifth run of the spoiler, at $x = 5$, gives $0.33$. Fit the line again. How large is the error at $x = 5$ now, and what does this say about the model?

<details>
<summary>Answer</summary>

Now $\bar x = 3$ and $\bar y = 0.31$. The sum of products is $(-2)(0.03) + 0 + 0 + (1)(-0.04) + (2)(0.02) = -0.06$ and the sum of squares is $10$, so $w = -0.006$ and $b = 0.328$.

The line gives $0.298$ at $x = 5$, which is $0.032$ too low. At the other points it is now also wrong by up to $0.034$. A single point outside the old range has spoiled the fit everywhere, because a line cannot fall and rise. The model has to change and not only its parameters.

</details>

**Exercise 3.** A Gaussian process with mean 0, variance 1 and the correlation $e^{-h^2/2}$ has seen a single sample, $y = 1$ at $x = 0$, with a noise variance of $0.01$. Then the prediction is $k/1.01$ with the variance $1 - k^2/1.01$, where $k$ is the correlation between the sample and the new point. Evaluate both at $x = 1$ and $x = 3$.

<details>
<summary>Answer</summary>

At $x = 1$, $k = 0.607$. The prediction is $0.60$ with the variance $0.64$.

At $x = 3$, $k = 0.011$. The prediction is $0.01$ with the variance $0.9999$. The model has returned to what it assumed before it saw any data, and it says that it knows nothing.

</details>

**Exercise 4.** In reinforcement learning, $Q(s, a)$ is the reward expected in the long run if action $a$ is taken in state $s$. After each trial it is corrected by a fraction $\alpha$ of the difference between the new evidence and the old value:

$$
Q(s, a) \leftarrow Q(s, a) + \alpha\left[r + \gamma\max_{a'}Q(s', a') - Q(s, a)\right]
$$

Here $r$ is the reward, $s'$ the next state, and $\gamma < 1$ makes later rewards count less. Update $Q = 0.5$ for $r = 1$, a best next value of $0.8$, $\alpha = 0.1$ and $\gamma = 0.9$. A wake responds to a jet only after about 20 steps. Which weight does a reward 20 steps ahead have for $\gamma = 0.9$ and for $\gamma = 0.99$?

<details>
<summary>Answer</summary>

The new value is $0.5 + 0.1(1 + 0.72 - 0.5) = 0.622$.

The weights are $0.9^{20} = 0.12$ and $0.99^{20} = 0.82$. With $\gamma = 0.9$ the controller hardly notices what it does to the wake. The discount must fit the time the flow needs to respond.

</details>

**Exercise 5.** Repeat the k-means example with the starting centres $0.30$ and $0.34$. Are the final groups the same?

<details>
<summary>Answer</summary>

The points $0.02, 0.05, 0.12, 0.30$ go to the first centre and $0.34$ to the second. The new centres are $0.1225$ and $0.34$, with the midpoint $0.231$. Now $0.30$ moves to the second group, and the centres are $0.063$ and $0.32$. Nothing changes after that, so the groups are the same.

This is not guaranteed. In general k-means ends in a grouping that depends on the start, so it is run several times and the result with the smallest sum of squares is kept.

</details>

## References

- Brunton, S. L., Noack, B. R., and Koumoutsakos, P., "Machine Learning for Fluid Mechanics", *Annual Review of Fluid Mechanics* 52, 477-508, 2020.
- Brunton, S. L., and Kutz, J. N., *Data-Driven Science and Engineering: Machine Learning, Dynamical Systems, and Control*, 2nd ed., Cambridge University Press, 2022.
- Duraisamy, K., Iaccarino, G., and Xiao, H., "Turbulence Modeling in the Age of Data", *Annual Review of Fluid Mechanics* 51, 357-377, 2019.
- Vinuesa, R., and Brunton, S. L., "Enhancing Computational Fluid Dynamics with Machine Learning", *Nature Computational Science* 2, 358-366, 2022.
- Bishop, C. M., *Pattern Recognition and Machine Learning*, Springer, 2006.
- Rasmussen, C. E., and Williams, C. K. I., *Gaussian Processes for Machine Learning*, MIT Press, 2006.
- Sutton, R. S., and Barto, A. G., *Reinforcement Learning: An Introduction*, 2nd ed., MIT Press, 2018.
- Rabault, J., Kuchta, M., Jensen, A., Réglade, U., and Cerardi, N., "Artificial Neural Networks Trained through Deep Reinforcement Learning Discover Control Strategies for Active Flow Control", *Journal of Fluid Mechanics* 865, 281-302, 2019.
- Um, K., Brand, R., Fei, Y. R., Holl, P., and Thuerey, N., "Solver-in-the-Loop: Learning from Differentiable Physics to Interact with Iterative PDE-Solvers", *Advances in Neural Information Processing Systems* 33, 2020.
- Kochkov, D., Smith, J. A., Alieva, A., Wang, Q., Brenner, M. P., and Hoyer, S., "Machine Learning-Accelerated Computational Fluid Dynamics", *Proceedings of the National Academy of Sciences* 118(21), e2101784118, 2021.
