# Neural Networks

A wind tunnel has measured the lift of a wing at sixty angles of attack. We want a formula for the lift at any angle, including the peak where the wing stalls. A straight line is too simple. A polynomial may do, but which degree, and what if there are ten inputs instead of one?

A *neural network* is a formula with many adjustable numbers and one simple building block, repeated. The block is a smooth step. Enough steps, each shifted, stretched and scaled, can be added up to follow almost any curve. The numbers are found by measuring the error on the data and walking downhill. Both parts, the formula and the walk, can be done by hand for a network of two neurons, and we start there.

## Two Neurons Make a Bump

A *neuron* takes a number $x$, computes $z = wx + b$, and returns $\tanh z$. This is a step from $-1$ to $1$. It is centred at $x = -b/w$, and it is the steeper, the larger $w$. The number $w$ is called the weight and $b$ the bias. The function applied to $z$ is the *activation*.

Take two neurons with the same weight 2 and the biases $1$ and $-1$. Their steps lie at $x = -0.5$ and $x = 0.5$. The output of the network is the first minus the second:

$$
u(x) = v_1\tanh(w_1x + b_1) + v_2\tanh(w_2x + b_2) + c = \tanh(2x + 1) - \tanh(2x - 1)
$$

![Two hyperbolic tangents and their difference, a bump, and the error of finite-difference checks of the gradient](../../../scripts/algorithms/mlp_regression/mlp_hand_network.png)

The left panel shows the two steps (gray) and their sum (blue). Far from the origin they cancel, and in between they leave a bump. A second pair of neurons could put another bump elsewhere, higher or narrower. This is the whole idea of approximation by a network.

## Layers

With several inputs, $x$ becomes a vector and each neuron has one weight per input. All neurons that see the same input form a *layer*. Their weights are the rows of a matrix $W$. And nothing forbids feeding the output of one layer into another:

$$
\mathbf{a}^{(0)} = \mathbf{x},
\qquad \mathbf{z}^{(l)} = W^{(l)}\mathbf{a}^{(l-1)} + \mathbf{b}^{(l)},
\qquad \mathbf{a}^{(l)} = \sigma\big(\mathbf{z}^{(l)}\big)
$$

Here $l$ counts the layers and $\sigma$ is the activation, applied to each entry. The last layer has no activation, so that the output can take any value. This is the *multilayer perceptron* (MLP). The layers between input and output are called hidden.

A layer from $n_{l-1}$ inputs to $n_l$ neurons has $`(n_{l-1} + 1)\,n_l`$ numbers. The network for the lift curve below has one input, two hidden layers of 32 neurons, and one output. That makes $64 + 1056 + 33 = 1153$ numbers for a curve that a draughtsman would draw freehand. We come back to this.

The activation has to be nonlinear. Without it, layers of linear maps collapse into a single linear map. Three choices cover most uses. The hyperbolic tangent is smooth and suits small regression problems. The rectifier $\max(0, z)$, called ReLU, is cheap and keeps its slope for large $z$. It makes the network piecewise linear, so its second derivative is zero and it cannot represent a viscous term. The [physics-informed networks](../neural_networks/pinns.md) therefore need smooth activations. The logistic function $1/(1 + e^{-z})$ lies between 0 and 1 and is used where the output is a probability.

## Walking Downhill

To improve the network we need to know how the error changes with each weight. Take a single sample: at $x = 0.5$ the output should be $y = 0.5$. We measure the error by the *loss* $\ell = \frac{1}{2}(u - y)^2$.

**Example, forward.** The two neurons receive $z_1 = 2$ and $z_2 = 0$. They return $a_1 = 0.9640$ and $a_2 = 0$, so $u = 0.9640$. The network is too high by $\delta = u - y = 0.4640$, and the loss is $0.1077$.

**Example, backward.** Now we go back through the same steps and ask at each one how much the loss would change.

- The output changes the loss at the rate $\delta = 0.4640$. This is also the derivative with respect to $c$.
- The output weights are multiplied by $a_1$ and $a_2$, so their derivatives are $\delta a_1 = 0.4473$ and $\delta a_2 = 0$.
- The input $z_1$ of the first neuron acts through its slope and its output weight: $`\delta_1 = \delta\,v_1(1 - a_1^2) = 0.4640 \times 0.0707 = 0.0328`$. For the second, $\delta_2 = 0.4640 \times (-1) \times 1 = -0.4640$. These are also the derivatives with respect to $b_1$ and $b_2$.
- The weights $w_1$ and $w_2$ are multiplied by $x$, so their derivatives are $\delta_1x = 0.0164$ and $\delta_2x = -0.2320$.

Compare the two neurons. The second sits in the middle of its step and has a strong say. The first is on its plateau, where the slope is almost gone, and moving its weights would change little. Such a neuron is called *saturated*, and it learns slowly.

Now we take a step against the gradient, with a *learning rate* of $\eta = 0.1$: every number changes by $-0.1$ times its derivative. The new weights are $w = (1.998, 2.023)$, $b = (0.997, -0.954)$, $v = (0.955, -1)$ and $c = -0.046$. The output falls from $0.964$ to $0.816$ and the loss from $0.108$ to $0.050$. One step has removed half of the loss.

### The Same for Any Network

Nothing in the example depended on there being two neurons. Let $\boldsymbol\delta^{(l)}$ be the derivatives of the loss with respect to $\mathbf{z}^{(l)}$. At the output it is the error itself, and going back one layer means multiplying by the weights and by the slope of the activation:

$$
\boldsymbol\delta^{(L)} = \mathbf{u} - \mathbf{y},
\qquad \boldsymbol\delta^{(l)} = \sigma'\big(\mathbf{z}^{(l)}\big) \odot
\Big(\big(W^{(l+1)}\big)^T\boldsymbol\delta^{(l+1)}\Big)
$$

The symbol $\odot$ means entry by entry. The derivatives of the parameters follow at once:

$$
\frac{\partial\ell}{\partial W^{(l)}} = \boldsymbol\delta^{(l)}\big(\mathbf{a}^{(l-1)}\big)^T,
\qquad \frac{\partial\ell}{\partial\mathbf{b}^{(l)}} = \boldsymbol\delta^{(l)}
$$

This is *backpropagation*. It is the chain rule, applied from the output to the input. Going this way matters. One forward and one backward pass give all derivatives at once, for two or three times the cost of the forward pass. Changing the weights one at a time would need a forward pass for each. The same trick, applied to a flow solver, is the adjoint method.

### Trust, but Check

A wrong gradient rarely crashes. The network just learns badly, and one blames the data. So a hand-written gradient is compared with a finite difference of the loss, as in the right panel of the figure above. With steps from $1$ down to $10^{-5}$ the central difference gets closer and closer to the exact derivative, by a factor of 100 for each factor of 10. With $h = 10^{-5}$ they agree to eleven digits. Smaller steps make it worse again, because two almost equal numbers are subtracted. If the error levels off at $`1\%`$ whatever $h$ is, the gradient is wrong.

## Training on the Lift Curve

With $N$ samples the loss is the mean over all of them. For large data sets each step uses only a random part, a *mini-batch*, which gives a noisy but cheap gradient. One pass through the data is an *epoch*.

Plain gradient descent has one learning rate for all parameters, and the one that suits a steep direction is far too small for a flat one. The method *Adam* (Kingma and Ba, 2015) gives each parameter its own. It keeps a running mean $m$ of the gradient $g$ and a running mean $s$ of its square,

```math
m \leftarrow 0.9\, m + 0.1\, g,
\qquad s \leftarrow 0.999\, s + 0.001\, g^2,
\qquad \theta \leftarrow \theta - \eta\, \frac{\hat m}{\sqrt{\hat s} + 10^{-8}}
```

where the hats mean that both are divided by the sum of their weights so far. The step is about $\eta$, whatever the size of the gradient. The learning rate is lowered during training, so that the parameters settle instead of hopping around the minimum.

Our data are synthetic. A lift curve with the slope of thin-airfoil theory bends over to the lift of a stalled plate near $14^\circ$, and random noise with a standard deviation of $0.03$ is added. Sixty samples are used for training and twenty others for checking.

![Prediction of the lift curve after 30, 150 and 2000 epochs, and training and validation error](../../../scripts/algorithms/mlp_regression/mlp_regression.png)

After 30 epochs (violet) the network has found little more than a trend. After 150 (green) there is a maximum, but it is too low and too broad. The sharp peak at stall comes last. This order is typical: networks learn slowly varying parts first and rapid variations later, which is known as *spectral bias* (Rahaman et al., 2019). It helps against noise. It hurts when the rapid variation is a shock or a thin boundary layer, and it is one reason why such features come out smeared.

On the right, both errors fall together at first. After about 500 epochs the training error drops below the scatter of the data, to $0.023$. No honest model can be that good, so the network has begun to fit the noise. The error on the twenty other samples stays at $0.038$. What to do about this is the subject of [Training and Validation](training_and_validation.md).

## Three Ways to Spoil It

The recipe has two quiet ingredients. The angle was scaled to lie between $-1$ and $1$ and the lift to have mean zero and variance one. And the weights did not start at arbitrary values. The next figure leaves these out one at a time.

![Training histories and results of one good and three bad set-ups of the same network](../../../scripts/algorithms/mlp_regression/mlp_spoiled_training.png)

*All weights equal* (orange). Every neuron of a layer computes the same thing and receives the same gradient, so they stay equal for ever. The network has 32 neurons per layer and acts as if it had one. The error stops at $0.146$. The starting weights have to differ, so they are drawn at random.

*Weights 20 times larger* (red). Most neurons are saturated from the start. The training error does fall in the end, to $0.064$, but look at the curve: between the samples it swings wildly, because every neuron is a sharp step.

*The angle in degrees* (violet). Inputs up to 25 have the same effect as large weights in the first layer. The error is $0.044$, twice as large as it could be, and the peak is cut off. A Reynolds number of $10^6$ without scaling would be hopeless.

How large should random weights be? If a neuron adds $n$ inputs of variance one, each times a weight of variance $q$, then $z$ has the variance $nq$. To keep signals the same size from layer to layer we need $q \approx 1/n$. Going backwards the same argument holds with the number of outputs. Glorot and Bengio (2010) took the compromise $q = 2/(n_{l-1} + n_l)$, now called *Xavier* initialization. For ReLU, which sets half of its inputs to zero, He et al. (2015) use $2/n_{l-1}$.

## What Is Guaranteed

One hidden layer is enough. Cybenko (1989) proved that sums of steps can approximate any continuous function on a bounded domain as closely as we like, and Leshno et al. (1993) showed that every continuous activation will do unless it is a polynomial.

The theorem says that good weights exist. It does not say how many neurons are needed, whether gradient descent finds the weights, or what happens between and beyond the samples. The last point is the one that costs money.

## Against the Classical Methods

![Networks and a smoothing spline beyond the data, and the error of a quadratic, kriging and a network against the number of runs](../../../scripts/algorithms/mlp_regression/mlp_versus_classical.png)

For the lift curve, a smoothing spline is just as good. Its error against the true curve is $0.015$, that of the network $0.016$. The spline takes one line of code and a linear system. For one input, there is no reason to use a network.

The left panel also shows what both do beyond the data (outside the gray region). Five networks that differ only in their random start agree where there are samples and spread out where there are none. The spline shoots off to large negative lift. Neither knows about aerodynamics. The network's answer looks more reasonable, and this is a danger rather than an advantage: at $-25^\circ$ it is wrong by more than 1.

The right panel uses a synthetic lift that depends on three inputs, the angle, the camber and the Reynolds number. A quadratic response surface cannot bend enough and stops improving. With 15 or 30 runs [kriging](../../numerical/surrogates/kriging.md) is the best, with an error of $0.090$ against $0.104$ for the network at 30 runs. From 60 runs on, the network is slightly ahead: $0.014$ against $0.019$ at 240.

Do not read too much into the crossing at 60. It belongs to this function and this network. The pattern is more general. With few expensive runs, kriging makes better use of them and comes with an error estimate. Its cost grows with the cube of the number of samples, so for $10^5$ samples, or for outputs with thousands of values, it is no longer practical, and that is where networks earn their place.

## Networks with Structure

The MLP treats its inputs as a plain list. If we know more about the data, we can build it in.

- A *convolutional* network applies the same small stencil at every point of a regular grid. It suits images and fields on Cartesian grids, for example in [super-resolution](../flow/superresolution_and_flow_cleansing.md).
- A *graph* network does the same on the edges of an unstructured mesh ([Graph Neural Networks](../neural_networks/graph_neural_networks.md)).
- An *autoencoder* squeezes a field through a narrow layer and restores it. With linear layers it finds the same subspace as [POD](../../numerical/pod/pod_intro.md) (Baldi and Hornik, 1989). See [Flow Feature Extraction](../flow/feature_extraction.md).
- A *recurrent* network carries a memory from one time step to the next ([Flow Dynamics](../flow/flow_dynamics.md)).
- A *neural operator* maps a whole function to another one ([Neural Operators](../neural_networks/neural_operators.md)).

## Related Scripts

- [MLP Regression](../../../scripts/algorithms/mlp_regression/): the two-neuron network, the lift curve, the spoiled trainings and the comparison with classical methods, with hand-written backpropagation and Adam.
- [PINN for a 1D Boundary Layer](../../../scripts/algorithms/pinn_boundary_layer/): trains a physics-informed neural network (PINN) on the steady advection–diffusion problem $\varepsilon u'' - u' = 0$, $u(0) = 0$, $u(1) = 1$, whose solution has a boundary layer of width about $\varepsilon$ at $x = 1$.

## Exercises

**Exercise 1.** A network maps 6 shape parameters through two hidden layers of 64 neurons to the drag coefficient. Another maps them through two hidden layers of 128 neurons to the pressure at 10 000 surface points. How many parameters does each have? Where do most of them sit?

<details>
<summary>Answer</summary>

The first has $7 \times 64 + 65 \times 64 + 65 = 4673$ parameters.

The second has $`7 \times 128 + 129 \times 128 + 129 \times 10\,000 = 1\,307\,408`$. The output layer holds $`99\%`$ of them. Predicting a dozen POD coefficients instead of 10 000 pressures would remove nearly all of these.

</details>

**Exercise 2.** A network with two $\tanh$ neurons has $w = (0.5, -1)$, $b = (0, 0.5)$, $v = (1, 2)$ and $c = 0$. For the sample $x = 1$, $y = 0.5$, find the output, all derivatives of $\ell = \frac{1}{2}(u - y)^2$, and the loss after one step with $\eta = 0.1$.

<details>
<summary>Answer</summary>

Forward: $z = (0.5, -0.5)$, $a = (0.4621, -0.4621)$, $u = -0.4621$ and $\ell = 0.4628$.

Backward: $\delta = -0.9621$. The derivatives of $v$ are $(-0.4446, 0.4446)$ and that of $c$ is $-0.9621$. The slope of both neurons is $1 - 0.4621^2 = 0.7864$, so $\delta_1 = -0.7567$ and $\delta_2 = -1.5133$. Since $x = 1$, these are the derivatives of both $w$ and $b$.

After the step the loss is $0.0174$. It has fallen by a factor of 27.

</details>

**Exercise 3.** What is the size of the first Adam step for a parameter with the gradient $200$, and for one with $0.002$, if $\eta = 10^{-3}$? What would plain gradient descent do?

<details>
<summary>Answer</summary>

In the first step $\hat m = g$ and $\hat s = g^2$, so the step is $`\eta\,g/|g|`$, which is $10^{-3}$ for both. Gradient descent would step by $0.2$ and by $2 \times 10^{-6}$.

This makes Adam tolerant of badly scaled problems. It also means that a parameter which is already almost right is pushed as hard as one that is far off, and that is why the learning rate has to be lowered towards the end.

</details>

**Exercise 4.** A $\tanh$ layer has 64 inputs of variance one and 64 outputs. What standard deviation does Xavier initialization give the weights? If they had the standard deviation 1 instead, which fraction of the neurons would have $|z| > 2$, where the slope is below $0.071$?

<details>
<summary>Answer</summary>

Xavier gives $\sqrt{2/128} = 0.125$, and $z$ then has the variance $64 \times 0.125^2 = 1$. Only $`4.6\%`$ of a normal variable lies beyond two standard deviations.

With weights of standard deviation 1, $z$ has the variance 64 and the standard deviation 8. The limit $2$ is a quarter of a standard deviation, and $`80\%`$ of the neurons are saturated.

</details>

**Exercise 5.** Suppose the sample in the two-neuron example were at $x = 3$ with $y = 0.5$. Find $a_1$, $a_2$ and the derivatives with respect to $w_1$ and $w_2$. What would gradient descent do?

<details>
<summary>Answer</summary>

Now $z = (7, 5)$ and both neurons are on their plateaus: $a_1 = 0.9999983$, $a_2 = 0.9999092$ and $u = 8.9 \times 10^{-5}$. The error is $\delta = -0.4999$, about as large as before.

The slopes are $3.3 \times 10^{-6}$ and $1.8 \times 10^{-4}$. The derivatives are $-5.0 \times 10^{-6}$ for $w_1$ and $2.7 \times 10^{-4}$ for $w_2$. The weights hardly move, although the error is large. Only $v$ and $c$ still learn. They are fitted to this sample by raising the whole curve, which spoils it elsewhere.

</details>

## References

- Goodfellow, I., Bengio, Y., and Courville, A., *Deep Learning*, MIT Press, 2016.
- Cybenko, G., "Approximation by Superpositions of a Sigmoidal Function", *Mathematics of Control, Signals and Systems* 2(4), 303-314, 1989.
- Hornik, K., "Approximation Capabilities of Multilayer Feedforward Networks", *Neural Networks* 4(2), 251-257, 1991.
- Leshno, M., Lin, V. Ya., Pinkus, A., and Schocken, S., "Multilayer Feedforward Networks with a Nonpolynomial Activation Function Can Approximate Any Function", *Neural Networks* 6(6), 861-867, 1993.
- Barron, A. R., "Universal Approximation Bounds for Superpositions of a Sigmoidal Function", *IEEE Transactions on Information Theory* 39(3), 930-945, 1993.
- Kingma, D. P., and Ba, J., "Adam: A Method for Stochastic Optimization", *International Conference on Learning Representations*, 2015.
- Glorot, X., and Bengio, Y., "Understanding the Difficulty of Training Deep Feedforward Neural Networks", *Proceedings of the 13th International Conference on Artificial Intelligence and Statistics*, PMLR 9, 249-256, 2010.
- He, K., Zhang, X., Ren, S., and Sun, J., "Delving Deep into Rectifiers: Surpassing Human-Level Performance on ImageNet Classification", *Proceedings of the IEEE International Conference on Computer Vision*, 1026-1034, 2015.
- Rahaman, N., Baratin, A., Arpit, D., Draxler, F., Lin, M., Hamprecht, F., Bengio, Y., and Courville, A., "On the Spectral Bias of Neural Networks", *Proceedings of the 36th International Conference on Machine Learning*, PMLR 97, 5301-5310, 2019.
- Tancik, M., Srinivasan, P. P., Mildenhall, B., et al., "Fourier Features Let Networks Learn High Frequency Functions in Low Dimensional Domains", *Advances in Neural Information Processing Systems* 33, 2020.
- Baldi, P., and Hornik, K., "Neural Networks and Principal Component Analysis: Learning from Examples without Local Minima", *Neural Networks* 2(1), 53-58, 1989.
