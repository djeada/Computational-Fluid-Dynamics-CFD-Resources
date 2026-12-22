# Neural Operators

An ordinary network maps a few numbers to a few numbers. But the question in fluid mechanics is often of another kind: here is the velocity at time zero, *all of it*; what will it be at time $T$? Here is the shape of a heat source; what is the temperature? The input is a function and so is the output.

A map from functions to functions is called an *operator*. A flow solver is one. A *neural operator* tries to learn it from examples that a solver has produced, and then gives the answer for a new input directly.

Of course one can store both functions on a grid and train an ordinary network on the lists of values. Such a network is tied to its grid. Trained on 64 points, it cannot even read an input on 128. A neural operator learns something that belongs to the functions and not to the grid. In one simple case we can see by hand how this is possible.

## An Operator with One Number per Wave

Consider the equation

$$
-\nu u'' + u = f
$$

on an interval of length 1 with periodic ends. A given $f$ is smoothed by diffusion into $u$. If $f$ is a wave, $\sin(2\pi kx)$, then $u$ is the same wave with a smaller amplitude. Inserting it gives the factor

$$
m(k) = \frac{1}{1 + \nu(2\pi k)^2}
$$

Any $f$ is a sum of such waves. So the whole operator consists of one number per wave: take $f$ apart, multiply each wave by its $m(k)$, and add them up again.

**Example.** On four points let $f = (1, 2, 1, 0)$. This is $1 + \sin(2\pi x)$, the constant wave with amplitude 1 and the first wave with amplitude 1. With $\nu = 0.01$ we have $m(0) = 1$ and $m(1) = 0.717$. So $u = 1 + 0.717\sin(2\pi x)$, or $(1, 1.717, 1, 0.283)$ on the four points.

Now suppose that we do not know the equation but have seen this pair $f$, $u$. Taking both apart and dividing gives back the numbers $1$ and $0.717$. We have learned the operator for the first two waves from one example. And we can use it on eight points, or on a thousand, because $0.717$ belongs to the wave and not to a grid point. At $x = \frac{1}{8}$ the answer is $1 + 0.717 \times 0.707 = 1.507$, though no data point was ever there.

With several noisy pairs, the number for each wave is found by least squares. The figure does this with 200 pairs on 64 points.

![Learned factors for each wave, a prediction on a finer grid, and errors for different numbers of waves and grids](../../../scripts/algorithms/fourier_neural_operator_1d/fourier_neural_operator_1d.png)

On the left, the learned factors lie on the exact curve. In the middle, they are applied to a new $f$ on a finer grid. On the right, look at how the curves run: they are flat. The error is the same on 128 and on 2048 points. It depends on the number $K$ of waves that were kept, from $8.5 \times 10^{-2}$ for $K = 4$ to $3.4 \times 10^{-4}$ for $K = 31$.

This is what the often quoted *resolution invariance* means, and also what it does not mean. A finer grid does no harm, and it brings no new information either. The waves beyond $K$ were not learned, and no grid will show them.

## Making It Nonlinear

The equation above is linear, and the flow equations are not. Take Burgers' equation, the simplest model of a flow that steepens:

$$
u_t + uu_x = \nu u_{xx}
$$

Start with a single wave, $u = \sin(\kappa x)$. The nonlinear term is $uu_x = \kappa\sin(\kappa x)\cos(\kappa x) = \frac{\kappa}{2}\sin(2\kappa x)$, a wave of *half the length*. A layer that multiplies each wave by a number can never do this. What is not in the input will not be in the output.

The *Fourier neural operator* (Li et al., 2021) therefore puts an activation behind the multiplication and stacks several such layers. The function first gets several channels $\mathbf{v}(x)$ by multiplying it with a few learned numbers. Each layer then computes

```math
\mathbf{v} \leftarrow
\sigma\Big(\mathcal{F}^{-1}\big[R_k\,\mathcal{F}\mathbf{v}\big] + W\mathbf{v} +
\mathbf{b}\Big)
```

Here $\mathcal{F}$ is the Fourier transform. For each wave $k \le K$ there is a small complex matrix $R_k$ that mixes the channels, and the higher waves are dropped. The second term with the matrix $W$ acts at each point by itself and keeps the fine detail that the first has thrown away. The activation $\sigma$, applied at each point, produces new waves, as $uu_x$ does. At the end the channels are combined into the output.

All learned numbers belong to waves or to channels. None belongs to a grid point.

With the fast Fourier transform a layer costs about $n\log n$ operations for $n$ points, and every point influences every other in a single layer. A [graph network](graph_neural_networks.md) needs many layers for that. In return, the transform wants a regular grid on a box and a periodic function. Walls, boundary layers and car bodies have to be mapped onto a box or embedded in one.

### Does It Work?

We train such a network, with three layers, 12 channels and 16 waves, on 400 solutions of Burgers' equation with $\nu = 0.01$ on a unit interval. The inputs are random sums of the first four waves. The output is the state at time $0.3$. By then many of the waves have steepened into fronts.

![The steepest of 100 new cases as computed by a solver, a linear layer and a neural operator, and errors against the amplitude of the input](../../../scripts/algorithms/fourier_neural_operator_1d/fno_burgers.png)

The left panel shows the steepest of a hundred new cases. The linear layer (red) gives a smooth wave in roughly the right place. The neural operator (orange) finds the front, with a small overshoot at the top. Its mean relative error over all hundred cases is $`3.2\%`$, against $`53\%`$ for the linear layer. On 128 and 256 points it is again $`3.2\%`$, without new training.

The right panel changes the question. The inputs have the same form as in training but a different amplitude. For waves twice as strong, the error of the network rises to $`15\%`$, for three times as strong to $`29\%`$. Stronger waves steepen earlier, and the network has not seen this. It gives no sign that anything is wrong.

Then there is the blue line. It is the ordinary solver on the same 64 points, and its error stays below $`2\%`$ throughout.

### The Coarse Solver Is a Tough Opponent

Li et al. (2021) report that their network was up to three orders of magnitude faster than the solver. Such numbers are quoted often, and one should always ask: faster than which solver? The fair opponent is not the accurate solver that made the training data. It is one that is just as inaccurate as the network.

In our example, the solver on 32 points has an error of $`3.0\%`$, about the same as the network. For a hundred cases both take between 5 and 10 milliseconds on our computer, so there is hardly an advantage. And the solver needs no training data, holds for any amplitude and viscosity, and conserves the mean of $u$ to rounding error, while the network misses it by up to $0.009$.

One should not conclude too much from a problem in one dimension that is solved in a hundred time steps. In three dimensions, a solver that has to be stable and to resolve a wall takes many more steps, and the network needs one. There the gain can be large. But the comparison should be made in this way: same error, same hardware, training data included.

## A Sum of Fixed Shapes

The second well-known design, the *DeepONet* of Lu et al. (2021), separates two questions. *How much of each shape?* depends on the input function $a$, given by its values at $m$ fixed points. *What are the shapes?* depends on the position $y$ of the output. There is one network for each:

```math
u(y) = \sum_{k=1}^pb_k\big(a(x_1), \dots, a(x_m)\big)\, t_k(y)
```

The idea rests on a theorem of Chen and Chen (1995), who proved that sums of this form can approximate any continuous operator. The output can be evaluated at any point, and no regular grid is needed.

Written like this, it looks familiar. The $t_k$ are basis functions and the $b_k$ their coefficients, as in [POD](../../numerical/pod/pod_intro.md). One may in fact use POD modes as the $t_k$ (Lu et al., 2022). The shapes are fixed once the training is over, and only their amounts depend on the input.

This has a consequence that no training can remove. Suppose that the solutions are fronts at different positions. How many fixed shapes are needed to build them all?

![Best possible error of a sum of fixed functions for moving fronts of three widths](../../../scripts/algorithms/fourier_neural_operator_1d/fno_fixed_basis.png)

The figure gives the best possible answer, computed from the singular values of 500 fronts. For a broad front, 4 functions bring the error to $`1\%`$. For a front four times sharper it takes 12, and for one another four times sharper 35. A shock that moves is the worst case for any sum of fixed shapes. The same fact limits [reduced-order models](../../numerical/rom/rom.md). The Fourier operator is not bound by it, because its nonlinearity acts on the function itself.

## Training Data

The examples come from a solver, and producing them is most of the cost. How many are needed? For Burgers' equation we trained once more on 50 cases instead of 400, with the same number of steps. The error was $`8.6\%`$ instead of $`3.2\%`$. This improvement took eight times the data. The solver gets from $`15\%`$ to $`3\%`$ by going from 16 to 32 points.

More important than the number is the choice of inputs. The network learns the operator for the kind of functions it is shown. Our examples contain four waves of a certain strength. Whether it also holds for eight waves, or for a step, has to be tested, and the result is usually bad. If the purpose is a design study, the training inputs should look like designs.

An operator can also be trained for a short time step and applied repeatedly. Then errors build up as in any time stepping, without the stability analysis that a scheme has ([Step after Step](graph_neural_networks.md#step-after-step)).

## When to Use Which

If the input can be described by a few numbers, there is no need for an operator. Kriging or a small network on these numbers is simpler ([Neural-Network Surrogates](intro.md)). If only one problem has to be solved, a solver does it. A [PINN](pinns.md) solves one problem at a time as well, but without examples.

An operator makes sense when the input is really a function, such as an inflow profile, a terrain, or an initial state, when the answer is needed for thousands of such inputs, and when an error of a few percent is acceptable. Weather forecasting is of this kind: the same box, a regular grid, decades of data, a new input every few hours.

## Related Scripts

- [Fourier Neural Operator in 1D](../../../scripts/algorithms/fourier_neural_operator_1d/): the linear layer fitted by least squares, the nonlinear operator for Burgers' equation with hand-written gradients, and the limit of fixed shapes.

## Exercises

**Exercise 1.** For $\nu = 0.01$, compute the factor $m(k)$ for $k = 1$, 4 and 16. The data for $u$ contain noise of the same strength in all waves. For which waves will the factor be learned worst, and how much does it matter?

<details>
<summary>Answer</summary>

$m(1) = 0.717$, $m(4) = 0.137$ and $m(16) = 0.0098$.

Of wave 16 less than $`1\%`$ survives, and it drowns in the noise first. The script finds a largest relative error of the factors of $10^{-4}$ for $K = 4$, $7 \times 10^{-3}$ for $K = 16$ and $0.1$ for $K = 31$. It matters little, because these waves contribute little to $u$. The total error still falls when they are included.

</details>

**Exercise 2.** A Fourier layer has 32 channels and keeps 16 waves. How many real numbers are in the matrices $R_k$, and how many in $W$ and $\mathbf{b}$? How does this change if the grid is refined from 64 to 4096 points?

<details>
<summary>Answer</summary>

$R$ has $`16 \times 32 \times 32 = 16\,384`$ complex or $`32\,768`$ real numbers, $W$ and $\mathbf{b}$ together 1056. Nothing changes with the grid.

The work grows, though. The transform of one channel takes about $n\log_2n$ operations, $384$ for 64 points and $`49\,152`$ for 4096. A direct summation over all pairs of points would take $n^2$, which is 341 times more at 4096 points.

</details>

**Exercise 3.** Fit a full $64 \times 64$ matrix $A$ to pairs $f$, $u$ on 64 points instead. Why must $A$ have the same entries along each diagonal? How many independent numbers does it contain, compared with its $4096$ entries, and why can it not be used on 128 points?

<details>
<summary>Answer</summary>

If $f$ is shifted by one point, $u$ is shifted by one point. So the entry $A_{ij}$ depends only on $i - j$, and one row determines the matrix: 64 numbers, and because of the symmetry $m(k) = m(-k)$ only 33. The unconstrained fit does not know this and needs at least 64 examples to find out.

Its rows and columns are grid points. A list of 128 values does not fit.

</details>

**Exercise 4.** Show that a DeepONet can represent the smoothing operator exactly, if $f$ contains only waves up to $K$. How many shapes $p$ does it need?

<details>
<summary>Answer</summary>

Take as shapes $1$, $\cos(2\pi ky)$ and $\sin(2\pi ky)$ for $k = 1, \dots, K$, so $p = 2K + 1$. The amount of each shape is the amplitude of that wave in $f$ times $m(k)$. The amplitudes follow from the values of $f$ at $2K + 1$ equally spaced points by the discrete Fourier transform, which is linear.

The operator is easy for fixed shapes because diffusion does not move anything. If the equation were $u_t + cu_x = 0$ with a speed $c$ that depends on the input, the amounts would become nonlinear functions of the input, but the same $2K + 1$ waves would still do for smooth functions. Sharp fronts need a large $K$.

</details>

**Exercise 5.** In Burgers' equation, multiply the initial state by 2. By which factor does the strength of the newly created wave $\sin(2\kappa x)$ grow in the first moments? Which property of the linear layer makes it fail here even if it had a factor for this wave?

<details>
<summary>Answer</summary>

It is created at the rate $\frac{\kappa}{2}A^2$ for an input of amplitude $A$, so it grows by a factor of 4.

A linear layer doubles its output when the input is doubled. It can be right for one amplitude at most. This is why its error in the figure grows with the amplitude, and why a nonlinear network also has to be shown the amplitudes it will meet.

</details>

## References

- Chen, T., and Chen, H. "Universal approximation to nonlinear operators by neural networks with arbitrary activation functions and its application to dynamical systems." *IEEE Transactions on Neural Networks* 6(4), 911–917, 1995.
- Lu, L., Jin, P., Pang, G., Zhang, Z., and Karniadakis, G. E. "Learning nonlinear operators via DeepONet based on the universal approximation theorem of operators." *Nature Machine Intelligence* 3, 218–229, 2021.
- Li, Z., Kovachki, N., Azizzadenesheli, K., Liu, B., Bhattacharya, K., Stuart, A., and Anandkumar, A. "Fourier neural operator for parametric partial differential equations." *International Conference on Learning Representations (ICLR)*, 2021.
- Kovachki, N., Li, Z., Liu, B., Azizzadenesheli, K., Bhattacharya, K., Stuart, A., and Anandkumar, A. "Neural operator: Learning maps between function spaces with applications to PDEs." *Journal of Machine Learning Research* 24(89), 1–97, 2023.
- Li, Z., Kovachki, N., Azizzadenesheli, K., Liu, B., Bhattacharya, K., Stuart, A., and Anandkumar, A. "Neural operator: Graph kernel network for partial differential equations." arXiv:2003.03485, 2020.
- Lu, L., Meng, X., Cai, S., Mao, Z., Goswami, S., Zhang, Z., and Karniadakis, G. E. "A comprehensive and fair comparison of two neural operators (with practical extensions) based on FAIR data." *Computer Methods in Applied Mechanics and Engineering* 393, 114778, 2022.
- Karniadakis, G. E., Kevrekidis, I. G., Lu, L., Perdikaris, P., Wang, S., and Yang, L. "Physics-informed machine learning." *Nature Reviews Physics* 3, 422–440, 2021.
