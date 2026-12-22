# Physics-Informed Neural Networks

Smoke curls around a cylinder, and a camera films it. The film shows where the smoke is. It does not show velocity or pressure. But the smoke is carried by the flow, and the flow obeys the Navier–Stokes equations. There cannot be many flows that move the smoke in just this way. Can we find them?

A *physics-informed neural network* (PINN) approaches such a problem by asking for everything at once. The unknown field is written as a neural network. The network is trained to agree with the measurements where there are any, and to satisfy the equation everywhere else. Raissi et al. (2020) treated the problem of the smoke in this way.

The same method can solve an equation without any data, as a replacement for a solver. This is how it is usually introduced, and it is where it does worst. We shall look at both uses, first on an equation that one can solve on paper.

## An Equation as a Fitting Problem

Consider advection and diffusion between two walls, the simplest model of a boundary layer:

$$
\varepsilon u'' - u' = 0,
\qquad u(0) = 0, \quad u(1) = 1,
\qquad \text{with the solution}\quad
u = \frac{e^{x/\varepsilon} - 1}{e^{1/\varepsilon} - 1}
$$

The number $\varepsilon$ compares diffusion with advection. When it is small, $u$ is nearly zero until just before $x = 1$ and then rises within a layer of thickness $\varepsilon$.

We guess a formula with free parameters, insert it into the equation, and call what is left the *residual* $r(x)$. For the true solution it is zero. For our guess we make it as small as we can.

**Example.** Let $\varepsilon = \frac{1}{2}$ and take the formula $`u = x + a\,x(1 - x)`$, which satisfies both boundary conditions for any $a$. Then $u' = 1 + a(1 - 2x)$, $u'' = -2a$ and

$$
r(x) = -a - 1 - a(1 - 2x) = -1 - 2a(1 - x)
$$

We check the equation at two points, $x = \frac{1}{4}$ and $x = \frac{3}{4}$. There $r = -1 - 1.5a$ and $r = -1 - 0.5a$. The sum of their squares is smallest where its derivative $1.5(1 + 1.5a) + 0.5(1 + 0.5a) = 2 + 2.5a$ vanishes, so $a = -0.8$. In the middle this gives $u = 0.300$. The exact value is $0.269$.

This is the whole method, in miniature. The points where the residual is evaluated are the *collocation points*. A network takes the place of the formula, and gradient descent takes the place of solving for $a$.

## With a Network

For a network with one hidden layer, the derivatives with respect to $x$ can be written down. With $t_j = \tanh(w_jx + b_j)$,

```math
u = \sum_jv_jt_j + c,
\qquad u' = \sum_jv_jw_j(1 - t_j^2),
\qquad u'' = -2\sum_jv_jw_j^2\, t_j(1 - t_j^2)
```

These are exact derivatives of the network, not differences. For deeper networks a program applies the chain rule automatically. The activation must be smooth: for ReLU $u''$ is zero, and diffusion would disappear from the equation.

The boundary conditions either enter through the formula, as in the example, or they are added to the loss. With $N$ collocation points $x_k$,

$$
\mathcal{L} = \frac{1}{N}\sum_{k=1}^Nr(x_k)^2 +
\lambda\left[u(0)^2 + \big(u(1) - 1\big)^2\right]
$$

If there are measurements, their squared errors are a third term. The weight $\lambda$ is a nuisance. The terms have different units and sizes, and if one dominates, the others are ignored. Wang et al. (2021) analyse this and adapt the weights during training. Making the equation dimensionless first is the cheapest remedy.

## The Wrong Solution with the Smallest Loss

A network with ten neurons and 50 equally spaced collocation points is trained for three values of $\varepsilon$. The method is Levenberg–Marquardt, which suits small least-squares problems much better than gradient descent.

![Trained networks for three layer thicknesses, their residuals between the collocation points, and the loss during training](../../../scripts/algorithms/pinn_boundary_layer/pinn_boundary_layer.png)

For $\varepsilon = 0.1$ and $0.02$ the network lies on the exact curve (top left). The largest errors are $1.2 \times 10^{-6}$ and $5 \times 10^{-4}$. For $\varepsilon = 0.01$ it is completely wrong (top right). The network jumps to 1 right at the start and stays there.

Now look at the loss (bottom right). The wrong solution has the *smallest* loss of the three, $2.5 \times 10^{-11}$. How is this possible? A constant satisfies the equation exactly. The boundary conditions hold as well, since the network is $0$ at $x = 0$ and $1$ at $x = 1$. The only place where the equation is violated is the jump, and the network has put it between the first two collocation points, where nobody looks. The residual on a fine grid (bottom left) reaches 400 there.

Nothing has gone wrong in the training. It has found an excellent solution of the problem that we posed. The problem was posed badly.

This has a practical consequence. A small loss proves nothing. The residual has to be checked on many other points after training.

### What Helps

The points must resolve the layer. With 200 points the spacing is half of $\varepsilon$, and four of five random starts give errors below $4 \times 10^{-4}$. The fifth still fails, with an error of $0.6$.

One would think that 50 points are enough if they are crowded into the layer, as in a mesh. All five starts failed. The points near $x = 1$ are now dense, but the gaps elsewhere have become wider, and the network simply jumps there. For a mesh, a coarse region without gradients is harmless. For a network, it is a place to hide.

Adding points where the residual peaks sounds better. In a simple version, with ten new points in each of five rounds, one start in five succeeded. In the others new jumps appeared in other gaps.

What worked for all five was to go slowly: train for $\varepsilon = 0.1$, use the weights as the start for $0.05$, and so on down to $0.01$. The errors were between $2 \times 10^{-4}$ and $7 \times 10^{-3}$. The network then never has a reason to jump. Krishnapriyan et al. (2021) report the same for other equations. They, too, find that the failures come from the optimization and not from networks that are too small, and that raising the difficulty gradually helps.

## Against Finite Differences

![Largest error of central differences and of networks from five random starts, against the number of points](../../../scripts/algorithms/pinn_boundary_layer/pinn_versus_differences.png)

Both methods solve the case $\varepsilon = 0.01$ on the same number of points. The blue line falls by a factor of 4 whenever the number of points is doubled. It does so every time, and the theory says that it must. The crosses are five random starts of the network. Some of them are a hundred times better than the differences on the same points. A network is a smooth function, and when it fits, it fits very well. Others are entirely wrong, even with 400 points. More points do not help them in a predictable way.

On our computer the difference solution on 50 points takes about 15 microseconds and the training $0.13$ seconds, some nine thousand times longer.

This is one equation in one dimension. Grossmann et al. (2024) compare the methods for several equations in up to three dimensions. They come to the same conclusion: in solution time and accuracy the networks did not outperform the finite element method.

### A Real Boundary Layer

The equation of Blasius for the laminar layer on a flat plate is

$$
f''' + \tfrac{1}{2}ff'' = 0,
\qquad f(0) = f'(0) = 0,
\qquad f' \to 1
$$

where $f'$ is the velocity relative to the outer flow and $f''(0)$ gives the wall friction ([Boundary Layers](../../fluid_mechanics/viscous_flow/boundary_layers.md)). The solution is smooth, with no thin region in the variable $\eta$, so it should suit the network.

![Velocity and shear of the Blasius layer from the network and by direct integration, and their difference](../../../scripts/algorithms/pinn_boundary_layer/pinn_blasius.png)

It does. With 60 points the network gives $f''(0) = 0.332061$, where the accurate value is $0.332057$. The difference is about one part in $10^5$. The third derivative and the nonlinearity required no new ideas, only a new residual. This simplicity is a real advantage of the method.

But the [classical solution](../../../scripts/algorithms/blasius_falkner_skan/) marches from the wall, corrects $f''(0)$ until $f' \to 1$, and has more digits, without training. For the flat plate even one integration is enough, followed by a change of scale. We used this for the figure. The network needed a thousand evaluations of all points.

## Where It Earns Its Place

Now turn the problem around. We measure $u$ at 51 points, with an error of $0.01$, and want to know $\varepsilon$, a viscosity.

The direct way is to form $u'$ and $u''$ by differences of the data and to choose the $\varepsilon$ that satisfies the equation best. This fails. The second difference divides by $h^2 = 0.0004$, and the noise of $0.01$ becomes an error of $\sqrt{6} \times 0.01/0.0004 = 61$ in $u''$.

The network does not differentiate the data. It is a smooth curve that passes near the points and satisfies the equation, and $\varepsilon$ is one more parameter to be trained.

![Noisy measurements and the network's curve, and estimates of the diffusivity from twenty data sets by three methods](../../../scripts/algorithms/pinn_boundary_layer/pinn_inverse.png)

The true value is $0.05$. For twenty independent sets of data, the differences (red) give $0.022 \pm 0.004$, less than half of the truth. The network gives $0.0501 \pm 0.0007$. One more trainable number is all it takes.

There is a third method in the figure. It runs the ordinary finite-difference solver for a trial value of $\varepsilon$, compares with the data, and improves $\varepsilon$. It gives $0.0500 \pm 0.0006$ and is as good as the network. For a single unknown number this is what one should do.

The balance changes when the unknown is not a number but a field, or when the boundary conditions are not known. A solver cannot even start without them. The network does not mind: it uses the equation where it holds and the data where they exist. The film of the smoke is a problem of this kind.

One warning remains. If the data contain no information about a parameter, the network returns a value all the same. A viscosity cannot be found from a region without shear.

## The Navier–Stokes Equations

For plane incompressible flow the network has the inputs $x$, $y$, $t$ and the outputs $u$, $v$, $p$. The residuals of continuity and of both momentum equations go into the loss. The pressure appears only through its gradient, so its level is arbitrary unless one value is prescribed.

Continuity can be satisfied exactly. If the network returns a stream function $\psi$ instead of $u$ and $v$, and we set $u = \partial\psi/\partial y$ and $v = -\partial\psi/\partial x$, then the divergence is zero for any weights. The price is a third derivative in the viscous term.

The difficulties of the one-dimensional example return in a stronger form. At a high Reynolds number the layers are thin and there are more places to hide. Networks learn slow variations first ([Neural Networks](../fundamentals/neural_networks.md)), and layers and small vortices come late or never. In unsteady problems, the network tries to satisfy the equation at late times before it has got the early times right. Wang et al. (2024) therefore switch on the later times only when the earlier ones are solved. And turbulence still needs either all scales or a model. The equation in the loss does not change that.

So the rough rule is this. If the geometry, the equation and the boundary conditions are known, use a solver. If something is missing and there are measurements instead, a PINN is worth trying, along with the classical adjoint and least-squares methods for such problems. If the same equation has to be solved for many inputs, see [Neural Operators](neural_operators.md).

## Related Scripts

- [PINN for a 1D Boundary Layer](../../../scripts/algorithms/pinn_boundary_layer/): all the experiments of this note, with exact derivatives of the network.
- [Blasius and Falkner–Skan](../../../scripts/algorithms/blasius_falkner_skan/): the classical solution for comparison.

## Exercises

**Exercise 1.** Repeat the one-parameter example with a single collocation point at $x = \frac{1}{2}$. What are $a$ and $u(\frac{1}{2})$? What happens if the point is placed at $x = 1$?

<details>
<summary>Answer</summary>

At $x = \frac{1}{2}$ the residual is $-1 - a$, so $a = -1$ and $u = 0.25$. The exact value is $0.269$. With one point this is even better than with two, which is luck.

At $x = 1$ the residual is $-1$ for every $a$. The point says nothing about the parameter. In a network, too, points can be useless, and nothing warns us.

</details>

**Exercise 2.** For $\varepsilon = 0.01$, where does the exact solution reach $0.01$? How many of 50 equally spaced points lie between there and $x = 1$? How many intervals are needed on $[0, 1]$ to have ten in this region?

<details>
<summary>Answer</summary>

With $u \approx e^{(x - 1)/\varepsilon}$ the point is $x = 1 + 0.01\ln0.01 = 0.954$, so the region is $0.046$ wide.

The spacing is $1/49 = 0.0204$, and the points $0.959$, $0.980$ and $1$ lie inside. Ten intervals need a spacing of $0.0046$, which makes 218 intervals.

</details>

**Exercise 3.** Compute $u'(0)$ and $u''(0)$ for the network $u = 1.5\tanh(2x + 0.5)$.

<details>
<summary>Answer</summary>

$t = \tanh0.5 = 0.4621$ and $1 - t^2 = 0.7864$. So $u' = 1.5 \times 2 \times 0.7864 = 2.359$ and $u'' = -2 \times 1.5 \times 4 \times 0.4621 \times 0.7864 = -4.361$.

</details>

**Exercise 4.** Derive the estimate of $\varepsilon$ from known $u'$ and $u''$ at all points by least squares. Why does noise make it too small, and not just uncertain?

<details>
<summary>Answer</summary>

Minimizing $\sum(\varepsilon u'' - u')^2$ gives $\varepsilon = \sum u'u''/\sum(u'')^2$.

Noise in $u''$ has random signs. In the numerator its products average out. In the denominator it is squared and always adds. So the denominator is too large and the estimate too small. Taking more data sets does not remove this bias.

</details>

**Exercise 5.** The equation $u_t + \beta u_x = 0$ with periodic boundaries has the initial state $u(x, 0) = \sin x$. Show that $u = 0$ has zero residual. How would you make sure that a PINN does not find something like it at late times?

<details>
<summary>Answer</summary>

Both derivatives of a constant vanish. If the network follows the initial state for a short time and then decays to zero, only the transition violates the equation. If the transition is short, few points notice.

One can build in the initial condition, $`u = \sin x + t\,N(x, t)`$ with a network $N$. This alone does not prevent the decay. Training in short time windows, each starting from the end of the last one, does, and so does weighting early times more strongly. This is the time-dependent form of the jump in the text.

</details>

## References

- Lagaris, I. E., Likas, A., and Fotiadis, D. I. "Artificial neural networks for solving ordinary and partial differential equations." *IEEE Transactions on Neural Networks* 9(5), 987–1000, 1998.
- Raissi, M., Perdikaris, P., and Karniadakis, G. E. "Physics-informed neural networks: A deep learning framework for solving forward and inverse problems involving nonlinear partial differential equations." *Journal of Computational Physics* 378, 686–707, 2019.
- Raissi, M., Yazdani, A., and Karniadakis, G. E. "Hidden fluid mechanics: Learning velocity and pressure fields from flow visualizations." *Science* 367(6481), 1026–1030, 2020.
- Karniadakis, G. E., Kevrekidis, I. G., Lu, L., Perdikaris, P., Wang, S., and Yang, L. "Physics-informed machine learning." *Nature Reviews Physics* 3, 422–440, 2021.
- Wang, S., Teng, Y., and Perdikaris, P. "Understanding and mitigating gradient flow pathologies in physics-informed neural networks." *SIAM Journal on Scientific Computing* 43(5), A3055–A3081, 2021.
- Krishnapriyan, A. S., Gholami, A., Zhe, S., Kirby, R. M., and Mahoney, M. W. "Characterizing possible failure modes in physics-informed neural networks." *Advances in Neural Information Processing Systems* 34, 2021.
- Wang, S., Sankaran, S., and Perdikaris, P. "Respecting causality for training physics-informed neural networks." *Computer Methods in Applied Mechanics and Engineering* 421, 116813, 2024.
- Sukumar, N., and Srivastava, A. "Exact imposition of boundary conditions with distance functions in physics-informed deep neural networks." *Computer Methods in Applied Mechanics and Engineering* 389, 114333, 2022.
- Cuomo, S., Di Cola, V. S., Giampaolo, F., Rozza, G., Raissi, M., and Piccialli, F. "Scientific machine learning through physics-informed neural networks: Where we are and what's next." *Journal of Scientific Computing* 92, 88, 2022.
- Grossmann, T. G., Komorowska, U. J., Latz, J., and Schönlieb, C.-B. "Can physics-informed neural networks beat the finite element method?" *IMA Journal of Applied Mathematics* 89(1), 143–174, 2024.
