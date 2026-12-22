# MLP Regression

A two-hidden-layer tanh network written in numpy, with hand-coded backpropagation and Adam, learns a lift curve with stall from 60 noisy samples. Further figures follow two neurons through one step of training, spoil the training in three ways, and compare the network with a smoothing spline, a quadratic and kriging.

## Overview

- Evaluates a synthetic lift curve $C_L(\alpha)$ for $\alpha \in [-10^\circ, 25^\circ]$: the thin-airfoil value $2\pi\alpha$ before stall, blended into the flat-plate value $\sin 2\alpha$ around $14^\circ$.
- Draws 80 angles uniformly, adds Gaussian noise of standard deviation 0.03, and holds out 20 samples at random for validation.
- Maps $\alpha$ onto $[-1, 1]$ and standardises $C_L$ with the training mean and standard deviation.
- Builds a 1-32-32-1 network ($\tanh$ hidden layers, linear output, 1153 parameters) with Xavier initialisation.
- Trains full-batch on the mean-squared error with Adam for 2000 epochs, decaying the learning rate exponentially from $10^{-2}$ to $10^{-4}$.
- Prints the final training and validation RMSE in units of $C_L$, and plots predictions at epochs 30, 150 and 2000 together with both error histories.
- Compares the gradient of a 1-2-1 network with forward and central differences for steps from $10^{-13}$ to 1.
- Repeats the training with equal weights, with weights 20 times larger, and with unscaled angles.
- Fits a quadratic, kriging and the network to 15 to 240 samples of a synthetic lift function of three inputs, five times each, and plots the median error on 2000 new points.

## Mathematical Background

### Lift Curve

With the angle $\alpha$ in radians and $\alpha_{\deg}$ in degrees,

```math
C_L(\alpha) = \big(1 - s(\alpha)\big)\, 2\pi\alpha + s(\alpha) \sin 2\alpha,
\qquad
s(\alpha) = \frac{1}{1 + e^{-0.6(\alpha_{\deg} - 14)}} .
```

The blend $s$ switches from attached to separated flow over a few degrees, giving a maximum of about $C_L = 1.1$ near $12^\circ$.

### Network and Backpropagation

The code stores samples as rows. For layer $l$ with input activations $A^{(l-1)} \in \mathbb{R}^{N \times n_{l-1}}$,

```math
Z^{(l)} = A^{(l-1)} W^{(l)} + \mathbf{1}\mathbf{b}^{(l)T},
\qquad
A^{(l)} = \tanh Z^{(l)} \ \text{(hidden)}, \qquad A^{(L)} = Z^{(L)} \ \text{(output)} .
```

For $\mathcal{L} = \frac{1}{N}\sum_i (\hat y_i - y_i)^2$, the output error is $\Delta^{(L)} = 2(\hat{\mathbf{y}} - \mathbf{y})/N$, and going backwards

```math
\frac{\partial \mathcal{L}}{\partial W^{(l)}} = A^{(l-1)T} \Delta^{(l)},
\qquad
\frac{\partial \mathcal{L}}{\partial \mathbf{b}^{(l)}} = \Delta^{(l)T}\mathbf{1},
\qquad
\Delta^{(l-1)} = \big(\Delta^{(l)} W^{(l)T}\big) \odot \big(1 - A^{(l-1)} \odot A^{(l-1)}\big),
```

using $\tanh' = 1 - \tanh^2$.

### Adam

With gradient $\mathbf{g}_k$, $\beta_1 = 0.9$, $\beta_2 = 0.999$ and $\epsilon = 10^{-8}$:

```math
\mathbf{m}_k = \beta_1 \mathbf{m}_{k-1} + (1 - \beta_1)\mathbf{g}_k,
\qquad
\mathbf{v}_k = \beta_2 \mathbf{v}_{k-1} + (1 - \beta_2)\mathbf{g}_k^2,
\qquad
\boldsymbol\theta_k = \boldsymbol\theta_{k-1} - \eta_k \frac{\mathbf{m}_k / (1 - \beta_1^k)}{\sqrt{\mathbf{v}_k / (1 - \beta_2^k)} + \epsilon},
```

with $`\eta_k = 10^{-2}\, (10^{-2})^{(k-1)/1999}`$, so that $\eta$ falls from $10^{-2}$ to $10^{-4}$ over the 2000 epochs. With a constant step of $5 \times 10^{-3}$ instead, the loss in this example shows repeated spikes once it nears its minimum.

## Implementation

- `lift_coefficient(alpha_deg)` evaluates the synthetic lift curve; `make_dataset(seed)` samples it and returns the training and validation sets as column vectors; `scale_alpha` maps angles onto $[-1, 1]$.
- `init_params(layer_sizes, rng)` returns a list of `(W, b)` tuples with Xavier normal weights, $\mathrm{Var}(W) = 2/(n_{\mathrm{in}} + n_{\mathrm{out}})$, and zero biases.
- `forward(params, x)` returns the output and the list of activations; `backward(params, activations, target)` returns the gradient of `mse_loss` for every `(W, b)`.
- `Adam` holds the moment estimates and its `step(params, grads)` returns updated parameters.
- `train(params, x_train, y_train, epochs, lr, lr_final, x_val, y_val, snapshot_epochs)` runs full-batch Adam with exponential learning-rate decay and records both losses after every epoch.
- `fit_lift_curve(seed, epochs)` scales the data, trains the network and converts the loss histories to $C_L^2$ units; `make_figure(result)` draws the two panels.
- `hand_network`, `hand_gradients` and `gradient_check` belong to the two-neuron example, `spoiled_trainings` to the bad set-ups.
- `lift_family` is the function of three inputs; `quadratic_model`, `kriging_model` and `network_model` each return a prediction function, and `compare_with_classical` measures their errors.
- `HIDDEN_LAYERS`, `EPOCHS`, `LEARNING_RATE`, `FINAL_LEARNING_RATE` and `SNAPSHOT_EPOCHS` set the architecture and training. `tests/test_fundamentals_ml.py` checks `backward` against central finite differences for every weight and bias.

## Usage

```bash
python main.py                          # train, print the errors and show the figure
python main.py --no-show --output .     # save the figure as a PNG in the current directory
```

## Output

`mlp_hand_network.png` shows two steps that add up to a bump, and the error of finite-difference checks of its gradient. The central difference is best near $h = 10^{-5}$, where it agrees to eleven digits.

![Two neurons and their sum, and the error of finite-difference gradients](mlp_hand_network.png)

In `mlp_regression.png` the network finds the trend first and the stall peak last. The final training RMSE is 0.0231, below the noise of 0.03, and the validation RMSE is 0.0382, so the network has begun to fit the noise.

![Prediction of the lift curve at three epochs, and training and validation error](mlp_regression.png)

`mlp_spoiled_training.png` repeats the training with bad set-ups. The training RMSE is 0.146 with equal weights, 0.064 with weights 20 times larger (and wild swings between the samples), and 0.044 with the angle in degrees.

![Training histories and results of four set-ups](mlp_spoiled_training.png)

In `mlp_versus_classical.png`, five networks and a spline part company outside the data. With three inputs, kriging has the smallest error for 15 and 30 runs, the network from 60 runs on. The numbers belong to this synthetic function.

![Behaviour outside the data, and errors against the number of runs](mlp_versus_classical.png)

| Runs | Quadratic | Kriging | Network |
| --- | --- | --- | --- |
| 15 | 0.282 | 0.180 | 0.248 |
| 30 | 0.188 | 0.090 | 0.104 |
| 60 | 0.161 | 0.041 | 0.038 |
| 120 | 0.156 | 0.028 | 0.024 |
| 240 | 0.151 | 0.019 | 0.014 |

## Related Notes

- [Neural Networks](../../../notes/machine_learning/fundamentals/neural_networks.md)
- [Training and Validation](../../../notes/machine_learning/fundamentals/training_and_validation.md)
