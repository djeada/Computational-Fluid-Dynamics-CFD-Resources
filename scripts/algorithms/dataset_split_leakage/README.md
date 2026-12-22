# Dataset Split Leakage

This script shows three ways in which a dataset gives a wrong impression of a drag model: test rows drawn at random from designs that are also in the training set, noisy test labels, and lost simulations. The drag function is synthetic, with eight shape parameters and a yaw angle.

## Overview

- Samples 60 designs at 11 yaw angles and holds out either 20% of the rows or 20% of the designs, 20 times.
- Compares both with the error on 200 new designs.
- Draws learning curves from 25 to 1600 designs with a label noise of 2 counts, tested against noisy and against exact labels.
- Removes the 20% of designs with the highest drag from 200 training designs.

## Mathematical Background

The model is kernel ridge regression with a Gaussian kernel around the training mean, $`\hat y(\mathbf{x}) = \bar y + \mathbf{k}(\mathbf{x})^T(\mathbf{K} + \alpha\mathbf{I})^{-1}(\mathbf{y} - \bar y)`$. With noisy labels $\alpha$ is the ratio of noise variance to signal variance.

If the model has the true error $e$ and the test labels have independent noise $\sigma$, the measured error is $\sqrt{e^2 + \sigma^2}$, which never falls below $\sigma$.

## Implementation

- `drag(shape, yaw)` is the synthetic function, in counts of 0.001.
- `fit_predict` fits the model and evaluates it.
- `split_study`, `learning_curve` and `lost_runs_study` make the three tests.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures as PNGs in the current directory
```

## Output

![Errors for two splits, learning curves, and errors after losing the high-drag designs](dataset_split_leakage.png)

| Held out | RMS error \[counts\] |
| --- | --- |
| random rows | 0.09 |
| whole designs | 2.84 |
| new designs | 3.12 |

With 1600 designs the error is 2.35 counts against noisy labels and 1.27 against exact ones. Without the high-drag designs, the error for such designs rises from 1.39 to 2.33 counts.

## Related Notes

- [Design of Experiments and Dataset Construction](../../../notes/machine_learning/automotive_aerodynamics/datasets.md)
- [Training and Evaluating Surrogates Across Vehicle Designs](../../../notes/machine_learning/automotive_aerodynamics/model_training.md)
