# Output Data: CFD Results as Machine-Learning Targets

A finished simulation of a car fills a hundred gigabytes. Somewhere in it is the number that the project manager wants, the drag. In between lie the pressures that explain it and the velocities that caused them.

What should a model learn from: the number, the pressures or the velocities? And how exact are they? This note goes through the three kinds of output, shows how the drag is put together from the pressures and why it is so sensitive, and gives each label an error bar. How the simulations themselves are made reliable is in [Generating CFD Training Data](generating_cfd_datasets.md).

## Three Kinds of Output

| Output | Size per car | Good for | Hidden trouble |
| --- | --- | --- | --- |
| coefficients $C_d$, $C_l$ | a few numbers | ranking designs | say nothing about the cause |
| fields on the surface, $C_p$ and $\boldsymbol\tau_w$ | $10^5$ to $10^7$ faces | finding where the drag arises | small errors add up in the integral |
| fields in the volume | $10^7$ to $10^8$ cells | wakes, noise, further analysis | most of it is undisturbed air |

A single number per car is the hardest to learn *from*. A hundred cars give a hundred labels. If the model predicts the pressure on the whole surface instead, each car gives thousands of related values, and they show where one car differs from the next. The price is that the drag must then be recovered from the field.

## From Pressure to Drag

The pressure coefficient is $C_p = (p - p_\infty)/q$ with the dynamic pressure $q = \tfrac12\rho U^2$. A face with the area $A_i$ and the outward normal $`\mathbf{n}_i`$ is pushed inward, so its share of the drag coefficient is $`-C_{p,i}\,n_{x,i}A_i/A`$, where $A$ is the frontal area and $x$ points downstream. With the friction added,

```math
C_d = \frac1A\sum_i\left(-C_{p,i}\, n_{x,i} + C_{f,x,i}\right)A_i
```

**Example.** Cut a car into four parts, with $A = 2.2$ m² and the areas projected onto the $x$ axis:

| Part | $n_xA_i$ \[m²\] | mean $C_p$ | contribution to $C_d$ |
| --- | --- | --- | --- |
| front | $-1.4$ | $+0.30$ | $+0.191$ |
| bonnet and windscreen | $-0.8$ | $-0.10$ | $-0.036$ |
| rear window | $+0.7$ | $-0.15$ | $+0.048$ |
| tail | $+1.5$ | $-0.12$ | $+0.082$ |

The values are invented but typical in size. The projected areas add up to zero, as they must for a closed body. The sum is $0.284$, and friction and other parts come on top.

Two lessons are in this table. First, the contributions have both signs, and the sum is smaller than its largest terms. Second, the tail decides. If its $C_p$ is wrong by $0.01$, the drag changes by $0.01 \times 1.5/2.2 = 0.0068$, or 7 counts. An error of $0.01$ in $C_p$ is invisible in a colour plot.

### Errors That Cancel, and Errors That Do Not

Suppose a model predicts $C_p$ with an error of $0.02$ on each of 10,000 equal faces of the tail. If the errors are independent, their mean is $0.02/\sqrt{10{,}000} = 0.0002$, and the drag changes by $0.1$ counts. If all have the same sign, the drag changes by 14 counts. The mean squared error is identical.

![Pressure along the centre line of a mock experiment and a mock simulation](../../../scripts/plots/mean_pressure_coefficient/mean_pressure_coefficient.png)

The figure, with invented data, shows both kinds. Along most of the car the orange points scatter about the blue ones by about $0.01$. That does no harm. In the grey region the flow of the "experiment" is separated and its pressure is flat. The "simulation" recovers too early and lies above, everywhere on the same side. This is the kind of error that moves the drag, and it sits where such errors always sit, at the rear.

Therefore report for a surface model not only the error of the field but also the error of the *integrated* drag, with its mean. In training, a second term in the loss for the integral helps ([Model Training](model_training.md#learning-a-field)).

### Which Constants?

A coefficient is a force divided by $qA$. Two datasets with different $A$ have different $C_d$ for the same force. The reference pressure is no less of a trap: $p_\infty$ must be taken at the same place in all runs, usually far ahead of the car. An offset $\delta$ in $C_p$ drops out of the drag, since $\sum n_xA_i = 0$ on a closed surface. But it does not drop out of a part of the surface. The drag of the tail alone would change by $`1.5\,\delta/2.2`$.

This gives a cheap test of every stored surface: $\sum_i\mathbf{n}_iA_i$ must vanish. If it does not, the surface has holes or faces turned the wrong way.

## The Error Bar

A label from a simulation with resolved eddies is an average over a finite time, and so it has a random error. How large is it? The naive answer takes the standard deviation of all samples and divides by the square root of their number. It is badly wrong. A solver writes the force at every time step, and successive values are nearly the same. A thousand copies of one measurement are one measurement.

A simple remedy is to cut the record into $n$ blocks, ten for example, and average each. If the blocks are much longer than the memory of the flow, their means are nearly independent. Their standard deviation $s_b$ gives the 95% interval

```math
\bar C \pm t_{n - 1}\, \frac{s_b}{\sqrt n}
```

with $t_9 = 2.26$ for ten blocks.

**Example.** Ten blocks have the means $301, 298, 303, 300, 297, 302, 299, 304, 300, 296$ counts. Their mean is $300.0$, and $s_b = 2.58$. The label is $300.0 \pm 2.26 \times 2.58/3.16 = 300.0 \pm 1.8$ counts.

![Share of the intervals that contain the true mean, and their half-widths, against the averaging time](../../../scripts/algorithms/force_signal_averaging/confidence_intervals.png)

The figure tests both recipes on 2000 synthetic signals for each length. The true mean is known, so one can count how often the interval contains it. An honest 95% interval should do so in 95% of the cases. The naive one, in red, manages 20%, no matter how long the record is. The blocks come close from about 40 time units on. For short records they fail too, with 79% at 10 units: each block is then just one unit long, as long as the memory of the signal, and the blocks are not independent. The rule is to have blocks at least several times longer than the slowest motion that one can see in the signal.

And the slowest motion may be slower than the record. Wakes behind cars can lean to one side for a long time and then switch. If the record contains one switch or none, no formula finds that out. Compare the first half of the record with the second.

The error bar has three uses. It decides when a run may stop. It says how much of the model's error is not the model's fault ([Datasets](datasets.md#how-many)). And it serves as a weight in training: a label with twice the uncertainty deserves a quarter of the weight.

For fields the same holds at each point. The mean velocity converges much faster than the fluctuations, and these faster than their correlations. Do not offer a network a map of $\overline{u'v'}$ that is still spotted from too short an average.

## Volume Fields

Most cells of a mesh are far from the car, where nothing happens. If a model is judged by the average error over all cells, it can do well by predicting the free stream. Let the wake with its disturbance fill 2% of the volume. A model that gets the wake completely wrong and the rest right has a relative error of the velocity of the order of $`\sqrt{0.02} = 14\%`$, which does not sound catastrophic.

So choose the region first: a box around the car and the wake, or some planes across the wake. Weight by volume or by the disturbance $\mathbf{u} - \mathbf{U}_\infty$, not by the number of cells. And always print the score of the trivial prediction, the average field of the training cars, next to that of the model.

Derived quantities such as vorticity need derivatives. Compute them on the original mesh and store them, instead of differentiating a thinned field later.

## Making Targets

*Scaling.* The outputs should have similar size before training. Subtract the mean and divide by the standard deviation, both from the training set. For drag, one can also learn the *difference* from the baseline car. The large common part, with its common error, is gone.

*The form of fields.* All cars must have values at comparable places. If all meshes come from [one moved mesh](dataset_of_meshes.md#moving-a-mesh), point 4711 is the same spot on every car. A POD of the pressures then works at once, and a [kriging](../../numerical/surrogates/kriging.md) model for ten amplitudes is a baseline that a network must first beat. With different meshes one needs a model that accepts points or graphs.

*Checks before use.* On every car: $C_p \le 1$ in incompressible flow up to a small tolerance, and close to 1 at the stagnation point. The integrated pressures and stresses reproduce the reported drag. The left and right half agree for a symmetric car without yaw. The drag lies within the range of its neighbours in the design space. A script does this in seconds, and it finds wrong units, a turned axis and confused file names, which are more frequent than one likes to admit.

## Related Scripts

- [Force Signal Averaging](../../../scripts/algorithms/force_signal_averaging/): tests the two recipes for error bars.
- [Mean Pressure Coefficient Along Vehicle Centreline](../../../scripts/plots/mean_pressure_coefficient/): draws the mock comparison.
- [Drag Coefficient Prediction](../../../scripts/plots/drag_coefficient_prediction/): compares two synthetic drag models.
- [Surface Force Integration](../../../scripts/algorithms/fluid_loading_surface_force_integration/): integrates pressures over a surface.
- [ML-CFD Surrogate Workflow](../../../scripts/plots/ml_cfd_workflow/): draws a schematic of the workflow for building a machine-learning surrogate of CFD results, from the design of experiments to its use in an optimisation loop.

## Exercises

1. In the table of four parts, the rear window is made steeper: $C_p$ on it falls from $-0.15$ to $-0.19$ and on the tail rises from $-0.12$ to $-0.11$. How does the drag change?

   <details><summary>Answer</summary>

   Window: $+0.04 \cdot 0.7/2.2 = +0.0127$. Tail: $-0.01 \cdot 1.5/2.2 = -0.0068$. Together $+0.0059$, or 6 counts more. Judging by the tail alone one would have expected an improvement.

   </details>

2. Five blocks have the means $281, 284, 279, 285, 281$ counts. Give the 95% interval ($t_4 = 2.78$). How many counts of difference to another car, with an interval of the same size, are just significant?

   <details><summary>Answer</summary>

   Mean $282.0$, $s_b = 2.45$, half-width $2.78 \cdot 2.45/\sqrt5 = 3.0$ counts. For the difference of two independent labels, about $3.0\sqrt2 = 4.3$ counts.

   </details>

3. A stored surface gives $\sum n_xA_i = 0.05$ m² instead of zero, and $C_p$ has a mean of about $-0.2$. How large can the error in the drag be, with $A = 2.2$ m²?

   <details><summary>Answer</summary>

   A hole with the projected area $0.05$ m² and $C_p = -0.2$ contributes $0.2 \cdot 0.05/2.2 = 0.0045$, or about 5 counts. In addition the drag now depends on the reference pressure.

   </details>

4. A field model has an RMS error in $C_p$ of $0.03$ on a tail with $1.5$ m² projected area. The errors are correlated within patches of $0.01$ m² and independent between them. Estimate the error of the drag.

   <details><summary>Answer</summary>

   There are 150 independent patches. The mean error is $0.03/\sqrt{150} = 0.00245$, and the drag error $0.00245 \cdot 1.5/2.2 = 0.0017$, or $1.7$ counts. The size of the patches matters as much as the size of the error.

   </details>

## References

- J. S. Bendat and A. G. Piersol, *Random Data: Analysis and Measurement Procedures*, 4th ed., Wiley, 2010.
- W.-H. Hucho (ed.), *Aerodynamics of Road Vehicles*, 4th ed., SAE International, 1998.
- J. Katz, *Automotive Aerodynamics*, Wiley, 2016.
- S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000.
