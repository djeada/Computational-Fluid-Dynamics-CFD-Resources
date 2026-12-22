# Super-Resolution and Flow Cleansing

A blurred photograph of a number plate cannot be read. A program sharpens it, and there is the number, crisp and clear. Is it the right one? If ten different plates give the same blurred picture, the program has chosen one of them. It may have chosen the most likely one. It cannot have seen it.

With flow fields the situation is the same. A measurement or a coarse simulation gives averages over cells, with noise on top and holes in places. We want the fine field. This note separates what can be recovered from what can only be guessed, and shows what a learned method adds. It ends with the question of how to tell a good reconstruction from a pretty one.

## What a Coarse Measurement Contains

Let four neighbouring fine values $x_1, \dots, x_4$ be replaced by their mean $m$. From $m$ alone the four cannot be recovered: any numbers with sum zero can be added to them without a trace. In two dimensions, with blocks of $4 \times 4$, sixteen values become one, and fifteen combinations per block are lost.

In general the measurement is a matrix $\mathbf{H}$ with fewer rows than columns, plus noise:

$$
\mathbf{y} = \mathbf{H}\mathbf{x} + \mathbf{n}
$$

Everything in the null space of $\mathbf{H}$ is invisible. No method can change this. A method can only add what it knows from elsewhere: that flows are smooth, that they are divergence-free, that small eddies tend to look a certain way next to large ones.

Fourier modes make the loss concrete. Cells of width $\Delta$ hold waves down to the length $2\Delta$. Shorter waves do not just vanish. They are folded back and appear as long ones, damped by the averaging but not gone. And waves that are longer than $2\Delta$ are damped too, the shortest by a factor of $2/\pi = 0.64$ in each direction. This last loss *can* be repaired, as long as noise permits. It is a known damping of a visible wave.

## The Best Guess

Suppose one number $x$ is measured with noise, $y = x + n$. We know that $x$ varies with variance $s^2$ about zero, and the noise with $\sigma^2$. Which multiple $`w\,y`$ comes closest to $x$ on average? The mean squared error is $(1 - w)^2s^2 + w^2\sigma^2$, and setting its derivative to zero gives

$$
w = \frac{s^2}{s^2 + \sigma^2}
$$

**Example.** For $s^2 = 1$ and $\sigma^2 = 0.25$, $w = 0.8$. The error falls from $0.25$, for using $y$ as it is, to $0.2$. If the noise is as strong as the signal, one should believe half of what one sees.

Applied to each Fourier mode of a field, this is the *Wiener filter*. Large scales carry much energy and pass unchanged. Small scales, where the noise dominates, are suppressed. For a general $\mathbf{H}$, with a covariance $\mathbf{C}$ of the fields and $\mathbf{R}$ of the noise, the same calculation gives

```math
\hat{\mathbf{x}} = \mathbf{C}\mathbf{H}^T\left(\mathbf{H}\mathbf{C}\mathbf{H}^T + \mathbf{R}\right)^{-1}\mathbf{y}
```

This is the best linear estimate there is, and for Gaussian fields the best of all. It needs only one piece of knowledge: how strongly any two points are correlated. The formula is that of [kriging](../../numerical/surrogates/kriging.md), with a field in place of a function.

Where do the correlations come from? From examples. And that is precisely what a linear regression from coarse patches to fine blocks learns.

## A Learned Map

Take random divergence-free velocity fields on $128 \times 128$ points, whose energy falls off with wavenumber as $k^{-3}$, and average them over $4 \times 4$ cells. Forty of these fields serve as training data. The model predicts the 16 fine values in a cell as a linear function of the $5 \times 5$ coarse cells around it. The comparison is a cubic spline through the coarse values.

![Truth, coarse input, spline and learned reconstruction, error of the learned map and energy spectra](../../../scripts/algorithms/flow_superresolution/flow_superresolution.png)

The error of the learned map is $0.263$, against $0.284$ for the spline. That is less than one might have hoped. But look at the limit. If the true field is stripped of all waves the coarse grid cannot hold, the error is $0.257$. The learned map has nearly reached it.

The spectra show where the improvement comes from. Between $k = 8$ and $16$ the spline keeps 65% of the energy and the learned map 95%. It has learned to undo the damping by the cell average. Beyond $k = 16$ lies 6.9% of the energy of the truth. The map supplies only 1.4%, and there it is honest: about these scales the input says almost nothing.

A convolutional network (Dong et al., 2016; for turbulence, Fukami, Fukagata and Taira, 2019) does the same with many layers and nonlinear functions. It can use what a linear map cannot, such as the shape of a shear layer or a vortex core, whose small scales are tied to the large ones. The more structured the flow, the more there is to gain. For a laminar wake, which has only a few degrees of freedom, a network can fill in nearly everything from very little. The random fields here are the opposite case. Their scales are independent, and nothing is left to learn.

## Detail That Was Never There

The best guess is too smooth. Its small scales are nearly missing, because the average over all fields that fit the data washes them out. To the eye it looks blurred. A training method that rewards *realistic looking* output, such as a generative adversarial network (Goodfellow et al., 2014) or a diffusion model, will add small scales with the right spectrum.

The following figure does this in the simplest possible way. Take an unrelated random field, compute what the learned map would miss of it, and add this missing part to the best guess. The sum agrees with the coarse data and has all scales.

![Truth, best estimate and invented detail, their spectra, and errors on other kinds of test data](../../../scripts/algorithms/flow_superresolution/superresolution_limits.png)

The picture on the upper right looks more like the truth than the one in the middle, and its spectrum is right to the last wavenumber. Its error is $0.37$ instead of $0.26$. This is no accident. Let the truth be the best guess plus an unknown part $\mathbf{e}$. The invented field is the best guess plus an independent part $\mathbf{e}'$ of the same size. Their difference is $\mathbf{e}' - \mathbf{e}$, whose mean square is twice that of $\mathbf{e}$. The error grows by $\sqrt2$, and $0.263\sqrt2 = 0.372$.

So a plausible sample is always *worse*, point by point, than the blurred mean. It is not useless. As a starting field or an inflow for a turbulent simulation, or for the statistics of small scales, plausible is exactly what is needed. But nobody should read the position of a small vortex off it. And if several samples are drawn, their spread shows where the data say nothing.

## Other Data than in Training

The bar chart above tests the map on inputs of other kinds.

With another spectrum, $k^{-5/3}$ or $k^{-5}$, the error changes from $0.27$ to $0.58$ or to $0.07$. But the model trained on $k^{-3}$ does as well as one trained on matching fields, to within $0.001$. The error is set by the energy beyond the limit and not by the training. Quoting an error without the spectrum of the test data therefore says little.

The last group is different. Here the coarse values are samples at points, not averages over cells. The map from before now has an error of $0.42$, worse than the spline with $0.36$, while retraining would give $0.31$. The model has learned to undo a damping that is not there.

This is the most common mistake in the field. One takes a fine simulation, averages it, and trains a network to reverse the averaging. Then one gives it a real coarse simulation or a real measurement. But a coarse simulation is not an averaged fine one. It has its own numerical errors, and its large scales have drifted away long ago. PIV has its [own response](particle_image_velocimetry.md#two-errors-that-do-not-look-like-errors) with correlated noise. Training inputs must be made the way the real ones are made.

## Removing Noise

Now the resolution is fine, but every value is noisy. A single image gives little to work with. A series of images does, if the flow repeats itself. The flow is then concentrated in a few modes, while the noise spreads evenly over all of them. Keep the few strong modes of a [POD](../../numerical/pod/pod_intro.md), and most of the noise goes away.

![Clean, noisy and filtered vorticity, error against the number of modes, and singular values](../../../scripts/algorithms/flow_superresolution/flow_cleansing.png)

Eighty images of a passing vortex street have noise with half the strength of the signal. Four modes bring the error from $0.50$ down to $0.146$. Fewer modes cut off parts of the vortices. More bring back noise, and with 40 modes the error is $0.37$.

Without the clean data the curve on the left could not be drawn. The singular values on the right can. The noise gives a flat floor at about $15$. Four values stand far above it, and two just above, at $19$. The [threshold of Gavish and Donoho](feature_extraction.md#choosing-the-rank) lies at $20.3$ and also picks four. The two at $19$ do belong to the flow, whose clean modes 5 and 6 have the values $13$ and $12$. But by now they consist more of noise than of flow, and keeping them does not lower the error.

How much noise remains can be estimated. Of all the independent directions in an $n \times m$ matrix with $m \ll n$, a rank $r$ keeps about the fraction $r/m$. Four of 80 modes keep 5% of the noise variance, or $`\sqrt{0.05} = 22\%`$ of its amplitude. That gives $0.5 \times 0.22 = 0.11$. The rest of the $0.146$ is the flow in the discarded modes.

The assumption is that noise is small and everywhere. *Outliers* violate it. One wrong vector of 15 pixels weighs as much as a thousand errors of half a pixel, and gets a mode of its own. Remove outliers first, with the median test, or use a method that separates a low-rank part from a sparse one, robust principal component analysis (Candès et al., 2011; for flows Scherl et al., 2020). *Rare events* also violate it. A burst that happens once in a thousand images has little energy and is filtered out with the noise.

For *missing* values, POD modes fitted to the known points fill the gaps. [Gappy POD](../../numerical/pod/gappy_pod.md) treats this.

## Bringing in the Equations

One more source of knowledge is the physics. If the flow is incompressible, the part of the field with divergence can be removed. For independent noise in a three-dimensional field this takes away about a third of the noise variance: in Fourier space each vector loses one of its three components, the one along the wave vector.

The momentum equation can be used the same way, as a penalty in a fit or in a [physics-informed network](../neural_networks/pinns.md). It ties the velocity to the pressure and one time to the next. Always keep the other condition too: the reconstruction, averaged again, must give back the measurement, $\mathbf{H}\hat{\mathbf{x}} \approx \mathbf{y}$ to within the noise. A network does not guarantee it, but it is easily checked and corrected.

## Judging a Reconstruction

No single number suffices. The blurred field wins in the mean error, the invented one in the spectrum. So give both, and in addition

- the error band by band in wavenumber, with the limit of the input marked,
- the comparison with a spline and with the filtered truth, which show how much there was to gain,
- the deviation $\mathbf{H}\hat{\mathbf{x}} - \mathbf{y}$ from the data,
- the quantity that is really wanted, for instance the wall shear stress or the dissipation, which depend on the smallest scales and suffer most.

Similarity scores from image processing measure how a picture appeals to the eye. That is a different question.

## Related Scripts

- [Flow Super-Resolution](../../../scripts/algorithms/flow_superresolution/): trains the linear map, invents small scales, tests on other data and cleans noisy snapshots.
- [Gappy POD Reconstruction](../../../scripts/algorithms/gappy_pod_reconstruction/): fills holes and reconstructs fields from a few sensors.
- [PIV Cross-Correlation](../../../scripts/algorithms/piv_cross_correlation/): measures the response of PIV windows to short waves.

## Exercises

1. Two fine values are independent, with mean zero and variance 1. Only their mean $m$ is measured, without noise. What is the best guess for each, and its mean squared error? What is the error if the difference is invented with the right variance?

   <details><summary>Answer</summary>

   Write $x_{1,2} = m \pm d$ with $d = (x_1 - x_2)/2$, which has variance $1/2$ and is independent of $m$. The best guess is $m$ for both, with the error $1/2$. With an invented $d'$ the error is $\mathrm{var}(d' - d) = 1$, twice as much.

   </details>

2. A Fourier mode has the variance $s^2 = 0.04$, and the noise in it $0.12$. What is the Wiener factor, and which fraction of the mode's energy does the filtered field contain on average?

   <details><summary>Answer</summary>

   $w = 0.04/0.16 = 0.25$. The filtered mode has the variance $w^2(s^2 + \sigma^2) = 0.0625 \cdot 0.16 = 0.01$, which is 25% of $s^2$. A filtered field always has too little energy at small scales. One must not compute a dissipation rate from it.

   </details>

3. A noisy record of 500 snapshots with a noise level of 30% is truncated to 10 modes. Estimate the remaining noise. How does it change with 2000 snapshots?

   <details><summary>Answer</summary>

   $`0.30\sqrt{10/500} = 4.2\%`$, and with 2000 snapshots $`0.30\sqrt{10/2000} = 2.1\%`$, if there are many more grid points than snapshots and ten modes still suffice. Four times the data halve the noise, as in ordinary averaging.

   </details>

4. A paper reports a super-resolution error of 5% with 16-fold coarsening of a cylinder wake at $Re = 100$, and concludes that turbulent wakes can be treated the same way. What do you ask?

   <details><summary>Answer</summary>

   The laminar wake is periodic: one phase, plus the position, describes it. Four POD modes hold 99% of its fluctuation energy, so the network needs only to find the phase. Ask for the error of a fit with a few POD modes, for a test at another Reynolds number, for the share of energy beyond the coarse limit, and for a test in which the input comes from a coarse simulation or a measurement.

   </details>

## References

- E. J. Candès, X. Li, Y. Ma and J. Wright, "Robust principal component analysis?", *Journal of the ACM* 58(3), 11, 2011.
- C. Dong, C. C. Loy, K. He and X. Tang, "Image super-resolution using deep convolutional networks", *IEEE Transactions on Pattern Analysis and Machine Intelligence* 38(2), 295–307, 2016.
- N. B. Erichson et al., "Shallow neural networks for fluid flow reconstruction with limited sensors", *Proceedings of the Royal Society A* 476(2238), 20200097, 2020.
- K. Fukami, K. Fukagata and K. Taira, "Super-resolution reconstruction of turbulent flows with machine learning", *Journal of Fluid Mechanics* 870, 106–120, 2019.
- M. Gavish and D. L. Donoho, "The optimal hard threshold for singular values is $4/\sqrt{3}$", *IEEE Transactions on Information Theory* 60(8), 5040–5053, 2014.
- I. Goodfellow et al., "Generative adversarial nets", *Advances in Neural Information Processing Systems* 27, 2014.
- I. Scherl et al., "Robust principal component analysis for modal decomposition of corrupt fluid flows", *Physical Review Fluids* 5(5), 054401, 2020.
