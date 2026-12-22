# Machine Learning in Particle Image Velocimetry

Stir a glass of water with some fine dust in it, shine a sheet of light through it, and take two photographs one millisecond apart. Each speck has moved a little. Measure how far, divide by the time, and you have the velocity at thousands of places at once. This is particle image velocimetry (PIV).

The trouble is that all specks look alike. Nobody can say which one in the second picture is the one from the first. The solution is to compare not specks but small patches with a dozen specks in them, whose pattern is unmistakable. This note shows how that comparison works, how accurate it is, and what goes wrong. Then it asks what a trained network does better. PIV is one of the few places in fluid mechanics where a learned method faces a classical one that is very good.

## From Pixels to Metres per Second

A camera sees $20$ pixels per millimetre, and the flow moves at $0.5$ m/s. Patches of $32 \times 32$ pixels are compared. If the particles moved half a patch, half of them would have left it. A quarter, 8 pixels, is a common upper limit (Keane and Adrian, 1992). That is $0.4$ mm, so the pictures should be $0.8$ ms apart.

The displacement can be measured to about $0.1$ pixel. This is the fixed error of the method. Relative to 8 pixels it is 1.25%, or $6$ mm/s. In a slow corner of the same picture, where the particles move half a pixel, it is 20%. So the time between the pictures is the most important choice: long enough for large displacements, short enough for the patterns to survive.

The same source gives two more rules for the patches. There should be about ten particles in each, and particles should not leave the light sheet between the pictures.

## Finding the Shift

Let $a$ and $b$ be the two patches, with their mean brightness subtracted. For a trial shift $\mathbf{s}$, multiply $a$ with the shifted $b$ and add up:

```math
R(\mathbf{s}) = \frac{\sum_{\mathbf{x}}a(\mathbf{x})\,b(\mathbf{x} + \mathbf{s})}{\sqrt{\sum a^2\sum b^2}}
```

When bright falls on bright and dark on dark, every product is positive and the sum is large. For a wrong shift, positive and negative products cancel. The correct shift shows as a peak, and a perfect match has $R = 1$. The sum is a convolution, so all shifts can be computed at once with the fast Fourier transform (Willert and Gharib, 1991).

### Between the Pixels

The peak falls on a whole pixel, but the true shift does not. An error of half a pixel would be far too much. Fortunately particle images are blurred spots, about Gaussian, and so is the peak. Three neighbouring values fix a Gaussian. Since its logarithm is a parabola, the offset of the maximum is

```math
\delta = \frac{\ln R_- - \ln R_+}{2\left(\ln R_- - 2\ln R_0 + \ln R_+\right)}
```

**Example.** The values around the peak are $0.4$, $0.9$ and $0.6$. Their logarithms are $-0.916$, $-0.105$ and $-0.511$. The numerator is $-0.405$, the denominator is $2 \times (-1.216)$, and $\delta = 0.167$ pixels towards the larger neighbour. A parabola through the values themselves would give $0.125$.

## Repeating the Measurement

In a vortex the particles of one patch do not all move alike. The pattern is sheared and turned, and the peak becomes low and broad. The remedy is to use the result to improve the measurement. Interpolate the displacements found so far to every pixel, bend both pictures by half of it in opposite directions, and correlate again. If the displacement was right, the pictures now agree, and the new peak sits at zero. If not, its position is the correction. This is *window deformation* (Scarano, 2002).

![Patch and correlation peaks of the first and last pass, the vectors with flagged outliers, and the error of each pass](../../../scripts/algorithms/piv_cross_correlation/piv_cross_correlation.png)

The pictures are synthetic: particles moved by a vortex with a peak displacement of 5 pixels, plus camera noise. For the patch in the top row the peak rises from $0.46$ to $0.94$ after three deformations. The median error falls from $0.108$ to $0.026$ pixels. Between two passes the field is smoothed a little. Without this the shortest waves that the grid can hold are not corrected but amplified (Schrijer and Scarano, 2008), and the error of the good vectors stays at $0.16$ instead of $0.06$.

### Vectors That Are Simply Wrong

In five patches the second picture was replaced by unrelated particles, as when particles leave the light sheet. The correlation then has only noise peaks, and the highest one gives a vector, 10 to 18 pixels off. Such vectors are not inaccurate but meaningless, and averaging does not cure them. In the figure they keep the root-mean-square error at $1.6$ pixels, pass after pass.

They betray themselves by disagreeing with their neighbours. For each vector take the median $U_m$ of its eight neighbours. A fixed limit for the deviation would be too strict in a shear layer and too lax in calm water. Westerweel and Scarano (2005) therefore divide by the typical disagreement among the neighbours themselves:

```math
r = \frac{|U_0 - U_m|}{\mathrm{median}_i\,|U_i - U_m| + \epsilon}
```

with $\epsilon \approx 0.1$ pixel for the ordinary noise. Vectors with $r > 2$ are rejected and replaced by the median. The median is essential. A mean would be dragged along by the bad vector next door.

**Example.** The neighbours are $4.8, 4.9, 5.0, 5.0, 5.1, 5.2, 5.2, 12.0$, and the vector in question is $6.0$. The median is $5.05$. The deviations have the median $0.15$, and $r = 0.95/0.25 = 3.8$. The vector is rejected, and the bad neighbour of $12.0$ has not disturbed the verdict.

In the test all five planted vectors are found. Three good ones at the edge are rejected as well. After replacement the error of all 361 vectors is $0.071$ pixels.

## Two Errors That Do Not Look Like Errors

Outliers are easy to see. The next two are not.

![Bias against the true shift for three particle sizes, and measured amplitude of displacement waves against their wavelength](../../../scripts/algorithms/piv_cross_correlation/piv_bias_and_resolution.png)

*Peak locking* is shown on the left. If a particle image is one pixel wide, it says little about where in the pixel it is, and measured shifts are drawn towards whole numbers. The bias here is up to $0.024$ pixels, positive below one half and negative above. With images of $1.8$ pixels or more it is gone. The sign of locking is a histogram of measured displacements with bumps at the integers. The cure is in the optics: close the aperture or defocus slightly, until the spots are two to three pixels wide.

The dashed line is a different bias. After a shift, part of the two patches no longer overlaps, and this pulls the peak towards zero, here by up to $0.037$ pixels. Dividing $R$ by the overlap removes it, and so does window deformation.

*Averaging* is on the right. A patch of width $W$ returns the mean displacement inside it. For a wave of wavelength $\Lambda$, the mean over a window reduces the amplitude by the factor

$$
\frac{\sin(\pi W/\Lambda)}{\pi W/\Lambda}
$$

which is $0.90$ for $\Lambda = 4W$ and $0.64$ for $\Lambda = 2W$. At $\Lambda = W$ nothing is left. Shorter waves come out with the wrong sign: the 32-pixel windows report a wave of 24 pixels upside down, with 28% of its amplitude. The points are measurements on synthetic images, the lines are the formula. Overlapping the windows puts the vectors closer together but does not change any of this. Vortices smaller than about two windows are not measured, however dense the arrows look.

## What a Network Can Do

Measuring the motion between two pictures is also a standard task in computer vision, called optical flow. Networks trained for it give a displacement at every pixel. They have been retrained for particle images, for instance PIV-LiteFlowNet-en (Cai et al., 2020) and RAFT-PIV (Lagemann et al., 2021).

The principle of the second one is close to what we have just done. It compares small patches of learned features, not of brightness, for all shifts, and corrects the displacement again and again. So the steps are the old ones, but the features, the search and the smoothing are learned.

The gain is resolution. One vector per 16 or 32 pixels becomes one per pixel, and shear is no problem. But notice what the image can contain. With $0.03$ particles per pixel there is one particle for every 33 pixels. Between the particles nothing was measured, and the vector shown there is an interpolation learned from training flows. For flows like those it is a good one.

### Trained on Invented Pictures

Nobody knows the true displacement in a real photograph. Training data are therefore synthetic: a velocity field, particles that follow it, spots rendered on a pixel grid. This is what the script of this note does. The network learns the world of the renderer. Reflections on walls, uneven light, stray dust and spots of unusual size are not in it unless somebody put them there. To prepare for them, vary everything over a wider range than the experiment needs.

### Checking a Network's Answer

Cross-correlation reports on itself. A low peak or a second one of almost equal height is a warning. A network that returns a field gives no such sign. Three checks are available without knowing the truth:

- Bend the two pictures by the predicted field and see whether they agree. This works for any method and finds gross errors.
- Compute $\partial u/\partial x + \partial v/\partial y$. In a two-dimensional incompressible flow it should vanish up to noise. In a plane of a three-dimensional flow it equals $-\partial w/\partial z$ and need not.
- Compare with ordinary PIV after averaging both over its windows. The differences should look like noise, without a pattern.

A good compromise is to run correlation first, and use the network where it adds something: in shear layers and near walls.

## Afterwards

From displacements to vorticity one must differentiate, and noise grows. For vectors $h$ apart with independent errors $\sigma$, a central difference has the error $`\sigma/(\sqrt2\,h)`$. With $\sigma = 0.1$ and $h = 16$ pixels this is $0.0044$ per pixel of displacement gradient. With a time step of $0.8$ ms, velocity gradients below about $5.5\ \mathrm{s^{-1}}$ are lost. Closer vectors make it worse.

Filling gaps, removing noise and sharpening are the subject of [Super-Resolution and Flow Cleansing](superresolution_and_flow_cleansing.md). Pressure can be computed from the velocity through the momentum equation (van Oudheusden, 2013). And with several cameras single particles can be followed through a volume. Shake-The-Box does this at high densities by predicting where each particle will be in the next picture (Schanz, Gesemann and Schröder, 2016).

## Related Scripts

- [PIV Cross-Correlation](../../../scripts/algorithms/piv_cross_correlation/): renders the particle images, measures them in four passes and determines both biases.
- [Flow Super-Resolution](../../../scripts/algorithms/flow_superresolution/): sharpens and cleans fields like those from PIV.

## Exercises

1. Air at $40$ m/s is measured with $12$ pixels per millimetre and windows of $32$ pixels. Which time between the pictures gives a displacement of a quarter window? How large is the velocity error for $0.1$ pixel?

   <details><summary>Answer</summary>

   8 pixels are $0.667$ mm, and $0.667\ \mathrm{mm}/(40\ \mathrm{m/s}) = 16.7$ µs. The error is $`0.1/8 = 1.25\%`$, or $0.5$ m/s, everywhere in the picture.

   </details>

2. The three correlation values are $0.30$, $0.80$ and $0.30$ in the $x$ direction and $0.55$, $0.80$ and $0.20$ in $y$, with the peak at the shift $(5, -2)$. Give the displacement.

   <details><summary>Answer</summary>

   In $x$ the neighbours are equal and $\delta = 0$. In $y$ the logarithms are $-0.598$, $-0.223$, $-1.609$. The numerator is $1.012$ and the denominator $2(-0.598 + 0.446 - 1.609) = -3.522$, so $\delta = -0.287$. The displacement is $(5.00, -2.29)$ pixels.

   </details>

3. Eddies with a wavelength of $3$ mm are to be measured with at most 10% loss of amplitude, at $15$ pixels per millimetre. How large may the windows be? Is this realistic?

   <details><summary>Answer</summary>

   The factor is $0.90$ at $W/\Lambda = 1/4$. The wavelength is 45 pixels, so $W = 11$ pixels. With ten particles per window this needs $10/121 = 0.08$ particles per pixel, which is very dense, and overlapping spots become a problem. A higher magnification is the better way.

   </details>

4. The eight neighbours of a vector are $2.0, 2.1, 2.1, 2.2, 2.3, 2.4, 2.4, 2.5$ and the vector is $2.7$. Is it rejected with $\epsilon = 0.1$ and the limit 2? Would it be in a very quiet region, where all neighbours are $2.25$?

   <details><summary>Answer</summary>

   The median is $2.25$, the deviations are $0.25, 0.15, 0.15, 0.05, 0.05, 0.15, 0.15, 0.25$ with the median $0.15$, and $r = 0.45/0.25 = 1.8$. It is kept. In the quiet region $r = 0.45/0.1 = 4.5$, and it is rejected. The same deviation is normal in one place and suspicious in the other.

   </details>

## References

- S. Cai, J. Liang, Q. Gao, C. Xu and R. Wei, "Particle image velocimetry based on a deep learning motion estimator", *IEEE Transactions on Instrumentation and Measurement* 69(6), 3538–3554, 2020.
- R. D. Keane and R. J. Adrian, "Theory of cross-correlation analysis of PIV images", *Applied Scientific Research* 49(3), 191–215, 1992.
- C. Lagemann, K. Lagemann, S. Mukherjee and W. Schröder, "Deep recurrent optical flow learning for particle image velocimetry data", *Nature Machine Intelligence* 3, 641–651, 2021.
- M. Raffel, C. E. Willert, F. Scarano, C. J. Kähler, S. T. Wereley and J. Kompenhans, *Particle Image Velocimetry: A Practical Guide*, 3rd ed., Springer, 2018.
- F. Scarano, "Iterative image deformation methods in PIV", *Measurement Science and Technology* 13(1), R1–R19, 2002.
- D. Schanz, S. Gesemann and A. Schröder, "Shake-The-Box: Lagrangian particle tracking at high particle image densities", *Experiments in Fluids* 57, 70, 2016.
- F. F. J. Schrijer and F. Scarano, "Effect of predictor–corrector filtering on the stability and spatial resolution of iterative PIV interrogation", *Experiments in Fluids* 45(5), 927–941, 2008.
- B. W. van Oudheusden, "PIV-based pressure measurement", *Measurement Science and Technology* 24(3), 032001, 2013.
- J. Westerweel and F. Scarano, "Universal outlier detection for PIV data", *Experiments in Fluids* 39(6), 1096–1100, 2005.
- C. E. Willert and M. Gharib, "Digital particle image velocimetry", *Experiments in Fluids* 10(4), 181–193, 1991.
