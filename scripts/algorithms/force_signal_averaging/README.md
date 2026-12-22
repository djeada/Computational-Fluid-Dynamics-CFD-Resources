# Force Signal Averaging

This script puts a confidence interval on the mean of a fluctuating drag signal and counts how often the interval contains the true mean. The signals are synthetic, with a known mean, a shedding oscillation, a slow random variation and a starting transient.

## Overview

- Generates drag signals with a mean of 300 counts (1 count = 0.001 in $C_d$).
- Compares an interval that treats every sample as independent with one from the means of ten blocks, on 2000 signals for each of six averaging times.
- Shows the running mean with and without the starting transient.

## Mathematical Background

A signal with standard deviation $\sigma$ and integral time scale $T_i$ holds about $T/(2T_i)$ independent values in the time $T$, so the standard error of its mean is $\sigma\sqrt{2T_i/T}$. Here the slow part is a first-order autoregressive process with $\sigma = 4$ counts and $T_i = 1$ convective time. The periodic shedding averages out much faster.

For $n$ blocks with means of standard deviation $s_b$, the 95% interval is $`\pm t_{n-1}\,s_b/\sqrt n`$, with $t_9 = 2.26$ for ten blocks. It needs blocks much longer than $T_i$.

## Implementation

- `drag_signals(duration, repeats, rng, transient)` makes the signals.
- `naive_half_width` and `batch_half_width` compute the two intervals, `exact_half_width` the formula.
- `coverage_study()` counts the hits.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures as PNGs in the current directory
```

## Output

![Signal with a transient, and running means](drag_signal.png)

Averaged from the start, the mean after 100 time units is 302.16 counts. Without the first 20 it is 300.78 ± 1.54.

![Hit rate and half-width of the intervals against the averaging time](confidence_intervals.png)

| Averaging time | 10 | 20 | 40 | 80 | 160 | 320 |
| --- | --- | --- | --- | --- | --- | --- |
| hits, every sample counted | 22% | 22% | 19% | 20% | 20% | 21% |
| hits, ten blocks | 79% | 89% | 92% | 93% | 94% | 95% |
| actual 95% half-width \[counts\] | 3.33 | 2.38 | 1.76 | 1.26 | 0.89 | 0.61 |

## Related Notes

- [Output Data](../../../notes/machine_learning/automotive_aerodynamics/output_data.md)
- [Generating CFD Training Data](../../../notes/machine_learning/automotive_aerodynamics/generating_cfd_datasets.md)
