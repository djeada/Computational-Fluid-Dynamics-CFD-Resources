# Automotive Aerodynamics Case Study: Overview

It is three months before the shape of a new car must be frozen. The stylist wants to raise the boot lid by a centimetre. What does it cost in drag? A simulation answers by tomorrow morning. The stylist would like to know now, while the clay is still soft, and then has ten more ideas.

A surrogate model trained on earlier simulations can answer in seconds. This case study follows such a model from the choice of its parameters to its use. Each note takes one step and asks what can go wrong there. This first one says what the model has to achieve, what the data cost, and what is publicly available.

## What One Count Is Worth

The drag force of a car is

```math
F = \tfrac12\rho U^2\, C_d\, A
```

with the frontal area $A$ and the drag coefficient $C_d$. Changes are given in *drag counts*. In the automotive field one count is $\Delta C_d = 0.001$. In aeronautics it is a tenth of that, so look twice before comparing numbers.

**Example.** Take $C_d = 0.30$, $A = 2.2$ m², $\rho = 1.2$ kg/m³ and a speed of 130 km/h, or $36.1$ m/s. The dynamic pressure is $782$ Pa, the force $516$ N, and the power to overcome it $18.6$ kW. One count changes the force by $1.7$ N and the power by $62$ W. That is a third of a percent.

It seems not worth the trouble. But development consists of dozens of such changes, and manufacturers work with differences of one or two counts (Ashton et al., 2024b). Here lies the difficulty of the whole project: the model must resolve differences of a third of a percent, although the simulations it learns from are themselves often off by several percent. This can work only because we compare similar cars. An error that is the same for both cancels in the difference. An error that changes from car to car does not. Nearly every recommendation in these notes serves to keep errors constant across the dataset.

### Where the Drag Comes From

The force has two parts, pressure and friction. For a slender body such as a wing friction dominates. A car is short and blunt, the flow leaves it at the rear, and the low pressure in the wake pulls it back. Most of the drag is this pressure drag, and most of it is decided at the rear. [Drag](../../fluid_mechanics/viscous_flow/drag.md) explains the mechanism.

The simplest object that shows it is the *Ahmed body*, a box with a rounded front and a slanted rear (Ahmed, Ramm and Faltin, 1984). At moderate slant angles two vortices roll up along the sides of the slant and hold the flow on it, at the price of high drag. At about 30° the flow detaches from the whole slant, the vortices weaken and the drag suddenly falls. A change of one degree in the shape then changes the drag by a large step. For a model this is the worst case: a jump that no smooth function reproduces, and which it cannot expect if it has not seen it. The more realistic *DrivAer* model (Heft, Indinger and Adams, 2012) has wheels, a detailed underbody and three rear ends: fastback, notchback and estate.

## The Workflow

![Eight steps from the design space to the use of the model, with a return arrow](../../../scripts/plots/ml_cfd_workflow/ml_cfd_workflow.png)

The blue boxes produce the data, the orange ones train and test, the green one is the purpose of it all. The dashed arrow says that the first dataset is seldom the last.

| Step | The question | Note |
| --- | --- | --- |
| Design space, morphing | Which changes are allowed, and does each make a valid car? | [Deformation Parameters](deformation_parameters.md) |
| Meshing | Is the mesh of car 317 as good as that of the baseline? | [Mesh Dataset](dataset_of_meshes.md) |
| Simulation | How accurate is the label, and is the error constant? | [Generating CFD Data](generating_cfd_datasets.md) |
| Outputs | What is stored, and with which error bar? | [Output Data](output_data.md) |
| Dataset | How many designs, and how are they split? | [Datasets](datasets.md) |
| Training and testing | Which model, and what does its error mean? | [Model Training](model_training.md) |
| Use | Where is the optimum, and which run is next? | [Optimization](../flow/optimization.md) |

The steps are listed in order, but the thinking should start at the end. Ask first what decision the model will support. To rank ten variants of a tail, a small dataset around one car is enough, and only differences count. To estimate the drag of any sketch within 10 counts, one needs many kinds of cars. For the pressure on a side window, drag labels are of no use at all.

Then ask which error would change the decision. If two variants differ by typically 5 counts, a model with a random error of 3 counts picks the wrong one in 12% of the cases. ([Model Training](model_training.md#getting-the-order-right) does the calculation.) From this follow the accuracy of the labels, and from that the mesh and the averaging time.

## What the Data Cost

The labels are the expensive part. For public datasets the cost is known. DrivAerNet used steady simulations of 88 CPU-hours each for 4000 cars, together 352,000 CPU-hours. For DrivAerML a typical run with resolved large eddies took 40 hours on 1536 cores, or 61,000 core-hours *per car*. For 500 cars this makes about 31 million.

One such run would pay for seven hundred of the cheap kind. Which is better? It depends on the kind of error. The cheap method has a bias, and no number of runs reduces a bias. But if the bias hardly changes from one car to the next, it does not disturb a ranking. If the question is whether the flow stays attached on a slant, where steady models are unreliable, the cheap runs may give the wrong trend. A mixture is often best: many cheap runs for the shape of the response and a few expensive ones to correct it, as in [hierarchical kriging](../../numerical/surrogates/hierarchical_kriging.md).

Whether a surrogate pays at all is a simple count. Let it need $N$ training runs, and let it save $M$ runs later. Only for $M > N$ has anything been gained. For 200 training runs and a project that would otherwise compute 60 variants, run the 60. The balance tips when the same model serves several projects, or when an optimizer asks thousands of questions, or when the answer in seconds has a value of its own.

## Public Datasets

These facts were checked against the papers and the pages from which the data are distributed, in December 2026.

| Dataset | Cars | Method | Cells | Size | Licence |
| --- | --- | --- | --- | --- | --- |
| DrivAerNet (Elrefaie et al., 2025) | 4000 fastbacks, 50 parameters | RANS, $k$-$`\omega`$ SST | 8 to 16 million | not stated | CC BY-NC 4.0 |
| DrivAerNet++ (Elrefaie et al., 2024) | about 8000, fastback, notchback and estate, 26 parameters | RANS, $k$-$`\omega`$ SST | 24 million, by symmetry from 12 | 39 TB | CC BY-NC 4.0 |
| AhmedML (Ashton et al., 2024a) | 500 Ahmed bodies, 6 parameters | hybrid RANS-LES | about 20 million | 2 to 3 TB | CC BY-SA 4.0 |
| WindsorML (Ashton et al., 2024c) | 355 Windsor bodies | wall-modelled LES | about 300 million | 8 TB | CC BY-SA 4.0 |
| DrivAerML (Ashton et al., 2024b) | 500 notchbacks, 16 parameters | hybrid RANS-LES | about 160 million | 31 TB | CC BY-SA 4.0 |

The first dataset is contained in the second, which added 4000 cars to it. For DrivAerML and WindsorML a few runs are missing or held back: 484 and 350 can be downloaded.

Look at the licences before the data. *NC* excludes commercial use. *SA* requires that adapted data be passed on under the same terms. What this means for a trained model is a question for a lawyer and not for this note.

Look at the validation as well. For the baseline fastback, DrivAerNet reports a drag 2.8% from the experiment on the coarse mesh and 0.8% on the fine one. For DrivAerNet++ the deviations are 2 to 5%, depending on the body. For the Ahmed body the paper says that refinement moves the drag *away* from the experiment: $0.303$, $0.293$, $0.285$ and $0.280$ on meshes from 3.5 to 31.5 million cells, against $0.299$ measured. The mesh used, with $0.285$, is 5% low. The coarse one is closest by luck. [Verification and Validation](../../numerical/cfd/verification_and_validation.md) explains such cancellation.

None of these errors makes a dataset useless. But a model trained on it reproduces the simulation with its errors, not the wind tunnel. Two datasets with different methods must not simply be mixed, or the model will learn which car came from which solver.

## What Models Achieve

On DrivAerNet, with one body type, the authors report $R^2 \approx 0.9$ for the drag of cars not used in training, for a graph network that reads the surface mesh. On the mixed set of DrivAerNet++ the same kinds of model reach about $0.6$, with a mean absolute error of 9 to 10 counts. More variety makes the problem harder, even with twice the data.

What does $R^2 = 0.9$ mean? It compares the squared error with the variance of the drag among the test cars, so the error is $\sqrt{1 - 0.9} = 0.32$ of their standard deviation. If that is 25 counts, the error is 8 counts. That is good for sorting out bad ideas and not enough to choose between two mirrors.

## Using the Model

A trained model is used in three ways. *Screening* computes thousands of variants and passes on the best twenty. *Searching* couples it to an optimizer that also decides where to simulate next ([Optimization](../flow/optimization.md)). *Explaining* asks which parameters matter ([Deformation Parameters](deformation_parameters.md#which-parameters-matter)).

In each case the result is a proposal. Simulate the final candidates, and look at the difference between prediction and simulation. An optimizer looks for the lowest prediction, and among many designs the lowest prediction tends to be one with an error in the pleasant direction. If the model errs by 5 counts at random, the best of 100 equal designs will look about 12 counts better than it is.

Finally, write down for which cars the model was made. A tool that answers in one second will be asked about a van.

## Related Scripts

- [ML-CFD Workflow](../../../scripts/plots/ml_cfd_workflow/): draws the diagram.
- [Drag Coefficient Prediction](../../../scripts/plots/drag_coefficient_prediction/): compares two synthetic drag models in counts.
- [Learning Paradigms on Flow Data](../../../scripts/plots/ml_learning_paradigms/): includes the count of runs at which a surrogate pays.

## Exercises

1. A delivery van has $C_d = 0.36$ and $A = 4.0$ m² and drives at 100 km/h. How much power does the air take? What does a reduction of 10 counts save on 40,000 km a year, in kWh at the wheel?

   <details><summary>Answer</summary>

   $q = 0.6 \cdot 27.78^2 = 463$ Pa. $F = 463 \cdot 0.36 \cdot 4.0 = 667$ N and $P = 18.5$ kW. Ten counts are $463 \cdot 0.010 \cdot 4.0 = 18.5$ N. Over $4 \times 10^7$ m this is $7.4 \times 10^8$ J, or 206 kWh.

   </details>

2. With a budget of 3 million core-hours, how many cars can be computed at the cost of DrivAerNet's coarse runs, and how many at that of DrivAerML? You want the effect of a detail that changes the separation at the rear. Which do you choose?

   <details><summary>Answer</summary>

   $3 \times 10^6/88 = 34{,}000$ and $3 \times 10^6/61{,}440 = 49$. Neither alone is good. Steady RANS may get the separation wrong for all 34,000, and 49 cars are few for many parameters. Restrict the study to three or four parameters at the rear, compute some hundred cheap runs, and about 45 resolved ones at a subset of the same points as a check and correction.

   </details>

3. In a test set the drag has a standard deviation of 18 counts. A model reports $R^2 = 0.96$. What is its RMS error? On a set with a standard deviation of 6 counts, what $R^2$ belongs to the same error?

   <details><summary>Answer</summary>

   $18\sqrt{0.04} = 3.6$ counts. On the narrow set $R^2 = 1 - (3.6/6)^2 = 0.64$. The model is the same, only the cars are more alike. Quote errors in counts.

   </details>

## References

- S. R. Ahmed, G. Ramm and G. Faltin, "Some salient features of the time-averaged ground vehicle wake", SAE Technical Paper 840300, 1984.
- N. Ashton, D. C. Maddix, S. Gundry and P. M. Shabestari, "AhmedML: High-fidelity computational fluid dynamics dataset for incompressible, low-speed bluff body aerodynamics", arXiv:2407.20801, 2024a.
- N. Ashton et al., "DrivAerML: High-fidelity computational fluid dynamics dataset for road-car external aerodynamics", arXiv:2408.11969, 2024b.
- N. Ashton et al., "WindsorML: High-fidelity computational fluid dynamics dataset for automotive aerodynamics", arXiv:2407.19320, 2024c.
- M. Elrefaie, F. Morar, A. Dai and F. Ahmed, "DrivAerNet++: A large-scale multimodal car dataset with computational fluid dynamics simulations and deep learning benchmarks", *NeurIPS 2024, Datasets and Benchmarks Track*, arXiv:2406.09624, 2024.
- M. Elrefaie, A. Dai and F. Ahmed, "DrivAerNet: A parametric car dataset for data-driven aerodynamic design and prediction", *Journal of Mechanical Design* 147(4), 041712, 2025. arXiv:2403.08055.
- A. I. Heft, T. Indinger and N. A. Adams, "Introduction of a new realistic generic car model for aerodynamic investigations", SAE Technical Paper 2012-01-0168, 2012.
- W.-H. Hucho (ed.), *Aerodynamics of Road Vehicles*, 4th ed., SAE International, 1998.
- J. Katz, *Automotive Aerodynamics*, Wiley, 2016.
