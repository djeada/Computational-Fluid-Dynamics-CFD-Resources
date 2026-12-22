# Machine Learning for Flow Analysis and Modelling

What can be learned from flow data, and how can one tell whether it was learned? These notes take one task each. All of them compare the learned method with a classical one, and show a case in which it fails. The figures come from small computations with known answers.

The order is free. If in doubt, begin with the first two. They build on [proper orthogonal decomposition](../../numerical/pod/pod_intro.md) and [reduced-order models](../../numerical/rom/README.md).

1. [Flow Feature Extraction](./feature_extraction.md) turns a film of a flow into a few numbers, sorts its images into kinds, and finds the best places for a few sensors.
2. [Modeling Flow Dynamics](./flow_dynamics.md) looks for the rule that leads from one state to the next, with Koopman observables, sparse regression and networks, and shows why a small one-step error promises little.
3. [Machine-Learned Turbulence Closures](./ml_turbulence_closures.md) explains how a Reynolds stress that is right to 1% can give a velocity that is wrong by 100%, and which rules a learned model must obey.
4. [Machine Learning in Particle Image Velocimetry](./particle_image_velocimetry.md) measures velocities by comparing patches of two photographs, finds the hidden errors of the method, and asks what a network adds.
5. [Super-Resolution and Flow Cleansing](./superresolution_and_flow_cleansing.md) separates what can be recovered from a coarse or noisy field from what is only invented.
6. [Optimization with CFD and Machine Learning](./optimization.md) derives the adjoint gradient and expected improvement, and finds Rayleigh's stepped bearing with 154 linear solves.

The general machinery of training and testing is in the [fundamentals](../fundamentals/README.md). An application to vehicles follows in the [case study on automotive aerodynamics](../automotive_aerodynamics/README.md).
