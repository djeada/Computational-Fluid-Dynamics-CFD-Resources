# Machine Learning for CFD

A simulation of a car can take a day on a large computer. A trained network predicts its drag in milliseconds. When can one believe it? These notes explain how such models work, and spend as much time on how they fail. Every method is tried on a small problem with a known answer, next to the classical method it is meant to replace. Sometimes the classical method wins, and then the notes say so.

You need the basics of CFD ([Why CFD](../numerical/cfd/intro.md)) and linear algebra up to the singular value decomposition. No experience with machine learning is assumed. The scripts build and train the models with NumPy and SciPy, so that nothing is hidden in a library.

## The Parts

| Part | The question it answers |
| --- | --- |
| [Introduction](./intro.md) | Where in a CFD project can learning help, and when does it pay? |
| [Fundamentals](./fundamentals/README.md) | How does a network learn, and how do we find out whether it has? |
| [Neural Networks for Flow Prediction](./neural_networks/README.md) | How do we predict a flow from a shape, a mesh or an equation? |
| [Flow Analysis and Modelling](./flow/README.md) | What can be learned from flow data, from wakes to turbulence models? |
| [Geometry and Meshes](./geometry/README.md) | How does a shape become numbers, and where should the cells be? |
| [Automotive Aerodynamics](./automotive_aerodynamics/README.md) | What does a whole project look like, from the first design to a tested model? |

## Where to Begin

Read the introduction and the two notes on fundamentals. The rest depends on what you have:

- **A table of designs and their drag:** first [kriging](../numerical/surrogates/kriging.md), which is hard to beat with few simulations, then [Neural-Network Surrogates](./neural_networks/intro.md).
- **Many flow fields:** [proper orthogonal decomposition](../numerical/pod/pod_intro.md) and [reduced-order models](../numerical/rom/README.md), then [Feature Extraction](./flow/feature_extraction.md) and [Flow Dynamics](./flow/flow_dynamics.md).
- **An equation and a few measurements:** [Physics-Informed Neural Networks](./neural_networks/pinns.md).
- **A project to plan:** the [automotive case study](./automotive_aerodynamics/README.md), in order.

If you read only one note, let it be [Training and Validation](./fundamentals/training_and_validation.md). Most of the mistakes in this field are explained there.
