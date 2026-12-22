# Automotive Aerodynamics Case Study

Can a model trained on simulations tell a designer, within seconds, what a change of shape does to the drag of a car? These notes follow such a project from beginning to end. Almost every step comes down to the same question: how to resolve differences of a few drag counts with data that are themselves less accurate than that.

Read the overview first. The other notes follow the order of the work, and each can be read alone. All examples are synthetic or illustrative unless a source is given.

1. [Overview](./ml_process.md) says what a drag count is worth, what simulations cost, and which public datasets exist, with their sizes and licences.
2. [Deformation Parameters and Shape Morphing](./deformation_parameters.md) turns one car into many, and finds parameters that are redundant or have no effect.
3. [Design of Experiments and Dataset Construction](./datasets.md) decides how many designs are needed, how to split them, and what the failed runs do to the model.
4. [Building and Validating a Mesh Dataset](./dataset_of_meshes.md) keeps 500 meshes equally good and finds the bad one among them.
5. [Generating CFD Training Data](./generating_cfd_datasets.md) chooses turbulence model, mesh, iteration and averaging so that the error is the same for all cars.
6. [Output Data](./output_data.md) goes from pressures to drag, and puts an error bar on every label.
7. [Training and Evaluating Surrogates Across Vehicle Designs](./model_training.md) asks what an error means for a decision, and what happens on a new kind of car.

The methods behind them are explained elsewhere: [surrogate models and sampling](../../numerical/surrogates/README.md), [training and validation](../fundamentals/training_and_validation.md), [turbulence modelling](../../numerical/cfd/turbulence_modeling.md), [verification](../../numerical/cfd/verification_and_validation.md) and [optimization](../flow/optimization.md).
