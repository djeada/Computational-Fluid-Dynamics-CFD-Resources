# Neural Networks for Flow Prediction

Four ways to get a flow field out of a neural network. They differ in what the network is given, a table of numbers, a mesh, an equation or a whole function, and in how they fail.

1. [Neural-Network Surrogates for Aerodynamics](intro.md): how to describe a shape to a network, how to measure its error, and how many questions it must answer before it has paid for itself.
2. [Graph Neural Networks for CFD](graph_neural_networks.md): working directly on the mesh, with messages that behave like fluxes, and why pressure is difficult.
3. [Physics-Informed Neural Networks](pinns.md): solving the equation by training, where this loses to finite differences, and where it wins.
4. [Neural Operators](neural_operators.md): learning the map from one function to another, on any grid but not for any input.

Start with 1. The other three are independent of each other. All of them assume the [fundamentals](../fundamentals/README.md).
