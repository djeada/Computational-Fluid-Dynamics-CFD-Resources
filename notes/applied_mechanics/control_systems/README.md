# Control Systems

How does a car keep its speed uphill, a tank its level, a drone its balance, when nobody can say in advance what will disturb them? They measure, compare and correct. These notes follow that loop: how to describe the machine inside it, why a correction can make things worse, and how to choose one that does not. They assume differential equations and complex numbers; the oscillator they lean on is in [Vibrations](../dynamics/vibrations.md).

1. [Introduction to Control Systems](./intro.md) builds a cruise control, names the parts of a loop, and shows what happens when the engine answers a second late.
2. [System Modeling](./system_modeling.md) turns tanks, motors and heaters into transfer functions and state equations, and tests how far a linear model of a tank can be trusted.
3. [Stability Analysis](./stability_analysis.md) follows the poles of a loop as its gain rises, finds the limit without computing them, and warns against cancelling an unstable pole.
4. [Frequency Response](./frequency_response.md) sends sine waves around the loop, measures its distance from instability with Bode and Nyquist plots, and shows what a delay costs.
5. [Feedback Control](./feedback_control.md) explains why feedback makes a poor amplifier exact, what errors remain, and how lead and lag networks trade speed against calm.
6. [PID Controllers](./pid_controllers.md) treats the controller used most of all: its three terms, how to tune them, and what goes wrong with a limited heater or a noisy sensor.
