# Proper Orthogonal Decomposition

Which few patterns describe thousands of flow fields best, how are they computed, and what can be done with them? These notes answer the three questions for proper orthogonal decomposition (POD), the workhorse for finding coherent structures, compressing data and building [reduced-order models](../rom/rom.md).

Read the first note for the idea and what the results mean. The second and third derive the method, first in a plane where everything can be drawn and then for a full field. The fourth and fifth are about computing it, and the last is an application that can be read on its own after the first.

1. [Proper Orthogonal Decomposition](pod_intro.md) introduces modes as the winners of a competition for captured energy, applies them to a computed cylinder wake, and explains how many to keep and how they can mislead.
2. [Two-Point POD: A Worked Example](derivation_in_2d.md) finds the modes of two velocity probes as the axes of a cloud of points and shows how a wrong calibration turns them.
3. [POD for N Points](derivation_in_n_dim.md) carries the derivation to full fields, proves the four basic properties, and weights the points of a stretched mesh.
4. [POD and the Singular Value Decomposition](pod_vs_svd.md) identifies modes with singular vectors, shows what is lost by squaring the data, and compares algorithms by cost.
5. [The Method of Snapshots](snapshot_pod.md) replaces the eigenvalue problem of the mesh by one of the size of the record and discusses which snapshots to take.
6. [Gappy POD](gappy_pod.md) reconstructs whole fields from incomplete data and shows where to put sensors.
