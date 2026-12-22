# Machine Learning on CAD Geometry

Two airfoils lie on the table. What is the airfoil halfway between them? For numbers the question is trivial: halfway between 2 and 4 is 3. For shapes it is not even clear what the question means.

A learning method needs an answer. It compares shapes, averages them, and moves from one to the next in small steps, and all of this it can only do with lists of numbers. So before anything is learned, somebody has to decide how a shape becomes a list. This decision determines what the method can learn, which new shapes it can propose, and whether those can be built. This note is about making it well. How the lists are then used to predict a flow is described in [Neural-Network Surrogates](../neural_networks/intro.md).

## Halfway between Two Airfoils

![Mean of two thin airfoils formed from their parameters, their coordinates and their distance fields](../../../scripts/plots/surrogate_input_representations/shape_averages.png)

The gray lines are the sections NACA 0006 and NACA 6406. Both are $`6\%`$ thick. The first is symmetric and the second is strongly curved. We take the mean in three ways.

*Of the parameters* (top). Thickness $`6\%`$ and $`6\%`$ gives $`6\%`$, camber 0 and 6 gives 3. The mean is NACA 3406, a proper airfoil.

*Of the coordinates* (middle). Points with the same number along the outline are averaged. The result is nearly the same. It works because the outlines were numbered in the same way. Had we started one of them at the nose and the other at the tail, the mean would have been a useless tangle.

*Of the distance fields* (bottom). Each airfoil is described by the distance $\phi$ from every point in the plane to its surface, negative inside. This description needs no numbering at all. But the mean of the two fields has its interior only in the front part. The rear two thirds of the airfoil are gone.

We can see why by hand. Take two plates of half thickness $t$ at a distance $d$ from each other. At a point between their centres, at the distance $s$ from the first, the two fields are $s - t$ and $(d - s) - t$. Their mean is

$$
\bar\phi = \frac{d - 2t}{2}
$$

and this does not depend on $s$. If the plates overlap, $d < 2t$, the whole space between the centres is inside. If there is a gap, all of it is outside, and there is no body left. The airfoils above are $0.06$ thick, so the body ends where their centre lines are $0.06$ apart, near $x = 0.36$.

Nothing here depends on machine learning, and that is the point. A network that works with distance fields has to learn to avoid what the simple average does. A model that works with parameters gets it right without learning.

## Descriptions with Few Numbers

### Formulas

The best list is a short one in which every entry means something. The *class-shape transformation* of Kulfan (2008) describes each side of an airfoil as

```math
\frac{y}{c} = \sqrt\psi\,(1 - \psi)\, S(\psi),
\qquad \psi = \frac{x}{c}
```

The root makes a round nose and the factor $1 - \psi$ closes the trailing edge. The function $S$ is a polynomial whose coefficients are the design variables.

**Example.** The simplest choice is a constant, $S = A$. The thickness is largest where the derivative of $\sqrt\psi(1 - \psi)$ vanishes, which gives $1 - \psi = 2\psi$, or $\psi = \frac{1}{3}$. There the factor is $0.385$. A section with $`12\%`$ thickness has a half-thickness of $0.06$, so $A = 0.156$. The nose radius is $A^2/2 = 0.012$ chords.

One number has fixed everything at once: thickness, its position, and the nose. A designer wants to choose them separately, so $S$ gets more coefficients, typically five to nine for each side.

### Deforming a Block

For a car there is no formula. One takes an existing car and deforms it. In *free-form deformation* (Sederberg and Parry, 1986) the body is embedded in a block of rubber, a lattice of control points $\mathbf{P}_{ijk}$. If the control points move, everything inside moves smoothly with them:

```math
\mathbf{X}(s, t, u) = \sum_{i,j,k}B_i(s)\, B_j(t)\, B_k(u)\,\mathbf{P}_{ijk}
```

where $s, t, u$ are the coordinates of a point in the block and the $B_i$ are Bernstein polynomials. The displacement of a surface point is a linear function of the moves of the control points. The mesh can be moved along, so that no new one is needed. If neighbouring control points pass each other, the rubber folds over itself and the shape becomes invalid. See [Deformation Parameters](../automotive_aerodynamics/deformation_parameters.md).

### Letting the Data Choose

If many shapes with corresponding points exist, the directions in which they vary can be computed. Write all coordinates of a shape as one long vector $\mathbf{s}$. Principal component analysis finds the mean $\bar{\mathbf{s}}$ and the few directions $\boldsymbol\phi_k$ that describe the differences best:

$$
\mathbf{s} \approx \bar{\mathbf{s}} + \sum_{k=1}^Ka_k\boldsymbol\phi_k
$$

This is [POD](../../numerical/pod/pod_intro.md) with shapes in place of flow fields. The coefficients $a_k$ are the short list.

![Principal components of 200 NACA airfoils: share of variance, mean shape, first three modes and error for unseen airfoils](../../../scripts/algorithms/airfoil_shape_pca/airfoil_shape_pca.png)

Two hundred NACA sections with random camber, camber position and thickness were used. The first mode makes the section thicker or thinner, the second bends it, the third moves the camber forward and back. Three modes contain $`99.89\%`$ of the variance. For 100 new sections the mean error is $4.4 \times 10^{-4}$ chords with three modes and $1.2 \times 10^{-4}$ with four.

The method has found the three parameters that we put in. A fourth mode is needed for accuracy, because the position of the camber enters the shape nonlinearly, and a straight direction can follow a curved family only for a short way.

Two conditions are easily overlooked. The points must correspond, as with the coordinate average above. And all shapes must have the same position and size, or the first modes describe how carelessly the files were exported.

## Descriptions for Any Shape

If shapes come from many sources, no common list of points exists.

An *autoencoder* is a network with a bottleneck. It reduces a shape to a short code $\mathbf{z}$ and tries to restore the shape from it. With linear layers it does the same as principal components. With nonlinear ones it can follow curved families with fewer numbers. The *variational* form (Kingma and Welling, 2014) blurs the codes during training, so that the regions between known shapes are used too and codes halfway between two shapes give something sensible.

A network can also represent the distance field itself: it receives a point $\mathbf{x}$ and a code $\mathbf{z}$ and returns $\phi$. This is the idea of DeepSDF (Park et al., 2019). The surface is where $\phi = 0$. It has no holes, provided the field is continuous and the body does not touch the edge of the box. That is worth much, since a collection of points has no inside. On the other hand, sharp edges become round, and small detached blobs may appear.

Finally, a network can work on the CAD model as the engineer built it, a list of faces, edges and their connections. UV-Net (Jayaraman et al., 2021) and BRepNet (Lambourne et al., 2021) were developed for this, mainly to recognize features such as holes and fillets. DeepCAD (Wu et al., 2021) goes the other way and generates the sequence of sketches and extrusions that makes up a part. The result is a real CAD model, but only of parts that can be made with these operations. A car body cannot.

The price of all these methods is that the code means nothing to a human. No entry of $\mathbf{z}$ is "roof height". If the wheelbase must stay fixed, this has to be demanded in some other way.

## Close in Shape, Far in Flow

An autoencoder is trained to restore shapes with a small error. What is a small error?

A common measure is the *Chamfer distance*. For two sets of points, take for each point the distance to the nearest point of the other set, square it, average, and add the results of both directions.

**Example.** The true points are $(0, 0)$ and $(1, 0)$. The restored ones are $(0, 0.1)$, $(1, 0)$ and $(2, 0)$. From the true points to the restored ones, the squared distances are $0.01$ and $0$, with the mean $0.005$. In the other direction they are $0.01$, $0$ and $1$, with the mean $0.337$. The sum is $0.342$. The first direction alone would have missed the extra point entirely.

This measures the geometry. Does it measure what matters for the flow?

![Pressure on an airfoil with a broad bulge and with short ripples of the same root-mean-square size](../../../scripts/plots/surrogate_input_representations/shape_error_and_pressure.png)

Two wrong copies of a NACA 2412 section are compared. In one, the upper side has a single broad bulge. In the other it has short ripples. Both are off by the same root-mean-square distance, one thousandth of the chord. That is one millimetre on a wing of one metre. By any geometric measure the copies are equally good.

The pressure, computed with a panel method, disagrees. For the bulge the curves cannot be told apart. The error in $C_p$ is $0.009$. For the ripples it is $0.17$, and single peaks are off by $0.75$.

An estimate explains it. A wavy wall with amplitude $a$ and wavelength $\lambda$ changes the pressure in a uniform flow by up to

```math
\Delta C_p = 2\, \frac{2\pi a}{\lambda}
```

What counts is the slope of the wave, not its height. A ripple twelve times shorter is twelve times worse. In a real flow each of these pressure rises may trigger transition or separation, which the panel method does not even know about.

Interestingly, the lift says the opposite. It changes by $0.009$ for the bulge and only by $0.003$ for the ripples, because their effects cancel. So neither the distance between shapes nor a single force is a sufficient test. A decoder should be judged by the slopes and curvatures of its shapes, and in the end by the flow around them.

## Can It Be Meshed?

A generated shape that looks perfect on the screen may be impossible to mesh. Some checks are cheap and should run automatically.

*Is it closed?* In a triangulated closed surface each edge belongs to exactly two triangles. For such a surface with $V$ vertices, $E$ edges and $F$ triangles,

$$
V - E + F = 2 - 2g
$$

where $g$ is the number of handles, 0 for a ball and 1 for a ring.

*Does it have an inside?* The volume follows from the triangles alone:

$$
\mathcal{V} = \frac{1}{6}\sum_{\text{triangles}}\mathbf{v}_1 \cdot
(\mathbf{v}_2 \times \mathbf{v}_3)
$$

where the vertices of each triangle are ordered counter-clockwise as seen from outside.

**Example.** A tetrahedron has the corners $(0, 0, 0)$, $(1, 0, 0)$, $(0, 1, 0)$ and $(0, 0, 1)$. It has $V = 4$, $E = 6$ and $F = 4$, and $4 - 6 + 4 = 2$: closed, without handles. In the sum, the three faces that touch the origin give zero. The slanted one gives $\mathbf{e}_1 \cdot (\mathbf{e}_2 \times \mathbf{e}_3) = 1$. So $\mathcal{V} = \frac{1}{6}$, which is right.

Now remove the slanted face. The sum is $0$. Move the open body up by 1, and the sum becomes $-\frac{1}{6}$. A volume that changes when the body is moved is a sure sign of a hole. If instead the sum is negative and does not change, the surface is closed but turned inside out.

*Does it cut through itself?* Test whether triangles that are not neighbours intersect. This is the most expensive check, and the one that large deformations fail most often.

*Is it thick enough?* A gap or a wall thinner than a few cells will be closed, or blocked, or meshed badly.

These tests say whether a shape can be simulated. They do not say whether it can be built, or whether it is a car.

## What to Choose

If all designs are variations of one body, deform that body and use the deformation parameters as inputs. This covers most of industrial practice, and all shapes have the same mesh topology. If there are many corresponding shapes and no parameters, use principal components. Nonlinear codes are worth the trouble only if principal components need too many modes. This can be checked in a minute. Graphs and point clouds are for collections of unrelated shapes, and they need far more data.

Always try the shortest list first. With 200 simulations, a model with 5 inputs has a chance. One with 500 has none, however good the network.

## Related Scripts

- [Surrogate Input Representations](../../../scripts/plots/surrogate_input_representations/): four descriptions of an airfoil, the three averages, and two errors of equal size with their pressure.
- [Airfoil Shape PCA](../../../scripts/algorithms/airfoil_shape_pca/): principal components of a family of airfoils.
- [Vehicle Profile Morphing](../../../scripts/algorithms/vehicle_profile_morphing/): morphs the side profile of a car by free-form deformation, checks six design parameters for redundancy, carries a surrounding mesh along with radial basis functions, and thins out the profile.

## Exercises

**Exercise 1.** Where do the centre lines of NACA 0006 and NACA 6406 lie $0.06$ apart, if one neglects the thickness distribution? The camber line in front of $x = 0.4$ is $y_c = \frac{0.06}{0.16}(0.8x - x^2)$. Why does the body in the figure end earlier?

<details>
<summary>Answer</summary>

The camber reaches $0.06$ only at its maximum, $x = 0.4$.

The body ends where the camber equals the local thickness, which has its maximum of $0.06$ at $x = 0.3$ and is slightly smaller behind it. The two curves cross at about $x = 0.36$. Behind it the camber exceeds the thickness everywhere, and there is a gap.

</details>

**Exercise 2.** Two decoded car bodies have $`20\,000`$ triangles each, and every edge belongs to two triangles. The first has $`10\,002`$ vertices, the second $`10\,000`$. What is wrong with the second?

<details>
<summary>Answer</summary>

Each triangle has three edges and each edge is shared by two, so $`E = 30\,000`$. The first body gives $`10\,002 - 30\,000 + 20\,000 = 2`$ and $g = 0$. The second gives $0$ and $g = 1$.

It has a handle, a tunnel through the body or two parts that have grown together. Unless a duct was intended, it should be rejected.

</details>

**Exercise 3.** A surface has waves with an amplitude of 0.1 mm and a wavelength of 20 mm. Estimate $\Delta C_p$. What amplitude would be allowed for a wavelength of 200 mm with the same effect?

<details>
<summary>Answer</summary>

$\Delta C_p = 4\pi \times 0.1/20 = 0.063$. For a wave ten times longer the amplitude may be ten times larger, 1 mm.

The tolerance on a surface should therefore depend on the wavelength. The root-mean-square distance used in training treats both alike.

</details>

**Exercise 4.** Why does a single mode suffice for any change of thickness in the NACA family, but not for a change of the camber position $p$?

<details>
<summary>Answer</summary>

The thickness distribution is $t$ times a fixed function. Changing $t$ moves the shape vector along one straight line.

The camber line depends on $p$ through $1/p^2$ and through the place where its two pieces meet. As $p$ varies, the shape vector moves along a curve. A curve needs several straight directions, the more, the longer the piece is.

</details>

**Exercise 5.** A variational autoencoder adds to its loss, for each entry of the code with mean $\mu$ and standard deviation $\sigma$, the penalty $\frac{1}{2}(\mu^2 + \sigma^2 - 1 - \ln\sigma^2)$. Where is it smallest? Evaluate it for $\mu = 0.5$, $\sigma = 0.8$. What happens if the penalty is given a very small weight?

<details>
<summary>Answer</summary>

It is zero for $\mu = 0$ and $\sigma = 1$ and positive otherwise. For the given values it is $\frac{1}{2}(0.25 + 0.64 - 1 + 0.446) = 0.168$.

Without the penalty the network chooses tiny $\sigma$ and spreads the codes far apart. Known shapes are restored perfectly, and the space between them is never visited in training. A code halfway between two shapes may then give anything.

</details>

## References

- Piegl, L., & Tiller, W., *The NURBS Book*, 2nd ed., Springer, 1997.
- Kulfan, B. M., "Universal Parametric Geometry Representation Method", *Journal of Aircraft* 45(1), 142–158, 2008.
- Sederberg, T. W., & Parry, S. R., "Free-Form Deformation of Solid Geometric Models", *Computer Graphics (Proceedings of SIGGRAPH '86)* 20(4), 151–160, 1986.
- Lorensen, W. E., & Cline, H. E., "Marching Cubes: A High Resolution 3D Surface Construction Algorithm", *Computer Graphics (Proceedings of SIGGRAPH '87)* 21(4), 163–169, 1987.
- Kingma, D. P., & Welling, M., "Auto-Encoding Variational Bayes", International Conference on Learning Representations (ICLR), 2014.
- Qi, C. R., Su, H., Mo, K., & Guibas, L. J., "PointNet: Deep Learning on Point Sets for 3D Classification and Segmentation", IEEE Conference on Computer Vision and Pattern Recognition (CVPR), 2017.
- Park, J. J., Florence, P., Straub, J., Newcombe, R., & Lovegrove, S., "DeepSDF: Learning Continuous Signed Distance Functions for Shape Representation", IEEE Conference on Computer Vision and Pattern Recognition (CVPR), 2019.
- Jayaraman, P. K., Sanghi, A., Lambourne, J. G., Willis, K. D. D., Davies, T., Shayani, H., & Morris, N., "UV-Net: Learning from Boundary Representations", IEEE Conference on Computer Vision and Pattern Recognition (CVPR), 2021.
- Lambourne, J. G., Willis, K. D. D., Jayaraman, P. K., Sanghi, A., Meltzer, P., & Shayani, H., "BRepNet: A Topological Message Passing System for Solid Models", IEEE Conference on Computer Vision and Pattern Recognition (CVPR), 2021.
- Wu, R., Xiao, C., & Zheng, C., "DeepCAD: A Deep Generative Network for Computer-Aided Design Models", IEEE/CVF International Conference on Computer Vision (ICCV), 2021.
