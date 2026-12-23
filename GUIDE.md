# A guide to the proof

[Repository](README.md) · [Paper](negative-borell.pdf) · [Computational checks](VERIFICATION.md)

## Start with eight coordinates

Take two Gaussian inputs with eight coordinates apiece. Each corresponding pair has correlation $-0.8$, and different coordinate pairs are independent. A rule must send each input to a point of length at most one in five dimensions. Both inputs go through the same rule.

Keep the first five coordinates of each input and normalize them separately. Their expected inner product is about $-0.764635$. Since each output has length one, their expected squared separation is about $2-2(-0.764635)=3.52927$.

What could the last three coordinates buy? They might let the rule change which direction it chooses according to the part of the input it discarded. Theorem 1.1 says that no such choice can improve the answer. The only freedom at equality is to choose a different fixed orthonormal set of five coordinates, up to changes on a null set.

For a ball-valued rule $F$, a smaller norm can also reduce the separation. Write $D$ for its noise stability minus the minimum. The exact loss is

$$
\underbrace{2+2f_k(s)-\mathbb E\lVert F(X)-F(Y)\rVert^2}_{\text{loss in squared separation}}
=2\big(1-\mathbb E\lVert F(X)\rVert^2\big)+2D.
$$

Both terms on the right are nonnegative. This identity explains why the same maps solve both optimization problems.

## How to follow the argument

The first fourteen pages contain the main proof. Readers interested in stability can go from Proposition 2.1 and equation (2.2) directly to §6. Readers checking the computer-assisted part should start with the two estimates on page 11, then follow the [verification table](VERIFICATION.md#what-each-program-checks).

### 1. Choose a plane before estimating the error

Write the input as $(r\omega,y)$. The vector $\omega$ is its direction in a chosen $k$-dimensional plane, $r$ is its length there, and $y$ contains the unused coordinates. The plane may depend on the map. Lemma 2.2 selects one that cancels a weighted correlation between the output and $y$.

Section 2 first takes the odd part of the original map. An extra independent Gaussian coordinate then lets the proof replace missing length by a perpendicular component while preserving the cancellation. All comparisons can now be made on unit vectors. Averaging over that coordinate brings the estimate back to the original map.

### 2. Identify the obstruction

At each $r,y$, split the unit field into its spherical average, its linear part and its higher spherical harmonics. The average need not vanish. An odd map changes sign when **both** $\omega$ and $y$ are reversed, and averaging over $\omega$ alone leaves $y$ untouched.

On page 5 a specific scalar test fails in dimensions five and six when $s$ approaches one. The divergent term has coefficient

$$
\frac{(k-2)^2}{4}-(k-1),
$$

which is $-7/4$ at five and $-1$ at six. A proof that estimates this component in isolation loses information. A large mean leaves less room for the rest of a unit vector field. The estimates exploit that constraint.

### 3. Use the same comparison on every sphere

The matrix $A$ in Proposition 2.1 must work at every radius and every value of $y$. Allowing a fresh matrix on every sphere would miss changes of orientation across the input.

| Output dimension | How the spherical mean is controlled | Details |
| --- | --- | --- |
| $k\ge7$ | A comparison of gamma integrals has the required sign. | [§4.1](paper/higher.tex) |
| $k=6$ | The even and odd angular parts are pointwise perpendicular. A bound on the singular values of $A$ turns this into an averaged inequality. | [§4.2](paper/higher.tex) and [A](paper/appendices/six.tex) |
| $k=5$ | Three estimates cover successive ranges of the correlation. | [§5](paper/five.tex) and [B–E](paper/appendices/) |

In the last range for five outputs, $B$ is the squared mean, $T$ is the squared error in the linear part and $R$ is the mass in higher degrees. Their sum is exactly the mean squared error from $A\omega$.

The order of choices in §5.3 matters. Fix $A$ first. The angular estimate chooses two parameters using only $A$. The radial estimate can choose a mixture of rows from (5.2) at each radius. The angular estimate works for **every** mixture, even one depending on the field. This is why the two estimates can be combined.

### 4. Locate the sharp exponent

A weighted bound becomes weaker near the origin of the selected plane. Reverse the output only where the projected length is at most $h$. This changes the direction on a set of probability of order $h^k$. For fixed correlation it costs at most a constant times $h^{k+1}$ in the objective. Any bound of squared distance by a power of the deficit must therefore have exponent at most $k/(k+1)$.

Section 6 proves that this exponent is attained. A second example, a small smooth stretch along one axis followed by normalization, explains the other term in (1.1) as $s$ approaches one. The two limiting inequalities on page 14 concern the first Gaussian Hermite level and the Gaussian Dirichlet energy.

## Reading the figure

For noise correlation $-s$, the Hermite multipliers are $(-s)^j$ for degrees $j\ge0$. Each is at least $-s$, and a ball-valued map has squared norm at most one. This gives the elementary bound $S_{-s}(F)\ge-s$. The figure plots the gap from that bound to the actual minimum, $s-f_k(s)$. It is a graph of projection values. The optimality argument is in the paper.

![Noise stability above the Hermite bound for three output dimensions](figures/correlation-gap.svg)

The shaded side is the range $3/5<s<1$ in the theorem, with the endpoint shown by continuity. For $m>k$ it lies beyond the general $k>3$ range of [Heilman, Theorem 2.1](https://arxiv.org/abs/2608.00333v1). At $s=0$ every mean-zero map minimizes the inner product. At $s=1$ every odd sphere-valued map does. The rigidity statement concerns the open interval.

### Reproducing the curves

The projection formula in [Hwang et al., Proposition 7.17](https://arxiv.org/abs/2111.01254v3) can be written

$$
f_k(s)=a_k s\sum_{n=0}^{\infty}
\frac{(1/2)_n^2\,s^{2n}}{(1+k/2)_n\,n!},
\qquad
a_k=\frac{2\Gamma((k+1)/2)^2}{k\Gamma(k/2)^2},
$$

where $(a)_n$ is the rising factorial. For a direct check, integrate the degree-one kernel in §2 over both radii. Its series gives $a_k s (1-s^2)^{k/2}$ times the hypergeometric function with upper parameters $(k+1)/2,(k+1)/2$, lower parameter $1+k/2$ and argument $s^2$. Euler’s transformation gives the series above.

Run `python figures/curve.py` to regenerate the [SVG](figures/correlation-gap.svg) using the Python standard library. The [script](figures/curve.py) takes 501 equally spaced samples per curve and uses the exact endpoint values zero and one. In the interior, successive series terms have ratio at most $s^2$. Dividing the next term by $1-s^2$ gives a tail bound in exact arithmetic. The script stops when this bound is at most $10^{-14}$ and uses ordinary floating point for drawing. No certificate depends on the plot.
