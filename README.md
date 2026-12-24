# The negative vector-valued Borell inequality in dimensions five and higher

**Tyler Mills**  ·  Mathematical preprint  ·  v1.0.0  ·  23 December 2026

[![DOI 10.5281/zenodo.25589762](https://zenodo.org/badge/DOI/10.5281/zenodo.25589762.svg)](https://doi.org/10.5281/zenodo.25589762)

[**Read the paper**](negative-borell.pdf) &nbsp;·&nbsp; [Reader’s guide](GUIDE.md) &nbsp;·&nbsp; [Verify the computations](VERIFICATION.md) &nbsp;·&nbsp; [LaTeX source](paper/negative-borell.tex) &nbsp;·&nbsp; [Cite](CITATION.cff)

**How far apart can one function send two negatively correlated Gaussian inputs?** Imagine receiving eight numbers and having to return a point in the five-dimensional unit ball. You may use all eight numbers, mix them nonlinearly, or ignore some. Apply the same rule to both inputs and measure the squared distance between the outputs.

An optimal rule is simple. Keep five orthogonal coordinates and divide the resulting vector by its length. The paper proves that every optimizer has this form, up to a change of coordinates and a set of Gaussian measure zero. It also quantifies how close a nearly optimal rule must be to one such projection.

![The gap between the minimum noise stability and the elementary bound minus s. Curves for 5, 10 and 20 outputs vanish at both ends. At s equal to 0.8 the gap for five outputs is about 0.03536.](figures/correlation-gap.svg)

At correlation $-0.8$, the minimum expected inner product for five outputs is about $-0.76464$. The largest expected squared distance is about **3.52927**. The shaded interval starts at $s=3/5$, the bound in [Heilman’s Theorem 2.1](https://arxiv.org/abs/2608.00333v1) for $k>3$. [How to read the curves](GUIDE.md#reading-the-figure)

## The result

Let $m\ge k\ge5$ and $0<s<1$. Take independent standard Gaussian vectors $X,Z$ in $\mathbb R^m$ and put $Y=-sX+\sqrt{1-s^2}Z$. For any $k\times m$ matrix $J$ with orthonormal rows, write $P_J(x)=Jx/\lVert Jx\rVert$. Every measurable map $F$ into the closed unit ball in $\mathbb R^k$ satisfies

$$
\mathbb E\big[F(X)\cdot F(Y)\big]
\ \ge\ \mathbb E\big[P_J(X)\cdot P_J(Y)\big]
\ =\ -f_k(s).
$$

**Equality** holds exactly for the maps $P_J$ almost everywhere. The right side is independent of the choice of $J$.

**Stability** measures how much the map itself can change when the objective changes only a little. Write $D$ for the difference between the two sides. For fixed $s$,

$$
\inf_J \mathbb E\lVert F(X)-P_J(X)\rVert^2
\ \le\ C_{k,s} D^{k/(k+1)} .
$$

The exponent is sharp. The constant is independent of the number of input coordinates. [Theorem 1.1](paper/introduction.tex) gives the uniform two-term estimate as the correlation varies, including the approach to $-1$.

## Where the proof advances the problem

[Hwang, Neeman, Parekh, Thompson and Wright](https://arxiv.org/abs/2111.01254v3) formulated the conjecture and proved the case $m=k$. [Heilman](https://arxiv.org/abs/2608.00333v1) established a range for arbitrary $m\ge k$. For $m>k\ge5$, the preprint extends the inequality through the remaining interval $3/5<s<1$. The unrestricted cases $k=2,3,4$ lie outside its scope.

The extra inputs create the main difficulty. In dimensions five and six, the average over a sphere can violate the quadratic inequality one would like to prove. A unit vector field cannot choose that average freely. The proof uses the other spherical harmonics of the same field to control the loss.

| To explore | In the paper | Source |
| --- | --- | --- |
| The problem and the eight-input example | §1 · pp. 1–2 | [Statement](paper/introduction.tex) |
| Why a scalar comparison fails | `2–3 · pp. 3–7 | [Plane selection](paper/reduction.tex) · [Radial bounds](paper/radial.tex) |
| The proof for six or more outputs | §4 · pp. 7–8 | [Higher dimensions](paper/higher.tex) · [Appendix A](paper/appendices/six.tex) |
| What changes in dimension five | §5 · pp. 9–12 | [Main argument](paper/five.tex) · [Appendices B–E](paper/appendices/) |
| Sharpness and the two endpoint inequalities | §6 · pp. 12–14 | [Stability](paper/stability.tex) |

## Reproducing the finite checks

With Python 3.12 in an isolated environment, run from the repository root

```sh
python -m pip install -r verification/requirements.txt
python verification/certify.py
```

The eight programs check finite inequalities used in Appendices A–E. The [verification guide](VERIFICATION.md) explains their arithmetic assumptions, how the calculations fit into the proof and how to rebuild the PDF. The [reference output](verification/reference.txt) records a successful run.

---

**Review status** &nbsp; This is a computer-assisted preprint awaiting independent peer review. The programs do not verify the entire proof. See the [contribution statement](CONTRIBUTIONS.md) for the role of AI assistance and [citation metadata](CITATION.cff) for attribution.

## Licenses

The preprint, figures and explanatory text use [CC BY 4.0](LICENSES/CC-BY-4.0.txt). The original code uses [Apache 2.0](LICENSES/Apache-2.0.txt). See [license scope and attribution](LICENSE.md).
