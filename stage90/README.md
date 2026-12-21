# The physical one-loop Ward cut on covariant operators

[Heat identities](PERIOD.md) · [Colour flow and the two endpoints](COLOUR.md) · [Connection example](CONNECTION.md) · [Evaluator](covariant.py) · [Checks](check.log)

Use the same two gauges, compact group, unitary representation, kinetic term and arbitrary superpotentials as in [Stages 88–89](../stage89/README.md). Let $s_{1,t}^{\rm cut}$ denote the **zero-form** source derivative of [Stage 82 (3)](../stage82/CUT.md) at the classical action, with minimal heat subtraction. The output here is $\pi_\infty s_{1,t}^{\rm cut}$, evaluated on the [bottom tree](../stage89/DEGREE.md#1-the-full-tree-background). This computes the odd contact in the untwisted BV theory at the selected rigid ghost as well as its split endpoint. It acts on the completed operators including their actual ordered connections. An independent order-one bulk interaction adds $\pi_\infty\{I^{(1)}_t,\mathcal O\}_K$. A finite source change adds the derivative of the [finite change formula](../stage82/CUT.md#1-which-cut-remains-after-the-subtraction). To obtain the charge on physical gauge classes retain the [gauge projection and lift terms](../stage85/LOOP.md#1-physical-lift-and-current).

## 1. From the physical cut to the holomorphic integral

Open the two insertion slots and follow the momentum in order. With $n$ bulk Hessians there is one marked BV contact and $n$ unmarked lines. Put the heat time of the contact equal to $\varepsilon$ and subtract its value at zero, keeping every other time fixed. This implements the lower Ward insertion. The loop transverse degree, the number of minus loop variables in a term, must be at least $n-2$. The [bound](PERIOD.md#1-the-cut-and-its-finite-support) gives the following exact surviving numerators. Each counted row includes its two ordered ends, the sequence of external backgrounds and the cut position.

| Gauge | One Hessian | Two | Three | Four or more |
|---|---:|---:|---:|---:|
| Standard | 0 | 176 | 90 | 0 |
| Split | 0 | 60 | 0 | 0 |

The split rows form 20 triples present unchanged in the standard gauge. On two outgoing plus symbols $p,k$, let the three successive shifts be $s_0=0,s_1=p,s_2=p+k$. Write $q$ for the incoming plus symbol on the first root and $J(q)$ for the supplied polynomial after substituting $p+k-q$ at the second root. The alternating two-component product $\det(p,k)=p_{\dot0}k_{\dot1}-p_{\dot1}k_{\dot0}$ uses the ordered dotted columns of Stage 23. For a cut on line $j$, its numerator is the common channel constant times
$$
 \det(q-s_l,q-s_m),\qquad (j,l,m)\ \mathrm{cyclic\ on}\ (0,1,2).
$$
At the Gaussian mean $q=\alpha_1p+\alpha_2(p+k)$ this is $\alpha_j\det(p,k)$, where $\alpha_i$ are the heat times divided by their sum. At zero cut time it vanishes. The factor $\alpha_j$ cancels the denominator of the positive cut. The three regions where $\alpha_j$ is least partition the triangle. Thus the universal remaining kernel, before the [channel and colour factors](COLOUR.md), is
$$
 \boxed{\displaystyle
 \frac{\det(p,k)}{16\pi^2}
 \int_{\substack{\alpha_1,\alpha_2\ge0\\\alpha_1+\alpha_2\le1}}
      J(\alpha_1 p+\alpha_2(p+k))\,d\alpha_1\,d\alpha_2 .}
$$
Twice the area integral is the unit-normalized Stage 24 density integral. The incoming exponential shifts the two output sites to $(1-\alpha_0)z_1+\alpha_0z_2$ and $\alpha_2z_1+(1-\alpha_2)z_2$. This derives the affine jet distribution without a planar trace.

The remaining standard-gauge rows require either a potential or active connections in the operator. All 21 four-line channels without a vector end have the antisymmetric cut of [PERIOD §3](PERIOD.md#3-removing-one-more-line). They reduce exactly to differences of triangle integrals. The 24 four-line channels with a vector end contain a single transverse derivative of the jet polynomial. The same weighted face integral computes them. In particular the latter vanish when both selected root slots have no derivatives.

## 2. Execute on an invariant tensor

Run `python3 -B research.py check 90`. For use from the repository root, run the following in Python. The example uses two opposite charges and selects the invariant product of the first multiplet. Components in the dictionaries enumerate slots in the specified basis.

~~~python
import sys
sys.path.insert(0, 'stage90')
import sympy as s
from covariant import Covariant

g = s.Symbol('g')
theory = Covariant({}, {(0,0,0):-s.I, (0,1,1):s.I}, g=g)
word = (('f',0,(0,)), ('g',0,()))
standard = theory.act(word)
split = theory.act(word, split=True)
~~~

Each input is a triple of code, component and tuple of ordered directions, outermost first. The codes `c,b,g,f` denote the Stage 23 ghost, completed curvature, barred scalar and completed spinor, respectively. The codes `dc0,dc1` include one initial ghost derivative. The code `F` denotes just the literal curvature in the plus plane, for use in commutators. Output slots have code, component and the two derivative counts. The result is a graded-commutative polynomial with the common $1/(16\pi^2)$ removed. Use `theory.linear` on a dictionary of words with their invariant coefficients. Use `opened.jet` for the differentiated open pair before colour contraction, and `opened.response` for an arbitrary polynomial on a prescribed channel.

The algorithm differentiates the ordered connections once and twice by Leibniz. Any term with more than two connection fields is killed, since an unselected $V_+$ has zero projection. The incoming covariant curvature has its quadratic commutator already included by `site`. Select every pair of actual positions once, move them to the front with the odd permutation sign, apply the kernel and append the spectators. Repeated odd output jets vanish. This evaluates all coupling degrees of the stated projected contact. It is distinct from the even change of representatives computed in [Stages 88–89](../stage89/README.md).
