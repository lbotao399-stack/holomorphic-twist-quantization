# Physical charge and composite operators

[Run two examples](research.py) · [Coefficient table](stage69/README.md) · [All-order source map](stage43/OPERATORS.md) · [Scientific rubric](SCORE.md)

## 1. Which calculation?

| Input | Output | Start here |
|---|---|---|
| Physical gaugino, spinor and curvature ends | [Connection Ward identity with the bulk counterterm](stage91/README.md), [all ordered open moments](stage91/contacts.py) |
| Odd physical heat cut, arbitrary gauge and matter tensors | [All ordered jets and the split affine kernel](stage90/README.md), [one fewer heat line](stage90/PERIOD.md), [covariant scalar–spinor calculation](stage90/CONNECTION.md) |
| Heat transport with arbitrary invariant superpotentials | [All additions to the covariant map](stage89/README.md), [degree bound](stage89/DEGREE.md), [triangle integral](stage89/TRIANGLE.md), [direct Ward identity](stage89/WARD.md) |
| Ordered covariant derivatives, all gauge and matter bottom letters | [One-loop heat map](stage88/README.md), [termination from the physical Hessian](stage88/CUTS.md), [curvature commutator](stage88/ORDER.md), [evaluator](stage88/jets.py) |
| Strict BV bracket in ordinary BMHV with unchanged full inverse | [Single sourced defect](stage87/README.md), [lower subtractions and fixed mean](stage87/SUBTRACTION.md), [covariant antifield contact at every derivative order](stage87/SCALAR.md) |
| Long composite with invariant colour contraction | [One-loop singles and pairs, all-loop connected count](stage86/README.md), [subtractions at one point](stage86/HEAT.md), [one flow for projection, section and homotopy](stage86/FLOW.md) |
| Physical on-shell class to relative words, in both directions | [Complete route and both homotopies](stage85/README.md), [one-loop map including the physical lift](stage85/LOOP.md), [finite jet calculations](stage85/JETS.md) |
| Heat evolution versus gauge transport, including the gauge shift | [Intertwining homotopy](stage84/README.md), [polynomial family](stage84/GAUGES.md), [shifted Ward identity](stage84/SHIFT.md) |
| Covariant matter jets in the heat map | [All derivative orders and arbitrary colour](stage83/README.md), [open connection cut](stage83/CUTS.md), [ordered-pair code](stage83/kernel.py) |
| Heat kernel, one-loop forward map on every operator | [Formula](stage82/README.md), [dressed cut](stage82/CUT.md), [subtracted projection](stage82/PUSH.md), [radial evaluation](stage82/RADIAL.md) |
| Heat kernel, general physical action and sources | [Quadratic dressing](stage81/DRESS.md), [exact collapse with all counterterms](stage81/README.md), [inverse and homotopy for every contact](stage81/HOMOTOPY.md) |
| Ordinary BMHV, arbitrary covariantized inputs and outputs | [What the cut measures](stage80/CUT.md), [source and lower insertions](stage80/RESPONSE.md), [physical symbols](stage80/PHYSICAL.md), [strict lift and obstruction](stage80/LIFT.md). |
| Untwisted local action, regulator, source and subtraction prescription | Loop coefficient of the extended Ward variation on that insertion | [Regulated insertion](stage43/SOURCES.md#3-what-to-insert-in-bmhv), [subtract the lower insertions](stage43/SOURCES.md#4-all-orders-and-the-remainder-at-finite-scale) |
| Restored variation with a variable supersymmetry ghost | Physical supercharge on gauge classes | [Ghost restriction](stage43/DESCENT.md), [current and projection](stage43/OPERATORS.md#2-a-contraction-that-survives-the-quantum-correction) |
| Invariant holomorphic word | Its representative in the untwisted physical theory | [Tree letters and quantum map](stage43/OPERATORS.md#3-which-composite-represents-a-holomorphic-word), [all contact orders](stage43/CONTACTS.md) |
| Symmetric covariant jets, requiring that the map preserve both plus translations | The charge in a specified finite physical basis, including a two-loop term on two letters | [Charge and code](stage76/README.md), [composite map](stage76/TRANSFER.md), [central exception](stage76/TRANSFER.md#4-a-single-central-ghost) |
| A prescribed physical word | Exact part lost by projecting to the holomorphic complex | [Complement formula](stage43/OPERATORS.md#4-exact-part-for-any-original-input), [example in ordinary BMHV](stage70/README.md) |
| Matched holomorphic jets | All loop orders in the matched coordinates | [Ordered slot rule](stage42/eft/COEFFICIENTS.md), [rational periods](stage42/eft/PERIOD.md), [one specified hatted line](stage54/README.md) |
| Ordinary Lorenz–Feynman gauge, canonical kinetic terms, polynomial potentials | Lowest possible interaction degree of the projected Ward coefficient at every loop order | [Exhaustion and degree bounds](stage69/COUNT.md), [seven rows and code](stage69/README.md), [direct two-loop check](stage44/README.md) |
| All invariant point operators at the lowest value of $2J_L-\mathrm{gh}$ | [Generalized Konishi relation and full quotient](stage79/README.md), [two boundary maps](stage79/boundary.py). |
| Class surviving lower orders | Differential on the next spectral page | [Recursive lifts](stage43/OPERATORS.md#5-pages-and-the-scope-of-the-comparison), [nonzero second obstruction](stage53/README.md) |
| Ordinary curvature derivatives in open colour | One-loop physical projection, exact surviving connection and compensating pair | [Momentum test](stage72/README.md), [the seven graphs](stage72/CONNECTION.md), [all powers through $g^5$ for one derivative](stage73/README.md) |
| Heat-kernel gauge path, three consecutive curvature letters | Marked planar contribution to source transport at two loops for any ordinary plus jets | [Graph coefficients](stage74/README.md), [two lower dressings and closed periods](stage74/PERIOD.md) |
| Heat-kernel gauge path, any ordered triple of the four bottom letters | All seven marked planar shapes with arbitrary plus derivatives, one adjoint chiral multiplet | [Input and output table](stage75/README.md), [eight-column reduction](stage75/PERIODS.md), [quartic correction](stage75/README.md#2-quartic-check-by-integration) |
| Two local insertions | Contact correction to the ordered product | [One-loop primitive and signed code](stage61/README.md) |

## 2. Order of operations

Take $s_n$ as the coefficient of $\hbar^n$ in the restored local differential. In it take $D_k^{(n)}$ to be the coefficient of $(\xi^-)^k$ for the **commuting** ghost of $Q_-$. The operation on fields has changes
$$
 (\Delta_{\rm can},J_L,\mathrm{gh})\ \longmapsto\
 \left(\Delta_{\rm can}+\frac{k}{2},J_L-\frac{k}{2},\mathrm{gh}+1-k\right)
$$
in engineering dimension with couplings, left spin weight and gauge ghost number. With $R$ as a spurion grading its change is $-k$. The operators are odd. Sum the loop series of $D_0^{(n)}$ to get the gauge differential $D_0$. Retain the full gauge contraction before taking the coefficient linear in the supersymmetry ghost.

For inclusion $\iota_{\rm BRST}$ of physical gauge classes and projection $\pi_{\rm BRST}$, parentheses on their superscripts denote loop order. The physical answer is
$$
 Q_n=\sum_{\substack{i+j+l=n\\\mathrm{loop\ partitions}}}
 \pi_{\rm BRST}^{(i)}D_1^{(j)}\iota_{\rm BRST}^{(l)} .
$$
In particular $D_2$ enters the nilpotence identity $D_1^2=-D_0D_2-D_2D_0$. For the inclusion $\iota_{\infty,\hbar}$ transported by the local source changes and the total differential projection $\pi_{\rm BRST,\infty}$, the composite map obeys
$$
 \Pi_{\rm comp,\hbar}=\pi_{\rm BRST,\infty}\iota_{\infty,\hbar},
 \qquad Q_\hbar\Pi_{\rm comp,\hbar}=
 \Pi_{\rm comp,\hbar}s_\hbar^{\rm rel}.
$$
Here $Q_\hbar$ is the series of the physical $Q_n$, and $s_\hbar^{\rm rel}$ acts on invariant words independent of the undifferentiated gauge ghost. For prescribed finite field and source choices use [the full remainder](stage43/OPERATORS.md#4-exact-part-for-any-original-input). A finite change on sources must also transform the differential.

**Counting before integrating.** In the Stage 69 projection let $r$ be touched inputs, $j$ active outputs, $k,k'$ the respective numbers of plus derivatives, $p$ the power of $g$, $v$ the number of potential vertices and $H,B$ the sums of the valences of $W,\bar W$. Here $k$ counts derivatives instead of ghost powers. At variation degree one
$$
 j=r-2n+p+H+B-2v,\qquad k'-k=2(1+2n-p-v).
$$
For $n>0$ the lowest possible $p+v$ is $n+1$, with $r=n+1$ and $k'-k=2n$. Apply this rule only to those projected graphs. At two loops an unprojected physical $W\bar W$ term can contain $\partial^2(\psi_+\psi_-)$, as in [Stage 70 §3](stage70/README.md#3-nonzero-on-massless-waves-at-every-loop-order).

## 3. Inspect one coefficient

Run at the repository root with Python 3.13.2, SymPy 1.14.0 and NumPy 2.2.6.

```sh
python3 -B research.py examples
python3 -B research.py check
python3 -B research.py check 47 49 50 53
python3 -B research.py check --all
```

The default checks are 43, 69 and 70. The full command runs 42–59, 61–70 and 72–91, including the uncached Stage 46 graphs. [Stages 1–25](stage51/README.md), [Stages 26–41](stage60/README.md) and the [optional build check](stage71/README.md) have their own commands. The check runner stops on the first failing comparison.

| Evaluator | Meaning of inputs | Factors |
|---|---|---|
| [ordinary.py](stage69/ordinary.py) | Paper I completed letters `c`, `b`, `gamma`, `beta`, component, then two jet counts | Includes couplings, loop units and physical letter factors. Applies to the leading projected degree. |
| [charge.py](stage42/eft/charge.py) | Matched bottom letters in the [zero-form convention](stage42/eft/COEFFICIENTS.md#1-which-operator-the-program-computes) | Convert by [compare.py](stage69/compare.py), including the power of $32\pi^2$. |
| [source.py](stage70/source.py) | Ungauged physical $\bar\phi,\psi_+$ words, ordinary coefficients of $W,\bar W$ | Restore $i^k/(16\pi^2)^n$ for the map and an extra $-i\sqrt2$ for the charge at this bidegree. |

## 4. Assumptions and extensions

| Sector | Read |
|---|---|
| Flat four-dimensional theories with gauge multiplets | [Anomalies and two chiralities](stage43/FULL.md), [finite matching](stage43/MATCHING.md), [gauge interpolation](stage45/README.md). Test gauge-anomaly cancellation before interpreting a matrix as a differential. |
| General scalar superspace integrands with covariant derivatives | [Projector inverse](stage78/PROJECTOR.md), [density relations](stage78/RELATIONS.md), [all-loop change on composite operators](stage78/TRANSPORT.md) and [code](stage78/flow.py). |
| Nonrenormalizable local interactions | [Full superspace and field strengths](stage43/EXTENSIONS.md), [fixed-charge deformations](stage43/NORMAL.md), [split proof](stage42/split/README.md), [polynomial Wess–Zumino transport](stage59/TRANSFER.md). Work coefficientwise in formal interactions. |
| Ordinary BMHV before projection | [All ordered pairs](stage52/README.md), [Majorana convention](stage55/README.md), [hatted gluon](stage56/README.md), [varied-source subtraction](stage57/README.md), [Konishi Wilson line](stage58/README.md), [auxiliary terms](stage59/README.md). |
| Extended supersymmetry | [Four-dimensional superconformal algebra and radial action at one loop](stage46/README.md). |
| ABJM | [Flat perturbative, zero flux, arbitrary ranks](stage47/README.md), [compact rank one and dressed flux operators](stage48/COMPACT.md), [scalar cohomology and arbitrary-rank magnetic dressings](stage77/README.md), [unsigned index slice](stage77/FLUX.md#3-an-unsigned-sector-from-the-compact-index), [curved comparison](stage48/SEIFERT.md). |
| Nonperturbative examples | [Interacting Kähler integral](stage48/KAHLER.md), [compact Maxwell](stage48/MAXWELL.md). |
| Dynamical supergravity | [Three-dimensional Chern–Simons models](stage49/README.md), [four-dimensional pure old minimal theory near an invertible flat coframe](stage50/README.md), [exceptional class](stage53/README.md). |

These are local, perturbative statements except in the named compact calculations. The charge in a gravity twist is a value of a local supersymmetry ghost.
