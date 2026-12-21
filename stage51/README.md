# Stage 51. Reproducing the original component calculations

[106 early results](history.log) · [903 later results](source.log) · [One flavour](action1.log) · [Three flavours](action3.log) · [Gaussian integration](gaussian.log)

Run with Python 3.13.2, NumPy 2.2.6 and SymPy 1.14.0. From the repository root,

```sh
python3 stage51/check.py
python3 stage51/history.py --list
python3 stage51/source.py --list
python3 stage51/check.py --fresh
```

The first command reads the 1,009 records, then reconstructs the actions and compares the Gaussian integrals. The last also repeats the complete contractions. For a shorter independent run, use `python3 stage51/history.py 12` or `python3 stage51/history.py 21`. Each creates a fresh tree containing the Python sources. For the later calculations the extra input [n5.txt](n5.txt) lists 469 six-letter words. The children never use a previously computed table or pickle. The parent compares each produced result with the corresponding tracked record.

| Range | Computed and compared |
|---|---|
| 1–23 | Every JSON result and the two Stage 6 calculations with only text output |
| 24 | 810 individual files in `out/` and 18 derived tables, controls and path checks |
| 25 | 75 BMHV records including both powers of the rigid ghost |

[history.py](history.py) compares exact parsed values. It discards elapsed times, sorts dictionary keys and allows permutations of additive summands in sparse polynomial and trace sums. It keeps multiplicities, the order of factors inside each monomial, signs and coefficient strings. The last column of each log is the SHA-256 of that serialization. A matching hash verifies reproduction of that calculation, including its original scope and any recorded nonzero residual.

## Which coefficients enter

* [historical_action.py](../stage4/historical_action.py) reads the kinetic terms, covariant derivatives, auxiliaries and cyclic potentials of the **historical** conventions. The gauge cubic cross term has factor $2/4$. The Pauli contraction in the barred Yukawa coefficient is $-2$. The words $111/3$ and $123-132$ give the two potentials by cyclic differentiation. The [Stage 6 charge restriction](../stage6/matter.py) uses the dual action for the barred fields. The earlier master-equation solver is retained as a separate test.
* [uncollected.py](uncollected.py) constructs the curvature square, covariant products and antifield terms before selecting field degree or cycling a trace. For each potential it extracts the top component of the ordered product of three superfields with two independent odd coordinates. It keeps both rigid-ghost components and both potential couplings independent. After selection of the historical charge it compares the cubic action before and after gauge fixing with the input to [Stage 12](../stage12/phys.py) or [Stage 21](../stage21/phys.py). For the ordered four-point test the script keeps both diagonals. Writing $S_j$ for field degree $j$ in the extended action, the two cancelling expressions are
$$
 2\{S_2,S_4\}+\{S_3,S_3\}=0 .
$$
  The two summands each have 936 and 1,800 scalar coefficients in the one- and three-flavour checks respectively. Deleting the matter seagull leaves 432 and 1,296. Deleting the barred Yukawa leaves 88 and 264 in the cubic check. The [Stage 23 action](../stage23/manuscript_cubic_certificate.tex) has its own normalization and controls.
* [tree_pairs.py](../stage17/tree_pairs.py) predicts the letter conversion using the tree bracket and the free pairing before calculating either fan. On each of the two descendant columns it checks that the free differential gives the corresponding momentum times the letter. Both the one-loop coefficients and the two-loop ratios are then tests.

## How the replay is shortened

[wick_join.py](../stage4/wick_join.py) moves the two ends of each line together by the odd permutation sign. At each step it requires precisely one end per joined monomial on each side. The scalar is the value of the original edge operator on the two ends, including the marked Laplacian. All nonzero remnant products are retained. [edge_product.py](../stage24/edge_product.py) uses the actual gauge-dependent propagator for each unmarked line. [fast24.py](fast24.py) memoizes columns by ordered momenta, trace orientations and gauge. It leaves the three possible marks separate.

For a single Cartesian component of power $k=2u+i+j$, the Gaussian pairing count and the covariance $1/(2T)$ give
$$
 \frac{k!}{2^u u!\,i!\,j!}(2T)^{-u}
 =\frac{k!}{4^u T^u u!\,i!\,j!}.
$$
Here $T$ is the total heat time and $i,j$ count the two external means. [gaussian.py](gaussian.py) expands the residual quadratic exponential to the order required by the radial degree and integrates the parameter polynomial first. Its control compares all three placements, including the logarithm and divergent part, with the old integrator.

This replaces the coefficient fitting cited in H1 and reruns Stages 1–25. Results outside that range require their own tests.
