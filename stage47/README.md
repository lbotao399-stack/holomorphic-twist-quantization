# Stage 47. From untwisted ABJM to the three-dimensional operator complex

[Original rubric](../SCORE.md) · [Physical source formula in four dimensions](../stage43/OPERATORS.md)

**Result.** In flat perturbation theory, at zero magnetic flux, the $\bar Q_+$ complex of invariant physical operators of the $\mathcal N=2$ theories in [WARD](WARD.md) is quasi-isomorphic to the relative bottom-jet complex in [PHYSICAL §4](PHYSICAL.md#4-the-bottom-differential-and-the-gauge-connection), with the even-loop corrections of [CUTS](CUTS.md). This includes every rank of ABJM at nonzero level. The regularization is a split-metric BMHV prescription in $3-2\epsilon$ dimensions. The comparison includes finite local source and coupling changes. For equal ranks the full flat $\mathcal N=6$ Poincaré Ward family can be used. The explicit coefficient in [ABJM §3](ABJM.md#3-a-physical-matter-coefficient) is $\pi/k^3$ in the matched matter basis for every rank at least two.

| Question | Derivation | Replay |
|---|---|---|
| What is removed from the physical action, and what represents the dual letters? | [PHYSICAL](PHYSICAL.md) | [components](components.log) |
| Which hatted terms enter the Ward calculation? | [BMHV](BMHV.md) | [continued inverses](continuation.log) |
| Can all four real charges of the chosen subalgebra be restored? | [WARD](WARD.md) | [Koszul ranks](ward.log) |
| Can the other eight be kept in equal-rank ABJM? | [SIX](SIX.md) | [character and parity test](six.log) |
| How is every positive-loop coefficient computed? | [CUTS](CUTS.md) | [thirty individual cuts and jets](cuts.log) |
| Which finite changes are allowed and how is the physical map found? | [MATCHING](MATCHING.md) | [weights](ward.log) |
| Why is the quartic single trace? | [EXTRA](EXTRA.md) | [second charge](extra.log) |
| Which two-loop terms remain on a singlet after eliminating the gauge pairs? | [ABJM](ABJM.md) | [matrix and trace calculations](abjm.log) |

Run from the repository root with Python 3.13.2, NumPy 2.2.6 and SymPy 1.14.0.

~~~sh
python3 stage47/check.py
~~~

All inputs are local. [jets.py](jets.py) constructs the gauge and matter matrices and the signed algebra. [cuts.py](cuts.py) evaluates the hatted insertions and two-loop moments. [abjm.py](abjm.py) and [traces.py](traces.py) use different colour computations. The extra generator tests use independent polynomial coefficients at ranks one through four. The general proofs are the symbolic calculations in the linked notes.

The compact charge lattice, the absolute parity shift of a particular compact regulator, superconformal backgrounds and general disorder operators are outside this stage. No score change is assigned here.
