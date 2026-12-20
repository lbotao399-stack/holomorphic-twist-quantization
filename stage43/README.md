# Stage 43. Physical charge, BMHV and the composite operator map

[Scope and score](../SCORE.md) · [Original action](../papers/I_dr_axiomatic/sections/s02_axioms.tex) · [Direct charge evaluator](../stage42/eft/charge.py) · [Derivative extension](derivative.py) · [Replay](check.py)

Start with [OPERATORS §§1–4](OPERATORS.md) for a calculation in a prescribed basis. Use [Stage 42](../stage42/README.md) and [EXTENSIONS](EXTENSIONS.md) for a coefficient in the matched word basis. The loop index $n$ in $s_n,Q_n$ and the rigid ghost power $k$ in $D_k$ are independent. Keep their two projections in the order indicated in OPERATORS.

| Question | Proof | Exact checks |
|---|---|---|
| Which hatted tensors, variations of sources and lower subtractions enter? | [SOURCES §§1–4](SOURCES.md) | [Evanescent line example](../stage40/evanescent/README.md) |
| How does the chiral comparison retain the gauge resolution? | [SHIFT](SHIFT.md) and [DESCENT](DESCENT.md) | [Arrows, curvature and a bare-ghost control](tests/shift.log) |
| What changes with both chiralities, central factors or dimensionful couplings? | [FULL](FULL.md) and [NORMAL](NORMAL.md) | [Full free matrices](tests/full.log) and [integrated ranks](tests/normal.log) |
| How are $Q_n$, all degrees, representatives, exact terms and obstruction pages computed? | [OPERATORS](OPERATORS.md) | [Actual matter block and algebraic source test](tests/transfer.log) |
| How do arbitrary simultaneous sources transform, including contacts? | [CONTACTS](CONTACTS.md) | [Chiral pair through source degree nine](tests/contacts.log) |
| Which coupling corrections can be removed at a specified precision? | [MATCHING](MATCHING.md) | [Stabilizers and obstructions](tests/flavour.log) |
| Which effective vertices survive? | [EXTENSIONS](EXTENSIONS.md) | [Kinetic function through five loops and nonabelian arms](tests/derivative.log) |
| Is a local $R$-current conserved? | [CURRENTS](CURRENTS.md) | [BMHV, heat and trace coefficients](tests/currents.log) |
| Where does the theorem apply to arXiv:2611.24160? | [APPENDIX_B](APPENDIX_B.md) | [Superfield and component comparison](tests/appendix.log) |

**Dependencies.** The flat-space calculation uses the physical inverse on the transported linear graph. [Stage 42 §1](../stage42/eft/REDUCTION.md) gives the substitutions and pins the earlier inverse. Use current Paper I for matter signs and the simultaneous translation signs in FULL §1. Source locality is coefficientwise for finite jets and smooth tests. The triangle hypothesis is vanishing symmetric cubic gauge trace. Interactions are formal about the massless quadratic theory. FULL uses [Brandt, Lemma 6.6(i)](https://arxiv.org/pdf/hep-th/0212070#page=14) on the free multiplets. The local $R$ trace is a one-loop calculation. The two-chirality restoration does not assume a conserved $R$ current.

**Replay.** From the repository root with Python 3.11 or later and SymPy 1.14 run

```sh
python3 stage43/check.py
python3 stage42/score.py
```

The replay is sequential. Each script must exit successfully and reproduce its recorded standard output. These tests cover finite examples of the proofs. No journal review or independent reproduction is claimed.

**Changes to the original score.**

| Item | Before | After | Decisive step |
|---|---:|---:|---|
| A3 | 2 | 3 | Source locality for arbitrary finite lists of finite jets at each order, without a preserved truncation |
| A4 | 0 | 2 | Shifted reductive restoration and the perturbative local current trace |
| B1 | 4 | 6 | Concentration on the extended gauge resolution, literal relative source basis and completed homotopy |
| B3 | 3 | 4 | Full marginal orbit test including lower stabilizers and existence of compatible formal solutions |
| B4 | 1 | 5 | Nonlinear source conjugacy plus the explicit physical and absolute remainder on arbitrary linear inputs |
| G2 | 1 | 4 | Joint statement with the pinned Appendix B assumptions, signs and equality to the direct differential |

The scope of G2 is the perturbative point-operator statement in that appendix, with matched coefficients. The separate manuscript and external-review items have not moved.
