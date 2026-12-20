# Stage 42. Physical operators and the holomorphic twist

Read the relevant row before using a coefficient. The base is [main at d86e343](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/d86e3437e69862c7dab703729aa50bb1a8b3d212). The manuscripts are unchanged.

| Question | Derivation | Replay |
|---|---|---|
| Why do mixed contact cycles and the chiral potential drop out? | [Split graph proof](split/README.md) | [Test](split/certificate.py) · [Output](split/certificate.log) |
| Which BMHV graphs survive for polynomial superpotentials? | [Fixed chiral ghost and matched finite terms](eft/REDUCTION.md) | [Source inverse](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/9ceefd7d0595bc2720bbb65622c0f4941ef9ccde/stage40/README.md#10-invert-the-bmhv-quadratic-form) |
| What is the integral with arbitrarily many arms and jets? | [Currents, every cut and moments](eft/PERIOD.md) | [Test](eft/check_period.py) · [Output](eft/period.log) |
| How do I compute a coefficient on an ordered word? | [Algorithm, physical factors and all-order family](eft/COEFFICIENTS.md) | [Test](eft/check_charge.py) · [Output](eft/charge.log) |

[Stage 54](../stage54/README.md) evaluates the contribution of a specified hatted line to the positive-loop operator, with the same input and output normalization.

From the repository root, with Python 3.11 or later and SymPy 1.14, run

```sh
python3 stage42/score.py
python3 stage42/split/certificate.py | diff -u stage42/split/certificate.log -
(cd stage42/eft && python3 check_period.py | diff -u period.log -)
(cd stage42/eft && python3 check_charge.py | diff -u charge.log -)
```

A graph sum in a matched basis, an entry of the original minimal-subtraction matrix and a differential on a cohomology page have distinct meanings. The two EFT experiments compute the first of these. No change to the score for the new integral alone.

The [score](../SCORE.md) changes for D3 and F1 only in this stage. Their component tests include controls that fail in the standard gauge.
