# Replaying Stages 26–41

[Commands and inputs](jobs.py) · [Runner](replay.py) · [Comparison rules](audit.py) · [Recorded comparison](audit.log) · [Sign test](sign.log)

From the repository root use Python 3.13.2, NumPy 2.2.6 and SymPy 1.14.0 with assertions enabled. Choose an absent path outside the checkout. The runner creates it, copies Python sources and Stage 24–25 reference tables, and executes each command in its indicated subdirectory. Use separate directories for separate runs. Do not pass the source tree to the comparison as a replay.

~~~sh
python3 -B stage60/sign.py
python3 -B stage60/replay.py ../replay-26-41 all
python3 -B stage60/audit.py ../replay-26-41
~~~

For independent runs replace `all` by any plan in the table. Supply the resulting directories to `audit.py` as separate arguments. For each relative path it uses the first existing copy. The plan inventory counts invocations in the recipe. The recorded comparison uses outputs from separate runs, including restarted groups. A duplicate combined replay was stopped during the Stage 35 derivative calculation after its separately generated table passed the audit. The full 1,894-command invocation was not verified as one uninterrupted process.

| Plan | Commands |
|---|---:|
| ordinary | 569 |
| finite | 33 |
| planar | 23 |
| gauge | 161 |
| representations | 184 |
| derivatives | 101 |
| majorana | 654 |
| connections | 60 |
| path | 20 |
| extended | 89 |

## What is compared

The [audit](audit.py) enumerates the JSON, JSONL, NPY, NPZ and pickle records of Stages 26–41, excluding the hand-entered [table overrides](../stage34/gauge_family/table_overrides.json). It also compares the two separated [insertion variants](variants.json). Use only trusted local coefficient files. The output count includes the variant file.

* In 773 JSON and JSONL files compare every key, ordered value and type after the explicit metadata and presentation conversions in `normalize`. Require exact equality of integers and symbolic strings and finite float differences at most $2^{-39}$. [Nine extensions](extensions.json) have fixed digests.
* Six binary records agree byte for byte. The two Stage 26 two-loop files each have 26,544 contractions and 1,443 array keys. Check shapes, types and entries with absolute bound $2^{-44}$.
* For five systems compare the Gram matrices of the equation blocks with absolute bound $2^{-35}$ and all other arrays exactly. This comparison is insensitive to unitary row changes.

The [two-scale test](../stage31/twoloop/scan.py) now evaluates both momenta and checks the fourth-power factor $16$. The [Stage 36 sign test](sign.py) compares six reversed one-form signs with [the previous pilot](prior36.json), keeps two boundary values and checks the five plane cuts against the full scan. Reproducing a recorded negative equality test preserves the failed identity. In particular see [the raw cubic connection terms](../stage35/ch06_explicit/README.md) and [the projected contact](../stage90/CONNECTION.md).

**H1.** The archived output comparison completes the historical range after [Stages 1–25](../stage51/README.md). For the subsequent calculations use [the research runner](../RESEARCH.md#3-inspect-one-coefficient) and the separate [Stage 71 build test](../stage71/README.md). This supplies the remaining half point for documented stage-level reproducibility. It gives no independent-review credit.
