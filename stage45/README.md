# Stage 45. Standard-gauge transport beyond one loop

[Score](../SCORE.md) · [Standard and split operators](GAUGE.md) · [Two-loop test](CUBIC.md) · [Parallel-edge family](PARALLEL.md)

The computation uses the two affine heat gauges and component conventions of Stages 23–24. For the ordinary Lorenz–Feynman **BMHV** calculation use [Stage 44](../stage44/README.md). Comparing the unprojected finite parts across regulators also requires the source change of [Stage 43](../stage43/SOURCES.md).

| Calculation | Read | Execute | Recorded |
|---|---|---|---|
| Which gauge derivative is on a line and which is on the short boundary? | [GAUGE §1](GAUGE.md) | [lines.py](lines.py) | [lines.log](lines.log) |
| How is every unprojected column obtained at two or more loops? | [GAUGE §§2–4](GAUGE.md) | [heat.py](heat.py) | [heat.log](heat.log) |
| Does a renormalizable example need both commutators? | [CUBIC §§1–5](CUBIC.md) | [wick.py](wick.py), [cubic.py](cubic.py) | [wick.log](wick.log), [cubic.log](cubic.log) |
| Can a potential produce a nonzero exact gauge change at arbitrary loop number? | [PARALLEL §1](PARALLEL.md) | [parallel.py](parallel.py) | [parallel.log](parallel.log) |
| What happens to a four-gluon vertex? | [PARALLEL §2](PARALLEL.md) | [seagull.py](seagull.py) | [seagull.log](seagull.log) |

**D4 moves from 2 to 3.** The graph formula gives $u_{2,t}$ including both marks and local subtractions. The scalar reduction gives the coefficients as grouped convergent series for arbitrary graph size. The finite examples evaluate particular columns in closed form. For two distinct cubic couplings with one input derivative the split-minus-standard coefficient, in the units of [CUBIC §5](CUBIC.md), is
$$
 \int [s_{1,t},u_{1,t}]\,dt+[s_0,U_2]
 =\frac{1}{2048}-\frac{1231}{20736000}=\frac{4447}{10368000}.
$$
The complete example is a matter coefficient. The independent four-gluon test measures one topology. There is no claim of a tabulation of all finite gauge-dependent components. A specified change of finite prescription changes the local columns.

Run from the repository root with Python 3.13.2 and SymPy 1.14.0.

~~~sh
python3 stage45/check.py
python3 stage42/score.py
~~~
