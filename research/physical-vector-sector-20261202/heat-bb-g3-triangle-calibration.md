# Calibration of physical heat triangles with three independent exterior momenta

The optional exact ring now supports a third exterior momentum without
changing any existing coupling slot. It appends four components:
the old loop, bulk momenta and \(g,y,\bar y\) occupy the same positions.
The default behavior is unchanged. The new runner enables the option
before constructing coefficients. The bulk vertices use independent
\(b,c\) and the spectator at the cubic covariant source uses an
independent \(r\). The three edge momenta are \(q,q-b,q-b-c\).
There is no assumption \(b+c+r=0\).

Run
`python3 stage31/oneloop/covariant_bb_g3_cubic_source_triangle.py --control-only`
to reproduce the calibration before using the cubic source. In the
physical standard gauge the quadratic-source control exactly
reproduces the four original ordinary/marked Wick numerators from
the frozen Stage 31 export: 72 ordinary and 30, 26, 30 for the
three separately marked edges. The independently evaluated
proper-time code reproduces the entire 30-component integrated
marked sum, retaining \(\log(3/2)\), and produces no power divergence
in this control. The control uses the original ordered \(E_{01},E_{10}\)
exterior test.

The cubic-source branch of the runner writes a checkpoint of its raw
numerators before integration. No result for that branch is claimed
by this calibration record. The new cubic triangle and the full
matched order-\(g^3\) Ward row remain separate targets.
