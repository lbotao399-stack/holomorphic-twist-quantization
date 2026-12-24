# Physical heat kernel: one ghost packet of the quadratic-source box

This is one ordered exterior component, **not** the full box or the renormalized Ward row. Take the historical positive-trace source `tr((hat f_H)^2)` at quadratic order, with `hat f_H = lambda_H^{ddagger-} + (i/2) f_lin` in the fixed Stage 31 coordinates. The three cubic vertices are the full gauge-fixed pure-gauge BV vertices. Use standard unsplit physical G0 throughout. The exterior order is V0(p1), c(p2), V0(p3), with exterior matrix colors E01, E10, E00, respectively. No conservation relation among these three momenta is imposed: the source supplies their negative sum. Edge momenta are q, q-p1, q-p1-p2, q-p1-p2-p3.

Both internal matrix routes have weight -1. The unmarked numerator vanishes in this exterior component. All four marked 1/epsilon coefficients vanish separately. In historical units g^3/(4 pi)^2, the four finite marked coefficients **for this order** sum to
```
(5/108 - log(4/3)/6)
* ((p1)_1 - i (p1)_2 - (p3)_1 + i (p3)_2)
* ((p2)_1 - i (p2)_2).
```
The separate marked polynomials and raw numerators are in the packed JSON. The ordinary ghost should not be identified with the barred gaugino or with an external antifield. This result is before summing other exterior cyclic orders and applying independent source, output, and bulk Ward subtractions.

## Replay

Run from `stage31/oneloop`:

```sh
python covariant_bb_g3_quadratic_source_box.py --packet=V0,c,V0 --raw-only
python check_box_degree_four.py out/covariant_bb_g3_quadratic_source_box_V0_c_V0_numerators.json
```

The sparse contraction filters both closing-edge kernels before multiplying. The two-edge closure is checked against sequential contractions; first-edge checks use the original unsplit BV engine. Reversing the loop checks all four raw cuts and all finite/power outputs. With loop polynomial degree at most four, the alternative integration directly applies the first and second Gaussian Laplacians at the shifted mean. The resulting rational and logarithmic coefficients are checked against the general marked-edge moment implementation on a fixed nonexceptional exterior packet.
