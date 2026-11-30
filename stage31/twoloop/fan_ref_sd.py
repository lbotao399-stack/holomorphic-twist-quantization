import sys, time
import sympy as sp
import fan_ref_common as FC
import cutint as CI
n = int(sys.argv[1])
tot = 0
for cut in ["k0", "k1", "k2", "r1", "r2"]:
    t0 = time.time()
    dF = CI.make_dF(FC.Nc(cut), FC.U, FC.T, cut)
    v = CI.cut_integral_sd(dF, n=n)
    tot += v
    print(cut, repr(v), f"[{time.time()-t0:.0f}s]", flush=True)
print("sum", repr(tot), "ratio-1", tot * 24 - 1)
