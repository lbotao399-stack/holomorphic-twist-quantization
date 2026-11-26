import numpy as np
from fractions import Fraction
import op_common as C, op_kern as K, op_fam as F
import cq_fsl2 as FS, cq_su11 as S11
psi, An = FS.letters((1, 1j, 0, 0))
pts = FS.kin_points(4)
GVk = C.GV.kernel
for (q1, q2) in pts[:2]:
    lg = [('lamP', S11.onshell_u(q1), q1), ('lamP', S11.onshell_u(q2), q2)]
    for (Xa, Xb, outs) in [(psi(0), psi(1), lg), (psi(1), psi(0), lg), (psi(0), psi(1), lg[::-1])]:
        u = K.ups(('D0',), Xa, Xb, outs)['fin']
        l = C.GV.logkernel(Xa, Xb, outs)
        c = C.GV.combine(GVk(Xa, Xb, outs, 'D0'), C.GV.VVSIGN)
        ref = C.vadd(C.vscale(l, (Fraction(4), Fraction(0))), c)
        print('ups', C.vstr(u), '| 4lc+C', C.vstr(ref), '| lc', C.vstr(l), '| C', C.vstr(c))
    # one-output pair (A_n, psi) -> psi
    for outs in ([lg[0]], [lg[1]]):
        for (Xa, Xb) in [(An(0), psi(1)), (psi(1), An(0)), (An(1), psi(0))]:
            u = K.ups(('D0',), Xa, Xb, outs)['fin']
            l = C.GV.logkernel(Xa, Xb, outs)
            c = C.GV.combine(GVk(Xa, Xb, outs, 'D0'), C.GV.VVSIGN)
            ref = C.vadd(C.vscale(l, (Fraction(4), Fraction(0))), c)
            print('  1out', Xa[0], Xb[0], 'ups', C.vstr(u), '| 4lc+C', C.vstr(ref))
