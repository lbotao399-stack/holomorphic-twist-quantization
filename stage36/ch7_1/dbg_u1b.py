import sys, json
sys.path.insert(0, '.')
import oneloop_run as R
from oneloop_u1 import *
fam, X, Y = sys.argv[1], sys.argv[2], sys.argv[3]
res, (Theta, uPp, uR, a, b) = R.run(fam, X, Y)
dT = s_derivative(Theta)
CD = ColourData("su2_2+2+1")
xk, yk = LETTER_COLOUR[X], LETTER_COLOUR[Y]
for cP in (1, -1):
    for cR in (1, -1, Fr(1, 2), Fr(-1, 2), 0):
        u = ts_add(ts_add({}, uPp, cP), uR, cR)
        ok = numeric_equal(dT, Q2site(u), CD, xk, yk, sym=True)[0]
        print(fam, X, Y, "cP", cP, "cR", cR, "sym+numeric colour:", ok)
