#!/usr/bin/env python3
"""Check the compact ordinary log on every external Cartesian/BV component."""
from itertools import product
import json
from pathlib import Path
import sympy as sp

SIG = ((-sp.I, 0, 0, 1), (0, 1, -sp.I, 0))
COLORS = ((0,1),(1,0),(0,0))
G = sp.Symbol('g')
B, C = sp.symbols('b0:4'), sp.symbols('c0:4')


def trace(word):
    return int(all(a[1] == b[0] for a,b in zip(word,word[1:] + word[:1])))


def main():
    path = Path(__file__).parent/'out'/'covariant_bb_g3_cubic_source_quartic_bulk.json'
    data = json.loads(path.read_text())
    checked = 0
    for x in range(3):
        spectator = 'p'+str(x+1)
        row = data['per_source_spectator'][spectator]
        entries = {tuple(sorted(r['fields'])):sp.sympify(r['coefficient']) for r in row['ordinary_log']}
        assert row['ordinary_log'] == row['ordinary_numerator'] # no loop-momentum dependence survives
        assert not (row['ordinary_power'] or row['first_mark_numerator'] or row['second_mark_numerator'])
        y,z = (j for j in range(3) if j != x)
        a,b,c = (COLORS[j] for j in (x,y,z))
        f = trace((a,b,c))-trace((a,c,b))
        p = [c-b/2 for b,c in zip(B,C)]
        d1,d2 = p[0]+sp.I*p[3],sp.I*(p[1]-sp.I*p[2])
        for i,j,k in product(range(5),range(4),range(4)):
            fields = [None]*3
            fields[x]=('lambda_-^ddagger' if i==4 else f'V{i}')+f'({spectator})'
            fields[y] = f'V{j}(p{y+1})'
            fields[z] = f'V{k}(p{z+1})'
            wedge = SIG[0][j]*SIG[1][k]-SIG[1][j]*SIG[0][k]
            shifted = 1 if i==4 else sp.I*(d1*SIG[1][i]-d2*SIG[0][i])/2
            want = -6*sp.I*G**3*f*wedge*shifted
            have = entries.pop(tuple(sorted(fields)),0)
            assert sp.expand(have-want)==0, (spectator, fields, have, want)
            checked+=1
        assert not entries
    print(f'Verified all {checked} external Cartesian/BV components of the compact bubble logarithm.')


if __name__ == '__main__':
    main()
