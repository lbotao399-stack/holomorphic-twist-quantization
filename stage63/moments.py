"""Compare dotted input moments with direct ordered Dirichlet integration."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage42'/'eft'))
from period import fan_moment, bump, zero


def check(n):
    basic=zero(n+1)
    volume=F(1,factorial(n)**2*factorial(n+1))
    assert fan_moment(basic)==volume
    values=[]
    for j in range(n+1):
        row=tuple(fan_moment(bump(basic,j,i)) for i in range(2))
        assert row==tuple(2*t*volume/((n+1)*(n+2)) for t in (n+1-j,j+1))
        values.append(row)
    assert all(sum(v)==volume for v in zip(*values))
    if n<=3:
        print(n,'loops',*(tuple(str(q) for q in row) for row in values))
    return len(values)


if __name__=='__main__':
    print('two-component positions checked',sum(check(n) for n in range(1,21)))
