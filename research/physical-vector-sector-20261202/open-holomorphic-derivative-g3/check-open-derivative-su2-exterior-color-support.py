#!/usr/bin/env python3
"""Verify SU(2) sign-flip selection for the legacy outgoing color sums."""
from itertools import product
import json

colors = (1, 2, 3)
flips = ((-1, -1, 1), (-1, 1, -1), (1, -1, -1))

def eps(a, b, c):
    return (b-a)*(c-a)*(c-b)//2

def delta(a,b):
    return int(a==b)

def sign(s, values):
    z=1
    for a in values:
        z *= s[a-1]
    return z

def support(pinned, missing):
    return [t for t in product(colors, repeat=missing)
            if all(sign(s, pinned+t)==1 for s in flips)]

def main():
    checks=0
    for s in flips:
        for t in product(colors, repeat=2):
            assert delta(*t)==sign(s,t)*delta(*t)
            checks+=1
        for t in product(colors, repeat=3):
            assert eps(*t)==sign(s,t)*eps(*t)
            checks+=1
    # Each propagator joins equal colors, so its two flip factors cancel.
    # An invariant tensor is zero unless the product on the external legs is +1.
    pinned=(1,2,1,2,3)
    a,b=support(pinned,1),support(pinned,2)
    assert a==[(3,)] and b==[(1,2),(2,1)]
    print(json.dumps({"pinned_input_and_first_three_exterior_colors":pinned,
                      "elementary_invariant_checks":checks,
                      "one_unpinned_color_support":a,
                      "two_unpinned_colors_support":b},indent=2))
if __name__=="__main__":main()
