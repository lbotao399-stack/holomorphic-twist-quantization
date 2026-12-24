#!/usr/bin/env python3
"""Check commuting Cartan factors in the three-exterior BMHV color rows."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
import json
from pathlib import Path

def freeze(key):
    return tuple(tuple(map(tuple, packet)) for packet in key)

def rows(path):
    data = json.loads(path.read_text())
    if isinstance(data, list):
        return [freeze(key) for key, _ in data]
    return [freeze(json.loads(key)) for row in data.values() for key in row]

def alternating(seeds):
    table = {}
    for triple,val in seeds.items():
        for perm in permutations(range(3)):
            sign = (-1)**sum(perm[i]>perm[j] for i,j in ((0,1),(0,2),(1,2)))
            table[tuple(triple[i] for i in perm)] = sign*val
    return table

# Fully lowered structure constants in the scaled basis T_8'=sqrt(3) T_8.
# Thus the inverse color metric on the eighth axis is 1/3.
SU3 = alternating({(1,2,3):Q(1), (1,4,7):Q(1,2), (1,5,6):-Q(1,2),
                   (2,4,6):Q(1,2), (2,5,7):Q(1,2), (3,4,5):Q(1,2),
                   (3,6,7):-Q(1,2), (4,5,8):Q(3,2), (6,7,8):Q(3,2)})
SU2 = alternating({(1,2,3):Q(1)})

@lru_cache(None)
def contract(color, evaluation, rank):
    constants = SU2 if rank == 2 else SU3
    size = 3 if rank == 2 else 8
    f, d = color
    counts = Counter(x for part in color for row in part for x in row)
    assert {x:counts[x] for x in "ABCDE"} == dict.fromkeys("ABCDE", 1)
    internal = sorted(counts.keys() - set("ABCDE"))
    assert all(counts[x] == 2 for x in internal)
    z = dict(zip("ABCDE", evaluation))
    value = Q(0)
    for seq in product(range(1, size+1), repeat=len(internal)):
        z.update(zip(internal,seq))
        v = Q(1,3**seq.count(8))
        for a,b in d:
            if z[a] != z[b]:
                v = 0
                break
            if z[a] == 8:
                v *= 3
        if v:
            for triple in f:
                c = constants.get(tuple(z[x] for x in triple),0)
                if c == 0:
                    v = 0
                    break
                v *= c
        value += v
    return value

def shape_certificate(color):
    """Check the graph classes used by the rank-independent reduction."""
    f,d = color
    assert len(f) == 3 and len(d) <= 1
    if d:
        assert len(set(d[0]) & {"A","B"}) == 1
        return
    vertices = [set(triple) for triple in f]
    if any(len(v) != 3 for v in vertices):
        return  # Alternation.
    sizes = [sum(bool((v & w) - set("ABCDE")) for j,w in enumerate(vertices) if i!=j)
             for i,v in enumerate(vertices)]
    if min(sizes)==0:
        assert any(len(vertices[i] & {"C","D","E"}) >= 2 for i in range(3) if sizes[i]==0)
        return
    assert sorted(sizes)==[1,1,2]

def rank_two(color, roots, cartans):
    result = Q(0)
    for summands in product(*(tuple(h.items()) for h in cartans)):
        c,d,e = (index for index,_ in summands)
        w = Q(1)
        for _,coeff in summands:
            w *= coeff
        result += w*contract(color,(*roots,c,d,e),3)
    return result

def charge(roots, H):
    return sum(coef*SU3.get((i,*roots),0) for i,coef in H.items())

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tables",nargs="+",type=Path)
    args = parser.parse_args()
    # For the 13 root the charges are 1/2, 3/2, 2, or zero in the
    # null control. The 12 root sees charge -3 on the last null Cartan.
    assert SU3[(3,4,5)] == Q(1,2) and SU3[(8,4,5)] == Q(3,2)
    assert SU3.get((8,1,2),0) - 3*SU3[(3,1,2)] == -3
    cartan1,cartan2 = {3:1},{8:1}
    mixed,null = {3:1,8:1},{3:-3,8:1}
    controls = [((4,5),(cartan1,cartan2,mixed)),((4,5),(cartan1,cartan2,null)),
                ((6,7),(cartan1,cartan2,mixed)),((6,7),(cartan1,cartan2,null)),
                ((1,2),(cartan1,{3:1,8:-1},mixed))]
    # Independent second-root tests: the null 13 Cartan is not a zero generator.
    factors = []
    for root, hs in controls:
        w = Q(1)
        for h in hs:
            w *= charge(root,h)
        factors.append(w)
    assert factors == [Q(3,2),0,-Q(3,4),-Q(9,4),1]
    total, live = 0, 0
    for path in args.tables:
        records = rows(path)
        for color in records:
            ref = contract(color,(1,2,3,3,3),2)
            shape_certificate(color)
            for (root,hs),w in zip(controls,factors):
                assert rank_two(color,root,hs) == w*ref, (path,color,root,hs)
            live += bool(ref)
        total += len(records)
        print(f"{path.name}: {len(records)} rows")
    assert live
    print(f"Verified {total} exact rows ({live} nonzero in the SU(2) control).")

if __name__ == "__main__":
    main()
