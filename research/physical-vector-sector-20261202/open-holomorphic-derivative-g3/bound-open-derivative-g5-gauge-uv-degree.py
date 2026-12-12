#!/usr/bin/env python3
"""Bound the angular UV numerator degree without contracting any Lorentz tensor."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
C = SourceFileLoader("degree_census", str(
    HERE / "census-open-derivative-g5-ordinary-outgoing.py")).load_module()


def species(slot):
    return (slot.f, bool(slot.hat) if slot.f == "V" else False)


def connects(tail, head):
    if tail[0] == "V":
        return head == tail
    if tail[0] == "L":
        return head[0] == "L"
    return {tail[0], head[0]} == {"c", "cb"}


def local_choices(terms):
    out = {}
    for t in terms:
        derivative_slots = Counter([*t.mom_slots, *(a for a, _ in t.hat_mom)])
        for a,b in permutations(range(len(t.slots)), 2):
            ext = [q for k,q in enumerate(t.slots) if k not in (a,b)]
            if any(q.hat or q.f not in ("L","V") for q in ext):
                continue
            n = sum(q.f == "L" for q in ext)
            if n > 1:
                continue
            key = species(t.slots[a]), species(t.slots[b]), n, len(ext)
            deg = derivative_slots[a] + derivative_slots[b] + (t.slots[b].f == "L")
            out[key] = max(deg, out.get(key, -1))
    return out


def max_degree(source, vertices):
    choices = [local_choices(v) for v in (source, *vertices)]
    bound = -1
    for (start, end, gluinos, exterior), deg in choices[0].items():
        states = {(end, gluinos, exterior): deg}
        for next_vertex in choices[1:]:
            new = {}
            for (tail,l,e), a in states.items():
                for (head,end,n,m), b in next_vertex.items():
                    if l+n <= 1 and e+m <= 5 and connects(tail,head):
                        key = end,l+n,e+m
                        new[key] = max(a+b, new.get(key, -1))
            states = new
        for (tail,l,e), a in states.items():
            if l == 1 and e == 5 and connects(tail,start):
                bound = max(bound, a)
    return bound


def main():
    parser = ArgumentParser()
    parser.add_argument("angular", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    angular = json.loads(args.angular.read_text())
    values = {(tuple(w),o,n): (p,h) for w,o,n,p,h in angular["words"]}
    verts,source = C.vertices_and_source("gauge")
    counts = Counter()
    rows = []
    for w,o,n in C.jobs(5,"gauge"):
        if len(w)+1 < 5 or not C.species_paths(verts,source,w,o,n,5,True):
            continue
        bound = max_degree(tuple(t for t in source.terms if t.order==o and len(t.slots)==n),
                           tuple(verts[x].terms for x in w))
        threshold = 2*(len(w)+1)-4
        p,h = values[w,o,n]
        if bound < threshold:
            assert not any(C.S.sympify(z) for z in (p,h)),(w,bound,p,h)
        counts[len(w)+1,bound,threshold] += 1
        rows.append([w,o,n,bound,threshold,p,h])
    assert len(rows)==len(values)==40
    result = {"method": "Independent species/slot path bound, no color or tensor evaluation",
              "counts_by_polygon_degree_and_threshold": [[*k,v] for k,v in sorted(counts.items())],
              "rows": rows}
    args.out.write_text(json.dumps(result, indent=2)+"\n")
    print(result["counts_by_polygon_degree_and_threshold"])


if __name__ == "__main__":
    main()
