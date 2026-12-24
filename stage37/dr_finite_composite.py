"""One-loop insertions of the finite two-curvature antifield vertex.

On an antifield-free external projection, the contribution from E_O is the
evanescent variation of the antifield. E_f in stage25/model.py already
contains that tensor with its source coefficient. Every independent term
below gives zero before summing colours or multiplying by the three
coefficients of the manuscript's finite operator.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import gzip
import json
import numpy as np
import dr_exact as ex
import dr_ghost as dr
from dr_atlas import canonical
from dr_batch import channels

HERE = Path(__file__).resolve().parent
M = dr.M


def vector(col, a):
    return [M.Term([M.Slot("V","x")], np.array([M.SIG[mu][0,a] for mu in range(4)]),
                   colour=[("d","x",col)], name=f"Vplus{a}")]

def derivative(terms, a):
    out=[]
    for t in terms:
        momentum=1j*np.array([M.SIG[mu][0,a] for mu in range(4)])
        tensor=np.multiply.outer(t.tensor,momentum)
        for i in range(len(t.slots)):
            out.append(M.Term(t.slots,tensor,mom_slots=t.mom_slots+[i],hat_mom=t.hat_mom,bilinears=t.bilinears,
                              colour=t.colour,name=f"d{a}.{i}."+t.name,order=t.order))
    return out

def bracket(parts,col):
    terms=M.product(parts[0],parts[1],"comm").terms
    for t in terms:
        t.colour=t.colour+[(col,"_G","_H")]
        t.order+=1
        t.name="comm."+t.name
    return terms

def sources(word):
    letter=word[0]
    spectator={"c":M.ghost_c,"d":lambda col:M.ghost_dc(0,col),"l":lambda col:M.spinor_component(2,col),"v":dr.connection_ghost}[letter]("A")
    # Keep the two colour slots open. The curvature, derivative and commutator terms below are
    # contracted only after retaining both ordered loop momenta.
    pairs=[("f.E",M.f_part("B"),M.E_f("E"))]
    for a,b in ((0,1),(1,0)):
        pairs.append((f"V{a}.d{b}E", vector("B",a), derivative(M.E_f("E"),b)))
        pairs.append((f"V{a}.[V{b},E]",vector("B",a),bracket([vector("_G",b),M.E_f("_H")],"E")))
        pairs.append((f"[V{a},V{b}].E",bracket([vector("_G",a),vector("_H",b)],"B"),M.E_f("E")))
    for name,l,r in pairs:
        yield name,M.product(M.product(spectator,l,"tmp").terms,r,"word").terms

def main():
    rows = []
    counts = Counter()
    for word in channels:
        external = dr.external(word)
        bulk = dr.vertices()
        mixing = (4,) if word[0] != "l" and all(f == "L" for f, _, _ in external) else ()
        n = 0
        for group, source in sources(word):
            for term in source:
                # Two powers of g belong to the finite vertex. Exactly one is left.
                orders = [()] if term.order == 1 else [(j,) for j in (0, 1, 2)] if term.order == 0 else []
                for extra in orders:
                    for insertions in product(*(bulk[i].terms for i in mixing + extra)):
                        terms = [term, *insertions]
                        for edges, ext in ex.en.contractions(terms, external, 1):
                            loop = ex.loop(word)
                            loop.prefactor = Fraction(1)
                            result = {}
                            ex.en.evaluate(loop, terms, edges, ext, external, 1, result)
                            assert all(not re and not im for by_colour in result.values()
                                       for by_degree in by_colour.values() for series in by_degree.values()
                                       for re, im in series.values()), (word, group, edges, ext)
                            row = dr.json_graph(terms, edges, ext)
                            drawing, _ = canonical(row, {t.name:t for t in terms})
                            rows.append(dict(id=len(rows)+1, channel=word, source_term=group,
                                             wick=row, drawing=drawing, projected_laurent=[]))
                            n += 1
        counts[word] = n
    assert len(rows) == 144 and len(counts) == 10
    with gzip.GzipFile(str(HERE/"data/dr_finite_composite.jsonl.gz"), "wb", mtime=0) as out:
        for row in rows:
            out.write((json.dumps(row, separators=(",",":"))+"\n").encode())
    print(len(rows), "finite composite insertions, zero in every projected Laurent coefficient", dict(counts))


if __name__ == "__main__":
    main()
