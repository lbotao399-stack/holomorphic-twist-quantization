#!/usr/bin/env python3
"""Reintegrate the ordinary four-vector 1PI source pole, with no Ward input."""
import json
from pathlib import Path
import itertools
import sys
import numpy as np
from collections import defaultdict
sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
import model as MD
import bmhv as B

# Four-dimensional conversion of the declared Cartesian polarization.
spin_matrix = np.array([np.array(x.tolist(), dtype=complex) for x in MD.CV.SIG])
spin_matrix = np.linalg.inv(spin_matrix.reshape(4,4).T)
assert np.array_equal(2*spin_matrix, np.round(2*spin_matrix))

def quartic_vertex():
    # The fully barred component of -g² tr([V_mu,V_nu][V_mu,V_nu])/4.
    d = np.eye(4, dtype=complex)
    tensor = -0.25 * MD.g**2 * np.einsum("mr,ns->mnrs", d, d)
    return B.Vertex("4g", [B.Term([B.Slot("V", x) for x in "abcd"],tensor,
        colour=[("_x","a","b"),("_x","c","d")],name="4g_bb")],2)

source = MD.product(MD.f_part("A"), MD.f_part("B"), "f_times_f")
external = [("V", j, c) for j, c in enumerate("CDEG")]
class PoleAngular(B.Engine):
    # Common exact integer scale for spherical moments up to six powers.
    def uv(self, poly, hat_degree):
        assert hat_degree == 0
        result = {}
        for (den_power, exponents, exterior), value in poly.t.items():
            degree = sum(exponents)
            if degree + 4 != 2 * den_power or any(a % 2 for a in exponents):
                continue
            numerator = np.prod([B.dfact(a-1) for a in exponents])
            denominator = (1, 4, 24, 192)[degree//2]
            result[exterior] = result.get(exterior, 0) + value * (192//denominator * numerator)
        return result


class FastPoleRing(B.Ring):
    def __init__(self, model, integrator):
        super().__init__(model,integrator)
        self.store = {}
    def evaluate(self, terms, legs, lines, assign, externals, results):
        if any(slot.hat for term in terms for slot in term.slots):
            return  # All hat indices close internally and give O(d-4), irrelevant to the ordinary pole.
        key = (terms, legs)
        ordered = sorted(assign)
        if getattr(self, "_last", None) != key:
            data = defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self, terms, legs, lines, dict(zip(ordered, range(4))), externals, data)
            self._cache = data
            self._last = key
        names = tuple(term.name for term in terms)
        ext_pos = tuple(sorted(("V"+str(j),v) for (v,s),j in assign.items()))
        sub = self.store.setdefault((names,ext_pos),defaultdict(lambda:defaultdict(dict)))
        perm = [assign[x] for x in ordered]
        rename = {externals[i][2]:externals[j][2] for i,j in enumerate(perm)}
        for color, by_exterior in self._cache.items():
            color = tuple(tuple(tuple(rename.get(x,x) for x in word) for word in cls) for cls in color)
            for exterior, by_hat in by_exterior.items():
                assert not any(exterior)
                for power, arr in by_hat.items():
                    slot = sub[color][exterior]
                    slot[power] = slot.get(power,0) + np.transpose(arr,np.argsort(perm))

    def colour(self, terms, lines, assign, externals):
        # Leave dummy-index reduction and antisymmetry to the independent exact checker.
        names = {slot: "e" + str(i) for i, line in enumerate(lines) for slot in line}
        names.update({slot: externals[j][2] for slot, j in assign.items()})
        fs, ds = [], []
        for v, term in enumerate(terms):
            local = {slot.col: names[v, j] for j, slot in enumerate(term.slots)}
            def rename(x):
                return local.get(x, x + str(v) if x.startswith("_") else x)
            for word in term.colour:
                if word[0] == "d":
                    ds.append(tuple(map(rename, word[1:])))
                else:
                    mapped = tuple(map(rename, word))
                    if len(set(mapped)) != 3:
                        return None
                    fs.append(mapped)
        return 1, (tuple(fs), tuple(ds))


out = {}
ordinary = (MD.three_gluon(),quartic_vertex())
for seq in itertools.chain.from_iterable(itertools.product(ordinary,repeat=n) for n in range(1,5)):
    k = sum(v.order for v in seq)
    if k > 4 or k < 2 or not any(x.order + k == 4 for x in source.terms):
        continue
    ring = FastPoleRing(MD.Model, PoleAngular(n_ext=4, emax=0))
    ring.run(source, seq, external, order=4)
    poles = {}
    matrix = 2 * spin_matrix
    for (names, exterior_sites), colors in ring.store.items():
        label = "|".join(v.name for v in seq)+" :: "+",".join(names)+" :: "+str(exterior_sites)
        for color, detail in sorted(colors.items()):
            arr = detail.get((0,)*16, {}).get(0)
            if arr is None:
                continue
            spin = 128*np.einsum("abcd,ai,bj,ck,dl->ijkl",arr,matrix,matrix,matrix,matrix,optimize=True)
            assert not np.any(spin.imag)
            assert np.max(np.abs(spin)) < 2**47
            assert np.array_equal(spin.real,np.round(spin.real))
            nonzero = [[int(sum(j*4**(3-i) for i,j in enumerate(ix))),int(spin[ix].real)]
                       for ix in zip(*np.nonzero(spin))]
            if nonzero:
                poles.setdefault(label,{})[json.dumps(color)] = nonzero
    out.update({name: data for name, data in poles.items() if data})
    if any(poles.values()):
        print("+".join(v.name for v in seq), len([x for x in poles.values() if x]), flush=True)
    target = Path(sys.argv[2])
    temp = target.with_suffix(".tmp")
    temp.write_text(json.dumps(out, indent=0) + "\n")
    temp.replace(target)
print("graph records:", len(out), flush=True)
