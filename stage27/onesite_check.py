#!/usr/bin/env python3
"""Stage 27: the one-site (derivation) part of the BMHV class of s_1 on letter pairs.

For every family of stage26/chiral (general N=1 theory, sterile partners), sum all insertions and both representatives of
every ghost output, and keep the graph terms whose colour network contains a delta between an input letter index (A, B)
and an output index: these are the terms in which one letter is a spectator, (d_1 X) Y or X (d_1 Y).  Result: they cancel
exactly in every family, so before the finite counterterms the minimal-subtraction d_1 on letter pairs is pure bracket.
Usage: python3 stage27/onesite_check.py  -> stage27/onesite_gen.json      (needs the stage26/chiral engine outputs)"""
import gc, json, sys
from collections import defaultdict
from pathlib import Path
HERE = Path(__file__).resolve().parent
CH = HERE.parent / "stage26" / "chiral"
sys.path[:0] = [str(CH), str(CH.parent), str(HERE.parents[0] / "stage25")]
import sympy as sp
import ncell as NC, ntaylor as NT, dpost as DP, gcompare as GC

out = {}
for name, (X, Y, chans) in NT.fams("P").items():
    acc = defaultdict(int)
    for code in NT.with_ghost_channels(chans):
        data = NT.load_channel("gen", X, Y, code); ext = data["externals"]
        pre = DP.prefactors(data, list(data["results"].keys())); del data
        for (ck, sig), P in pre.items():
            if P == 0 or not (ck[1] and any(set(p) & {"A", "B"} for p in ck[1])):
                continue
            e = GC._onshell(P, ext); e = DP.s_integral(e) if e.has(DP.s_) else e
            labels = [NC.corner_of(L) for L in DP.nodes(sig)]
            acc[(str(ck), str(labels), sig[0])] += e
        gc.collect()
    # the Feynman-parameter integrands are summed per (network, node pattern); a nonzero sum would be a one-site term
    nonzero = {k: str(sp.expand(v))[:200] for k, v in acc.items() if sp.expand(v) != 0}
    out[name] = dict(one_site_graph_terms=len(acc), nonzero_after_sum=len(nonzero), examples=list(nonzero.items())[:3])
    print(f"{name:16s} one-site graph terms {len(acc):3d}, nonzero after summing insertions and channels: {len(nonzero)}", flush=True)
json.dump(out, open(HERE / "onesite_gen.json", "w"), indent=1)
