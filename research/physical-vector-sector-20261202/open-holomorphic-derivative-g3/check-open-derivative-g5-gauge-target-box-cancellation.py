#!/usr/bin/env python3
"""Check selected ordinary Ward box coefficients directly from outgoing gauge cuts."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

HERE=Path(__file__).resolve().parent
C=SourceFileLoader("repeated_pentagon",str(
    HERE/"check-open-derivative-g5-gauge-repeated-pentagon-cuts.py")).load_module()

def main():
    parser=ArgumentParser()
    for k in ("low","high","ward","out"):parser.add_argument(k,type=Path)
    parser.add_argument("--target-count",type=int,default=4)
    a=parser.parse_args()
    sources={k:getattr(a,k).read_bytes() for k in ("low","high","ward")}
    low,high,ward=map(json.loads,sources.values())
    assert len(high["rows"])==40 and low["family"]==high["family"]=="gauge"
    partial=ward["signed_exact_mu2_1_including_hat"]["box_coefficients"]
    low_sum=C.I.G.grouped(low["rows"])
    high_sum=C.I.G.grouped(high["rows"])

    # The Ward baseline has already subtracted the low gauge amplitude;
    # only high gauge cuts are needed here. The lowest-cost targets are
    # selected deterministically from their Wick numerator term counts.
    routes=defaultdict(list)
    for r,group in high_sum.items():
        poly=group[0]
        if not any(poly.values()):continue
        for subset in combinations(sorted(set(r)),4):
            label=C.T.label(subset)
            if label in partial:routes[label].append((r,subset))
    unsupported={k:str(-S.sympify(partial[k])/4) for k in sorted(set(partial)-routes.keys())}
    scores={k:sum(len(high_sum[r][0]) for r,_ in v) for k,v in routes.items()}
    ordered=sorted(routes,key=lambda k:(scores[k],k))[:a.target_count]
    out={}
    for name in ordered:
        terms=routes[name]
        want=S.sympify(partial[name])
        checks=[]
        for r,subset in terms:
            # A radius past the low graph valence cannot already occur in
            # the baseline gauge calculation.
            assert r not in low_sum
            got=C.coefficient(r,subset,high_sum[r][0])
            checks.append([r,subset,str(got)])
        measured=S.expand(sum(S.sympify(x[-1]) for x in checks))
        residual=S.expand(want-measured)
        out[name]={"literal_ordinary_before_high":str(-want/4),
                   "literal_high_gauge_outgoing_before_ward_sign":str(-measured/4),
                   "literal_ordinary_after_high":str(-residual/4),
                   "individual_signed_curvature_cuts":checks}
        print(name,out[name]["literal_ordinary_after_high"],len(checks),flush=True)
    a.out.write_text(json.dumps({"targets":out,"unsupported_by_nonzero_high_gauge_polynomials":unsupported,"source_sha256":
                     {k:sha256(v).hexdigest() for k,v in sources.items()}},indent=1)+"\n")

if __name__=="__main__":
    main()
