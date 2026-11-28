#!/usr/bin/env python3
"""Complete-colour original-spinor densities for every ordered derivative word.

The exact raw graph tensors themselves show that every explicit source
connection and every loop-exponential term cancels.  The remaining triangle
densities are put on a common simplex by a permutation of its vertices;
one-site bubbles have fixed source momenta.  This is a change of integration
variables only: external momenta, spinor indices and colours remain free.
"""
import itertools
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
import derivative_q1 as D
import exact_fp_engine as E


def source_corner(signature,letter,corner):
    _,lines,slots=signature
    total=[0]*len(lines[0][1])
    skline,cline=lines[corner]
    for name,weight,sk,cs in slots:
        if name==letter:
            assert weight=="1"
            total=[a+b-sk*skline*c for a,b,c in zip(total,cs,cline)]
    return tuple(total)


def exact_densities(data):
    p=sp.symbols("p0:8")
    x=sp.symbols("x0:3")
    result={}
    phase_records={}
    cancellations={"all_explicit_connection_coefficients_zero":True,
                   "all_loop_exponential_coefficients_zero":True,
                   "all_four_dimensional_pole_coefficients_zero":True}
    for part,records in data["results"].items():
        for (colour,signature),polynomial in records.items():
            n,lines,slots=signature
            corners=[(source_corner(signature,"X",i),source_corner(signature,"Y",i)) for i in range(n)]
            if len(set(corners))==1:
                kind="fixed_source_momenta"
                phase=corners[0]
                mapping=None
            else:
                assert n==3,(colour,signature)
                rest=[c for c in corners if c not in [((0,0),(1,1)),((1,1),(0,0))]]
                assert len(rest)==1 and rest[0] in [((1,0),(0,1)),((0,1),(1,0))],corners
                standard=[rest[0],((0,0),(1,1)),((1,1),(0,0))]
                assert sorted(corners)==sorted(standard),corners
                phase=tuple(standard)
                mapping=[standard.index(c) for c in corners]
                kind="triangle"
            key=(colour,kind,phase)
            phase_records[key] = {"kind":kind,"source_momentum_corners":phase}
            tensors=result.setdefault(key,{})
            for powers,dimensional in polynomial.items():
                for power,tensor in dimensional.items():
                    if power==0 and not tensor.is_zero:
                        cancellations["all_four_dimensional_pole_coefficients_zero"]=False
                    if power!=1:continue
                    momentum=sp.prod(v**a for v,a in zip(p,powers[:8]))
                    if kind=="triangle":
                        parameter=sp.prod(x[mapping[i]]**a for i,a in enumerate(powers[8:8+n]))
                    else:
                        parameter=sp.Rational(math.prod(math.factorial(a) for a in powers[8:8+n]),
                                              math.factorial(n-1+sum(powers[8:8+n])))
                    for index in np.ndindex(tensor.shape):
                        value=tensor[index]
                        if not value:continue
                        genE,genL=index[-2:]
                        if genE!=0:cancellations["all_explicit_connection_coefficients_zero"]=False
                        if data["mons"][genL]:cancellations["all_loop_exponential_coefficients_zero"]=False
                        assert genE==0 and not data["mons"][genL],(part,colour,signature,index)
                        output=index[:-2]
                        coefficient=-2*E.expression(value)*momentum*parameter
                        tensors[output]=tensors.get(output,0)+coefficient
    assert all(cancellations.values()),cancellations
    output=[]
    for key,tensor in sorted(result.items(),key=lambda x:repr(x[0])):
        colour,kind,phase=key
        row={"colour":colour,**phase_records[key],"external_shape":[4 if f in ("L","V") else 1 for f,_,_ in data["externals"]],
             "unlisted_entries":"0","entries":[]}
        for ix,c in sorted(tensor.items()):
            c=sp.expand(c)
            if kind=="triangle":c=sp.expand(c.subs(x[0],1-x[1]-x[2]))
            if c:row["entries"].append({"external_indices":ix,"coefficient":str(sp.factor(c))})
        if row["entries"]:output.append(row)
    return output,cancellations


def main():
    results={}
    checks={}
    for name in ("f_f_LV_g2","f_lb0_LL_g2","f_lb1_LL_g2"):
        data=D.load_raw(name)
        density,verified=exact_densities(data)
        for key,value in verified.items():checks[name+"_"+key]=value
        # Integration of the stored full-index density independently recovers
        # the original uncombined signature output at zero derivatives.
        integrated={}
        x1,x2=sp.symbols("x1 x2")
        x0=sp.Symbol("x0")
        for row in density:
            colour=row["colour"]
            for entry in row["entries"]:
                value=sp.sympify(entry["coefficient"],locals={"I":sp.I})
                if row["kind"]=="triangle":
                    value=D.dirichlet(value,(x0,x1,x2))
                key=(colour,tuple(entry["external_indices"]))
                integrated[key]=sp.expand(integrated.get(key,0)+value)
        original=D.evaluate_words(data)
        checks[name+"_complete_zero_jet_integral"]=all(sp.expand(integrated.get(k,0)-original.get(k,0))==0 for k in set(integrated)|set(original))
        assert checks[name+"_complete_zero_jet_integral"]
        results[name]={"external_fields":data["externals"],"records":density}
        print(name,'records',len(density),'nonzero tensor entries',sum(len(r['entries']) for r in density),flush=True)
    output={"coefficient_unit":"g^2/(16*pi^2)",
            "finite_normalization":"Full restored action with b=r_V=0, attainable by the exact canonical normalization in finite_normalization.md; finite original-source and classical-partner changes are zero. One-site equation-of-motion outputs are retained.",
            "external_momenta":"p0,...,p3 are the first complete momentum; p4,...,p7 are the second. No null-plane restriction.",
            "source_momentum_corners":"Each pair (a,b) means a*p_first+b*p_second. Triangle rows have barycentric coordinates (1-x1-x2,x1,x2); fixed rows are already integrated.",
            "all_ordered_derivatives":"Multiply each density by the ordered product of i*source_momentum_{+ dotted} for every derivative on its specified input, then integrate the full simplex. At this coupling and output degree all explicit connection/loop-exponential coefficients vanish as exact tensors; no commutator contribution was discarded.",
            "simplex_monomial_integral":"Integral x0^a0*x1^a1*x2^a2 = a0!*a1!*a2!/(a0+a1+a2+2)!, x0+x1+x2=1.",
            "check_count":len(checks),"all_pass":all(checks.values()),"checks":checks,"results":results}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':main()
