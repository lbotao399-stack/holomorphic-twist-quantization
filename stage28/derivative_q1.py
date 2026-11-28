#!/usr/bin/env python3
"""Exact full-output one-loop source amplitudes and arbitrary ordered jets.

The recorded Feynman-parameter tensors retain all original external indices,
all colour structures and every external momentum component.  No heat-kernel
file or reduced-letter evaluator is imported.  Complete coefficients for an
arbitrary pair of ordered D_{+ dotted} words are reconstructed by
ordered_word_moment, using the raw slot signature and genE/genL axes.
"""
import argparse
import hashlib
import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp
import exact_fp_engine as E

HERE=Path(__file__).resolve().parent


def channels(left,right):
    odd=(left=="f") != (right=="f")
    # The remaining auxiliary/ghost species are excluded by the explicit
    # original-field 1PI census in derivative_checks.py and the theorem.
    return ["LL","VV"] if odd else ["LV"]


def run_channel(left,right,channel,order=2,xi2=False):
    assert order in (1,2)
    fields=list(channel)
    assert all(f in ("L","V","c") for f in fields)
    externals=[(f,j,chr(67+j)) for j,f in enumerate(fields)]
    family=E.family(left,right)
    engine=E.ExactFPEngine(len(fields),nx=4)
    ring=E.ExactFPRing(E.EX.Model,engine,ldeg=2)
    result={}
    census=[]
    parts=[("E",family["E"],False,False),("Delta0",family["O"],True,False)]
    if xi2:
        parts += [("E_xi2",family["E"],False,True),("Delta0_xi2",family["O"],True,True)]
    for name,source,delta,mixing in parts:
        acc={}
        for seq in E.sequences(delta,mixing):
            if sum(v.order for v in seq)>order:continue
            start=time.monotonic()
            output=ring.run(source,seq,externals,order=order)
            count=0
            for key,polynomial in output.items():
                for powers,dimensional in polynomial.items():
                    for ndegree,tensor in dimensional.items():
                        if tensor.is_zero:continue
                        if delta and family["odd"]:tensor=-tensor
                        slot=acc.setdefault(key,{}).setdefault(powers,{})
                        slot[ndegree]=slot[ndegree]+tensor if ndegree in slot else tensor
                        count+=1
            census.append({"part":name,"sequence":[v.name for v in seq],
                           "nonzero_parameter_tensors_before_summing":count})
            print(left,right,channel,order,name,[v.name for v in seq],count,
                  f"{time.monotonic()-start:.1f}s",flush=True)
        result[name]={key:{powers:{n:v for n,v in values.items() if not v.is_zero}
                              for powers,values in poly.items()
                              if any(not v.is_zero for v in values.values())}
                      for key,poly in acc.items()
                      if any(not v.is_zero for values in poly.values() for v in values.values())}
    return {"left":left,"right":right,"channel":channel,"order":order,"xi2":xi2,
            "externals":externals,"results":result,"mons":ring.mons,
            "angular_ranks":sorted(engine.angular_ranks),"delta_powers":sorted(engine.delta_powers),
            "raw_barred_degrees_in_evanescent_branches":sorted(engine.raw_barred_degrees_in_evanescent_branches),
            "census":census}


def render(data):
    output={k:v for k,v in data.items() if k!="results"}
    output.update(coefficient_field="QQ(i)[d-4]",
        normalization="Coefficient of g^order/(16*pi^2*epsilon); finite evanescent coefficient is -2 times the coefficient of d-4.",
        external_momenta="Every one of the 4*number_of_external_fields components is independent.",
        original_spinor_order=["lambda_+","lambda_-","barlambda_dot+","barlambda_dot-"],
        tensor_axes="All original external vector/spinor axes, genE, genL. Every unlisted tensor entry equals zero.",
        monomial_axes="Four components of each external momentum, followed by the four Feynman-parameter powers.",
        signature="[number_of_lines, [[loop_sign,[external coefficients]],...], [[source letter, connection tag, loop_sign,[external coefficients]],...]]",
        genE=["no_connection","X_connection_dot+","X_connection_dot-","Y_connection_dot+","Y_connection_dot-"],
        genL="Slot variable index is 2*source_slot + dotted_index. The monomial list is complete through degree two.",
        ordered_words="Use ordered_word_moment. Connection tag s is a slot marker; its scalar Duhamel integration is replaced by the actual connection-position sum for ordered words.",
        wick_evaluator_sha256=E.ORIGINAL_FP_EVALUATOR_SHA256,
        result_kind="Complete original-field 1PI graph contribution in this channel. It equals the specified field-output Q1 coefficient in the attainable full-restored-action normalization b=r_V=0; see finite_normalization.md. Other finite schemes retain the explicit Ward-identity residual.",
        finite_source_prescription="After fixing b=r_V=0, impose zero finite changes of the original source and its classical partner. This is an explicit source normalization, not a quotient by equations of motion.")
    if data["xi2"] or any(data[key] not in ("f","lb0","lb1") for key in ("left","right")):
        output["result_kind"]="Exact evanescent graph contribution in an extended source or ghost sector. The derivative theorem does not fix every finite restoring bracket in this sector."
        output["finite_source_prescription"]="Extended source/ghost normalization requires its additional Ward terms; this output alone is not asserted to equal the complete Q1 coefficient."
    results={}
    for part,records in data["results"].items():
        rows=[]
        for (colour,signature),polynomial in sorted(records.items(),key=lambda x:repr(x[0])):
            terms=[]
            for powers,dimensional in sorted(polynomial.items()):
                for degree,tensor in sorted(dimensional.items()):
                    terms.append({"external_and_parameter_powers":list(powers),"dimensional_power":degree,
                                  "tensor":E.serial_tensor(tensor)})
            rows.append({"colour":colour,"signature":signature,"polynomial":terms})
        results[part]=rows
    output["results"]=results
    return output


def load_raw(name):
    """Read the complete checked-in JSON, without needing a private cache."""
    file=HERE/("derivative_raw_"+name+".json")
    stored=json.loads(file.read_text())
    def immutable(value):
        return tuple(immutable(x) for x in value) if isinstance(value,list) else value
    result={k:stored[k] for k in ("left","right","channel","order","xi2","externals","mons","angular_ranks","delta_powers","census")}
    if "raw_barred_degrees_in_evanescent_branches" in stored:
        result["raw_barred_degrees_in_evanescent_branches"]=stored["raw_barred_degrees_in_evanescent_branches"]
    result["mons"]=[tuple(m) for m in result["mons"]]
    result["results"]={}
    for part,rows in stored["results"].items():
        records={}
        for row in rows:
            key=(immutable(row["colour"]),immutable(row["signature"]))
            polynomial={}
            for term in row["polynomial"]:
                data=term["tensor"]
                assert data["unlisted_entries"]=="0"
                tensor=E.zero(tuple(data["shape"]))
                for ix,value in data["entries"]:
                    tensor[tuple(ix)]=sp.sympify(value,locals={"I":sp.I})
                polynomial.setdefault(tuple(term["external_and_parameter_powers"]),{})[term["dimensional_power"]]=tensor
            records[key]=polynomial
        result["results"][part]=records
    return result


def shifted_slot_momenta(signature):
    n,lines,slots=signature
    ne=len(lines[0][1])
    external=sp.symbols("p0:"+str(4*ne))
    parameters=sp.symbols("x0:"+str(n))
    output=[]
    for letter,weight,sk,cs in slots:
        row=[]
        for dotted in range(2):
            row.append(sp.expand(sum(
                E.CV.SIG[mu][0,dotted]*external[4*j+mu]*(
                    cs[j]-sk*sum(parameters[i]*lines[i][0]*lines[i][1][j] for i in range(n)))
                for j in range(ne) for mu in range(4))))
        output.append(row)
    return external,parameters,output


def exponential_jet(loop_monomial,derivatives,shifted):
    """D_1...D_r z^monomial exp(i sum z_slot Q_slot), evaluated at z=0.

    Each derivative is (dotted_index, tuple_of_slots).  At most two
    derivatives land on z, by the independently proved null-direction bound.
    This formula has no derivative-order cutoff.
    """
    if len(loop_monomial)>len(derivatives):return sp.Integer(0)
    total=0
    factors=[sp.I*sum(shifted[slot][dot] for slot in slots) for dot,slots in derivatives]
    for picked in itertools.permutations(range(len(derivatives)),len(loop_monomial)):
        if any(derivatives[pos][0]!=var%2 or var//2 not in derivatives[pos][1]
               for var,pos in zip(loop_monomial,picked)):
            continue
        total+=sp.prod(factors[j] for j in range(len(derivatives)) if j not in picked)
    return sp.expand(total)


def ordered_word_moment(signature,loop_monomial,genE,left_word,right_word):
    """Arbitrary ordered covariant derivatives, through the contributing g^1 source terms.

    Words contain dotted indices 0 or 1 in the displayed order.
    The order-g connection at position k differentiates V and the original
    field on its left, and only the original field on its right.
    """
    assert all(a in (0,1) for a in (*left_word,*right_word))
    _,_,shifted=shifted_slot_momenta(signature)
    slots=signature[2]
    groups={letter:tuple(j for j,s in enumerate(slots) if s[0]==letter) for letter in ("X","Y")}
    words={"X":tuple(left_word),"Y":tuple(right_word)}
    if genE==0:
        assert all(s[1]=="1" for s in slots)
        derivatives=[(dot,groups[letter]) for letter in ("X","Y") for dot in words[letter]]
        return exponential_jet(loop_monomial,derivatives,shifted)
    letter="X" if genE in (1,2) else "Y"
    dot=(genE-1)%2
    connections=[j for j,s in enumerate(slots) if s[0]==letter and s[1]=="s"]
    assert len(connections)==1,(signature,genE)
    original=tuple(j for j in groups[letter] if j!=connections[0])
    total=0
    for position,component in enumerate(words[letter]):
        if component!=dot:continue
        derivatives=[]
        for other in ("X","Y"):
            if other!=letter:
                derivatives += [(a,groups[other]) for a in words[other]]
            else:
                derivatives += [(a,groups[letter] if j<position else original)
                                for j,a in enumerate(words[other]) if j!=position]
        total+=exponential_jet(loop_monomial,derivatives,shifted)
    return sp.expand(total)


def dirichlet(expression,parameters):
    if not parameters:return sp.expand(expression)
    poly=sp.Poly(sp.expand(expression),*parameters)
    return sp.expand(sum(c*sp.Rational(math.prod(math.factorial(a) for a in mon),
                                      math.factorial(len(parameters)-1+sum(mon)))
                         for mon,c in poly.terms()))


def evaluate_words(data,left_word=(),right_word=(),dimensional_power=1,part=None):
    """Complete original external tensors and colours for the requested words.

    No polarizations are contracted.  Dictionary keys are (colour,external
    indices); coefficients are polynomials in all external momenta.
    """
    output={}
    for name,records in data["results"].items():
        if part is not None and name!=part:continue
        for (colour,signature),polynomial in records.items():
            external,parameters,_=shifted_slot_momenta(signature)
            moment_cache={}
            for powers,dimensional in polynomial.items():
                tensor=dimensional.get(dimensional_power)
                if tensor is None:continue
                multiplier=sp.prod(p**a for p,a in zip(external,powers[:len(external)]))
                multiplier*=sp.prod(x**a for x,a in zip(parameters,powers[len(external):]))
                for index in np.ndindex(tensor.shape):
                    value=tensor[index]
                    if not value:continue
                    ext,genE,genL=index[:-2],index[-2],index[-1]
                    moment_key=(genE,genL)
                    if moment_key not in moment_cache:
                        moment_cache[moment_key]=ordered_word_moment(signature,data["mons"][genL],genE,left_word,right_word)
                    moment=moment_cache[moment_key]
                    if moment==0:continue
                    key=(colour,ext)
                    term=dirichlet(multiplier*moment,parameters)*E.expression(value)
                    if dimensional_power==1:term*=-2
                    output[key]=output.get(key,0)+term
    return {key:sp.expand(value) for key,value in output.items() if sp.expand(value)!=0}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("left")
    parser.add_argument("right")
    parser.add_argument("channel")
    parser.add_argument("--order",type=int,default=2)
    parser.add_argument("--xi2",action="store_true")
    args=parser.parse_args()
    name=f"{args.left}_{args.right}_{args.channel}_g{args.order}"+("_xi2" if args.xi2 else "")
    data=run_channel(args.left,args.right,args.channel,args.order,args.xi2)
    output=render(data)
    file=HERE/("derivative_raw_"+name+".json")
    file.write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps({"output":str(file),"sha256":hashlib.sha256(file.read_bytes()).hexdigest(),
                      "nonzero_record_counts":{part:len(records) for part,records in data["results"].items()},
                      "angular_ranks":data["angular_ranks"],"delta_powers":data["delta_powers"]}),flush=True)


if __name__=="__main__":main()
