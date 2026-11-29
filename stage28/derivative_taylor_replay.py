#!/usr/bin/env python3
"""Independent denominator-Taylor replay of the exact Feynman-parameter data.

The integration is performed before any Feynman shift and uses the geometric
Taylor expansion of each propagator.  Original action vertices and the Wick
enumerator are shared; the momentum integration and source realization are
independent.  Every external component and colour is retained.
"""
import itertools
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
import exact_fp_engine as E
import derivative_q1 as D


class TaylorEngine(E.EX.ExactEngine):
    def __init__(self,ne,emax):
        E.B.Engine.__init__(self,ne,emax)

    def momvec(self,mom,axis):
        sk,cs=mom
        result={}
        for mu in range(4):
            if sk:
                power=[0]*4;power[mu]=1
                tensor=E.zero((4,));tensor[mu]=sk
                result[(0,tuple(power),self.zero_e)]=tensor
            for j,c in enumerate(cs):
                if c:
                    power=[0]*(4*self.NE);power[4*j+mu]=1
                    key=(0,self.zero_k,tuple(power))
                    tensor=E.zero((4,));tensor[mu]=c
                    result[key]=result[key]+tensor if key in result else tensor
        return E.B.PT([axis],result)

    def inv_sq(self,mom):
        sk,cs=mom
        assert sk in (-1,1)
        polynomial={}
        for j,c in enumerate(cs):
            if not c:continue
            for mu in range(4):
                ke=[0]*4;ke[mu]=1
                ee=list(self.zero_e);ee[4*j+mu]=1
                key=(0,tuple(ke),tuple(ee))
                polynomial[key]=polynomial.get(key,0)+2*sk*c
        for j,a in enumerate(cs):
            for k,b in enumerate(cs):
                if not a*b:continue
                for mu in range(4):
                    ee=list(self.zero_e);ee[4*j+mu]+=1;ee[4*k+mu]+=1
                    key=(0,self.zero_k,tuple(ee))
                    polynomial[key]=polynomial.get(key,0)+a*b
        total={(1,self.zero_k,self.zero_e):1}
        term=dict(total)
        for degree in range(1,self.EMAX+1):
            following={}
            for (m,ke,ee),a in term.items():
                for (_,kv,ev),b in polynomial.items():
                    ext=tuple(x+y for x,y in zip(ee,ev))
                    if sum(ext)>self.EMAX:continue
                    key=(m+1,tuple(x+y for x,y in zip(ke,kv)),ext)
                    following[key]=following.get(key,0)-a*b
            term=following
            for key,v in term.items():total[key]=total.get(key,0)+v
        return E.B.PT([],{key:E.array(v) for key,v in total.items() if v})

    def uv(self,polynomial,hat_count):
        output={}
        for (m,ke,ee),value in polynomial.t.items():
            if any(a%2 for a in ke):continue
            degree=sum(ke)+hat_count
            if degree%2 or degree+4!=2*m:continue
            half=degree//2
            numerator=math.prod(E.B.dfact(a-1) for a in ke)
            denominator=math.prod(4+2*j for j in range(half))
            term=value*sp.Rational(numerator,denominator)
            output[ee]=output[ee]+term if ee in output else term
        return output


def original_sources(left,right):
    def pieces(kind,col,breaking=False):
        if kind=="f":return E.FV.E_f(col) if breaking else E.FV.f_part(col)
        if kind.startswith("lb"):return [] if breaking else E.FV.spinor_component(2+int(kind[2]),col)
        raise ValueError(kind)
    parity={"f":0,"lb0":1,"lb1":1}
    ox,oy=pieces(left,"A"),pieces(right,"B")
    ex,ey=pieces(left,"A",True),pieces(right,"B",True)
    terms=E.FV.exact_product(ex,oy,"E").terms
    second=E.FV.exact_product(ox,ey,"E").terms
    for t in second:t.tensor=t.tensor*((-1)**parity[left])
    return {"E":E.B.Vertex("E",terms+second,0),"O":E.FV.exact_product(ox,oy,"O"),
            "odd":bool((parity[left]+parity[right])%2)}


def calculate(left,right,channel,order=2):
    source=original_sources(left,right)
    fields=list(channel)
    external=[(f,j,chr(67+j)) for j,f in enumerate(fields)]
    engine=TaylorEngine(len(fields),3 if order==1 else 2)
    ring=E.EX.ExactRing(E.EX.Model,engine)
    result={}
    for name,vertex,delta in (("E",source["E"],False),("Delta0",source["O"],True)):
        output={}
        for sequence in E.sequences(delta,False):
            if sum(v.order for v in sequence)>order:continue
            values=ring.run(vertex,sequence,external,order=order)
            for colour,polynomial in values.items():
                for exponent,dimensional in polynomial.items():
                    for power,tensor in dimensional.items():
                        if tensor.is_zero:continue
                        if delta and source["odd"]:tensor=-tensor
                        slot=output.setdefault(colour,{}).setdefault(exponent,{})
                        slot[power]=slot[power]+tensor if power in slot else tensor
        result[name]=output
    return result


def expressions(result,power,part):
    output={}
    for colour,polynomial in result[part].items():
        for exponent,dimensional in polynomial.items():
            if power not in dimensional:continue
            p=sp.symbols("p0:"+str(len(exponent)))
            moment=sp.prod(v**degree for v,degree in zip(p,exponent))
            tensor=dimensional[power]
            for ix in np.ndindex(tensor.shape):
                if not tensor[ix]:continue
                coefficient=E.expression(tensor[ix])*(-2 if power==1 else 1)*moment
                output[(colour,ix)]=output.get((colour,ix),0)+coefficient
    return {k:sp.expand(v) for k,v in output.items() if sp.expand(v)!=0}


def main():
    checks={}
    witness=[]
    for name in ("f_f_LV_g2","f_lb0_LL_g2","f_lb1_LL_g2"):
        data=D.load_raw(name)
        independent=calculate(data["left"],data["right"],data["channel"],data["order"])
        for part in ("E","Delta0"):
            for power in (0,1):
                fp=D.evaluate_words(data,dimensional_power=power,part=part)
                tay=expressions(independent,power,part)
                keys=set(fp)|set(tay)
                checks[f"{name}_{part}_n{power}"]=all(sp.expand(fp.get(k,0)-tay.get(k,0))==0 for k in keys)
                assert checks[f"{name}_{part}_n{power}"],[(k,fp.get(k,0),tay.get(k,0)) for k in keys if sp.expand(fp.get(k,0)-tay.get(k,0))!=0][:3]
                witness.append({"channel":name,"part":part,"dimensional_power":power,
                                "complete_polynomial_entries_compared":len(keys),"equal":True})
                print(name,part,power,len(keys),"equal",flush=True)
    output={"scope":"Zero-jet complete original field tensors; independent momentum integration, shared original action/Wick enumeration.",
            "check_count":len(checks),"all_pass":all(checks.values()),"checks":checks,"comparisons":witness}
    Path(__file__).with_suffix(".json").write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":main()
