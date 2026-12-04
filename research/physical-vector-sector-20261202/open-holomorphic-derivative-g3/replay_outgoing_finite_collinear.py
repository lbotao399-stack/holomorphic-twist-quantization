#!/usr/bin/env python3
"""Primitive outgoing and paired marked form factors at collinear barred shifts.

No bridges, source partners, or incoming subtraction are included. The
polynomial key encodes propagator multiplicities before integration.
"""
from collections import defaultdict
import json
import sys
import numpy as np
import probe_ff_derivative as P
from collinear_bubble_moments import moment
from replay_outgoing_charged import (ChargedRing,COLORS,
                                     rigid_full,gauge_full)
R,B,L,S = P.R,P.B,P.L,P.S
MD=R.MD
EXT = [("L", (1, 0, 0), "C"), ("V", (0, 1, 0), "D"), ("V", (0, 0, 1), "E")]


class Collinear(B.Engine):
    def __init__(self,shape):
        super().__init__(3,2)
        self.shape=(shape[2],shape[0],shape[1])  # gluino, first V, second V
        self.trans=np.eye(4)[3]
        assert P.p_dir@self.trans==0
        self.tags={}
        self.orders=[]
        self.ea=(0,0,0,0,1,0,0,0,0,0,0,0)
        self.eb=(0,0,0,0,0,0,0,0,1,0,0,0)
        self.eab=tuple(a+b for a,b in zip(self.ea,self.eb))

    def code(self,t):
        if t not in self.tags:
            self.tags[t]=16**len(self.orders)
            self.orders.append(t)
        return self.tags[t]

    def decode(self,num):
        out=[]
        for t in self.orders:
            assert num>=0
            num,r=divmod(num,16)
            if r:
                out.append((t,r))
        assert num==0
        return tuple(sorted(out))

    def momvec(self,mom,axis):
        loop,cs=mom
        t=B.Engine.momvec(self,(loop,[0]*3),axis).t
        t[(0,self.zero_k,self.zero_e)] = sum(c*h for c,h in zip(cs,self.shape))*self.trans
        for j,e in ((1,self.ea),(2,self.eb)):
            if cs[j]:
                t[(0,self.zero_k,e)]=cs[j]*P.p_dir
        return B.PT([axis],t)

    def inv_sq(self,mom):
        loop,cs=mom
        assert loop in (1,-1)
        t=loop*sum(c*h for c,h in zip(cs,self.shape))
        unit=self.code(t)
        zero=(unit,self.zero_k,self.zero_e)
        res={zero:np.array(1+0j)}
        lin={}
        for j,e in ((1,self.ea),(2,self.eb)):
            for mu,z in enumerate(P.p_dir):
                if z and cs[j]:
                    k=tuple(int(mu==i) for i in range(4))
                    lin[(unit,k,e)]=np.array(2*loop*cs[j]*z)
        q=B.PT([],lin)
        res.update(self.scale(self.mul(B.PT([],dict(res)),q),-1).t)
        res.update(self.mul(self.mul(B.PT([],{zero:np.array(1+0j)}),q),q).t)
        return B.PT([],res)

    def uv(self,tensor,hat_rank):
        # Hook name belongs to the pinned engine; retain all mixed numerator
        # moments, without carrying out a Taylor UV truncation.
        return {(m,k,hat_rank):v for (m,k,e),v in tensor.t.items()
                if e==self.eab and all(k[i]%2==0 for i in (0,1,2))}


def rational(z):
    z=complex(z)
    return S.Rational(z.real)+S.I*S.Rational(z.imag)


def canon_logs(d,coef):
    root, exact = S.integer_nthroot(d,2)
    assert exact, d
    return {int(prime):2*k*coef for prime,k in S.factorint(root).items()}


def collect(shape,mode, *, color_function=None, output_suffix="", expected_marked=None):
    ghost=mode=="gauge"
    marked=mode.startswith("marked-")
    noncommuting=mode.endswith("-noncommuting")
    label_mode=mode+output_suffix
    COLORS.update(dict(zip("ABCDE",(0,1,2,2,2))))
    if noncommuting:
        assert marked
        mode=mode.removesuffix("-noncommuting")
        COLORS.update(dict(zip("ABCDE",(0,1,0,0,2))))
    if marked:
        _,site,kind=mode.split("-")
        vertex,_=R.sources(site,kind,0)
        nmax=3
    else:
        vertex=gauge_full() if ghost else rigid_full()
        nmax=2
    opts={"extra":MD.mixing()} if ghost else {}
    totals=defaultdict(lambda:S.S.Zero)
    records=[]
    for seq in L.sequences(R.R.ORD,nmax,**opts):
        if sum(v.order for v in seq)>nmax:
            continue
        eng=Collinear(shape)
        ring=ChargedRing(eng,{})
        ring.run(vertex,seq,EXT,order=3)
        values=defaultdict(lambda:S.S.Zero)
        for by_color in ring.store.values():
            for ck,coeffs in by_color.items():
                color=P.su2(ck,COLORS) if color_function is None else color_function(ck)
                for (tag,barred,hats),parts in coeffs.items():
                    dpoly={h:rational(P.v_dir @ arr[2] @ P.v_dir)*color
                           for h,arr in parts.items() if h in (0,1)}
                    if not any(dpoly.values()):
                        continue
                    for (what,scale),coef in moment(eng.decode(tag),barred,hats).items():
                        c=S.Rational(coef.numerator,coef.denominator)
                        if what=="pole":
                            values["pole"]+=c*dpoly.get(0,0)
                            values["evanescent"]-=2*c*dpoly.get(1,0)
                        elif what=="constant":
                            values["finite rational"]+=c*dpoly.get(0,0)
                        else:
                            for prime,val in canon_logs(scale,c*dpoly.get(0,0)).items():
                                values[f"log {prime}"]+=val
        label=tuple(v.name for v in seq)
        output={k:v for k,v in values.items() if v}
        print(label,output,flush=True)
        for k,v in output.items():
            totals[k]+=v
        records.append([label,{k:str(v) for k,v in output.items()}])
        (L.OUT/f"finite-collinear-{label_mode}-{'-'.join(map(str,shape))}.json").write_text(
            json.dumps(records,indent=2)+"\n")
    print("TOTAL",shape,mode,{k:v for k,v in totals.items() if v},flush=True)
    if marked:
        # IR-safe nonexceptional tensor integration must leave only the
        # explicit evanescent part, with no ordinary finite terms.
        expected=2 if site=="A" else -2
        if noncommuting:
            expected={("A","partial"):S.Rational(2,3),("B","partial"):-S.Rational(2,3),
                      ("A","connection"):1,("B","connection"):-S.Rational(1,2)}[site,kind]
        if expected_marked is not None:
            expected=expected_marked
        assert {k:v for k,v in totals.items() if v} == {"evanescent":expected}
        return totals
    expected = (S.Rational(5,2),-S.Rational(7,6)) if ghost else (-5,S.Rational(5,6))
    assert (totals["pole"], totals["evanescent"]) == expected, (totals,expected)


if __name__=="__main__":
    mode=sys.argv[1]
    shape=tuple(map(int,sys.argv[2:])) or (1,2,4)
    collect(shape,mode)
