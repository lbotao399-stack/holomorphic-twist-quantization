"""Recompute the mixed-basis spin and angular factors before colour contraction.

In the component action each term is at most quadratic in sqrt(2) (one action
vertex and one variation). Build it at 1, 2 and 3 to recover its power before
restoring the physical value. Clear the angular denominators at the ring
integral, and certify dyadic tensor products before using NumPy contractions.
"""
from collections import Counter, defaultdict
from itertools import count, product
from math import prod
import gzip
import json

import numpy as np
import sympy as s

from mixed_incidence import HERE, gr, cring
from dr_exact import grid, polygrid, certify
import conventions as cv

B, MM, CM = gr.B, gr.MM, gr.CM
scale = prod((4, 6, 8, 10, 12, 14))


def rational(z):
    return s.Rational(float(np.real(z))) + s.I*s.Rational(float(np.imag(z)))


def spinors(value):
    # Solve the two rank-two systems in mmodel.py over the rational complex numbers.
    rows, rhs, dual_rows, dual_rhs = [], [], [], []
    for mu in range(4):
        dual = MM.C4 @ MM.GAM[mu]
        for j in range(4):
            rows.append([rational(MM.GAM[mu][j,k]) for k in range(2)])
            rhs.append(0 if j < 2 else value*sum(rational(MM.XI_UP[k]*MM.SIG[mu][k,j-2]) for k in range(2)))
            dual_rows.append([rational(dual[k,j]) for k in range(2)])
            dual_rhs.append(0 if j < 2 else -value*sum(rational(MM.XI_UP[k]*MM.SIG[mu][k,d]*MM.EPS[d,j-2])
                                                          for k,d in product(range(2),repeat=2)))
    def solve(a,b):
        mat = s.Matrix(a)
        x, parameters = mat.gauss_jordan_solve(s.Matrix(b))
        assert not parameters and mat*x == s.Matrix(b)
        return np.array([complex(v) for v in x]+[0j,0j])
    return solve(rows,rhs), solve(dual_rows,dual_rhs)


def vertices(value):
    MM._uid = count()
    MM.SQ2 = CM.SQ2 = value
    MM.XI_PHI, MM.XI_FB = spinors(value)
    MM.V_F = np.array([-1j*value*x for x in MM.XI_LO]+[0,0])
    MM.R_PHI = np.array([-1j*value*x for x in MM.XI_UP]+[0,0])
    model = gr.MJ.build(hat_gluon=False,with_w=True,keep_ds=(3,))
    model["verts"].append(B.Vertex("4g",[MM.retag(t) for t in gr.mext.four_gluon().terms],2))
    ds,db = gr.MJ.insertion_vertices(model,hat_gluon=False)
    quartic=gr.delta_quartic(model,model["R_susy"])
    ds.append(B.Vertex("DS4",quartic,2))
    e,o,_ = gr.letters("O1")
    return {v.name:v for v in [e,o,*model["verts"],*ds,*db]}


def signature(term):
    return (term.name,tuple((sl.f,sl.col,sl.hat,sl.label) for sl in term.slots),
            str(term.mom_slots),str(term.hat_mom),str(term.bilinears),str(term.colour))


class Angular(B.Engine):
    def mul(self, a, b, contract=()):
        if a.t and b.t:
            shape = np.shape(next(iter(a.t.values())))
            dim = prod(shape[a.axes.index(x)] for x,_ in contract)
            # In this engine different denominator powers can end at one output
            # key along several pairs. The number of pairs bounds each group.
            certify(polygrid(a),polygrid(b), max(1,len(a.t)*len(b.t)*dim))
        return super().mul(a,b,contract)

    def uv(self, numerator, hats):
        result = {}
        for (m,k,e),tensor in numerator.t.items():
            degree = sum(k)+hats
            if degree%2 or degree+4!=2*m or any(n%2 for n in k):
                continue
            denominator = prod(4+2*i for i in range(degree//2))
            assert scale%denominator == 0
            integer = scale//denominator * prod(B.dfact(n-1) for n in k)
            power,bound = grid(tensor)
            p = max(power,self.denominator_power)
            self.absolute_bound = ((self.absolute_bound << (p-self.denominator_power)) +
                                   ((bound*integer*self.hat_bound) << (p-power)))
            self.denominator_power = p
            assert self.absolute_bound < 2**51
            result[e]=result.get(e,0)+tensor*integer
        return result


class Ring(cring.CRingT):
    def hat(self,*args):
        result=super().hat(*args)
        if result:
            self.E.hat_bound=max(1,*(abs(int(x)) for x in result[1].values()))
            assert all(x==int(x) for x in result[1].values())
        return result

    def evaluate(self,terms,legs,lines,assign,ext,ignored):
        self.E.absolute_bound = self.E.denominator_power = 0
        raw=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,raw)
        degree=sum(self.power[id(t)] for t in terms)
        root=s.Integer(2)**(degree//2)*(s.sqrt(2) if degree%2 else 1)
        amps=[]
        for colour,series in raw.items():
            for ee,dd in series.items():
                if 1 not in dd or not np.any(dd[1]):
                    continue
                aa=np.asarray(dd[1])
                if self.mode=="ring":
                    vs=[]
                    for i,j in enumerate(ext):
                        if j[0]=="L":vs.append({2:s.Symbol("lbB1"),3:s.Symbol("lbB2")})
                        if j[0]=="V":vs.append({mu:sum(rational(gr.AN.MH[mu,k])*s.Symbol(f"VE{k+1}") for k in (0,1)) for mu in range(4)})
                    mom=s.prod(sum(rational(gr.AN.MH[mu,k])*s.Symbol(f"{'bce'[leg]}{k+1}") for k in (0,1))**ee[4*leg+mu]
                               for leg in range(len(ext)) for mu in range(4) if ee[4*leg+mu])
                    pol=s.expand(-2*root*mom/scale*sum(rational(aa[ix])*s.prod(a[i] for a,i in zip(vs,ix)) for ix in product(*vs)))
                    if pol:
                        self.total[colour] += pol
                        amps.append([list(colour[0]),list(colour[1]),str(pol)])
                else:
                    if self.mode=="CT":
                        if sum(ee)!=1 or ee.index(1)>=4:
                            continue
                        mu=ee.index(1)
                        t=2*s.I*s.Matrix(2,1,lambda i,_: rational(aa[cv.L_MINUS,2+i]))
                        t=t*s.Matrix(1,2,lambda _,j:rational(gr.AN.MH[mu,j]))
                    else:
                        if any(ee):
                            continue
                        t=-2*s.Matrix(2,4,lambda i,j:rational(aa[cv.L_MINUS,2+i,j])) * s.Matrix(4,2,lambda i,j:rational(gr.AN.MH[i,j]))
                    t=t*(rational(gr.MD.KS)*root/scale)
                    for i,j in product(range(2),repeat=2):
                        if t[i,j]:
                            self.total[colour,i,j]+=t[i,j]
                            amps.append([list(colour[0]),list(colour[1]),i,j,str(t[i,j])])
        if amps or self.keep_zero:
            def name(h):
                slot=terms[h[0]].slots[h[1]]
                return cring.fkey(slot)+("h" if slot.hat else "")
            self.rows.append(dict(terms=[t.name for t in terms],edges=[[a,b,name(a),name(b)] for a,b in lines],
                                  external=[[h,k,name(h)] for h,k in assign.items()],amplitudes=amps))


def main():
    # Keep the matrices for the action at three dyadic interpolation nodes.
    sets=[vertices(x) for x in (1,2,3)]
    rings=json.loads((HERE/"mixed_ring_input.json").read_text())
    spectator=json.loads((HERE/"mixed_spectator_input.json").read_text())
    used = sets[0].keys()
    powers={}
    for name in used:
        for a,b,c in zip(*(v[name].terms for v in sets),strict=True):
            assert signature(a)==signature(b)==signature(c)
            k=next((k for k in (0,1,2) if np.array_equal(2**k*a.tensor,b.tensor) and np.array_equal(3**k*a.tensor,c.tensor)),None)
            assert k is not None,(name,a.name)
            assert grid(a.tensor)[0]<=8
            powers[id(a)]=k
    records=[]
    def run(name,src,seq,ext,emax,order,mode):
        ring=Ring(gr.MD.Model,Angular(len(ext),emax))
        ring.total=Counter();ring.rows=[];ring.power=powers;ring.mode=mode;ring.keep_zero=True
        ring.run(sets[0][src],[sets[0][n] for n in seq],ext,order=order)
        if ring.rows:
            records.append(dict(order=order,mode=mode,sequence=name,wick=ring.rows))
        return {key:s.expand(v) for key,v in ring.total.items() if s.expand(v)!=0}
    for order,table in rings.items():
        actions=[v for k,v in sets[0].items() if k not in ("E","O","mix") and not k.startswith(("DS","DB"))]
        defects=[v for k,v in sets[0].items() if k.startswith(("DS","DB")) and (k!="DS4" or order=="3")]
        seen=set()
        for label,src,insert in (("E","E",None),("D","O",defects)):
            for sequence in gr.sequences(actions,insert,int(order)):
                names=[v.name for v in sequence]
                name=label+":"+">".join(names)
                assert name not in seen
                seen.add(name)
                ext=[("SbP",0,"C"),("L",1,"D")]+([("V",2,"E")] if order=="3" else [])
                out=run(name,src,names,ext,3-int(order),int(order),"ring")
                expected={(tuple(map(tuple,f)),tuple(map(tuple,d))):s.sympify(v) for f,d,v in table.get(name,[])}
                assert expected==out,(order,name,expected,out)
        assert set(table)<=seen
    # g3analyze.factors performs only the algebraic expansion of rA.
    import g3analyze as ga
    for name,values in spectator.items():
        typ,comb=name.split(":");src,*seq=comb.split(">")
        ext=[("L",0,"C"),("L",1,"D"),("c" if typ=="CT" else "V",2,"E")]
        out=run(name,src,seq,ext,int(typ=="CT"),2,typ)
        joined=Counter()
        for (colour,i,j),cf in out.items():
            for weight,(f,d) in ga.factors(colour):
                fs=tuple(tuple(k[1:] if k[0]=="F" else k) for k in f)
                joined[fs,tuple(map(tuple,d)),i,j]+=weight*cf
        ref=Counter()
        for f,d,pol in values:
            for i,j in product(range(2),repeat=2):
                ref[tuple(map(tuple,f)),tuple(map(tuple,d)),i,j]+=s.sympify(pol[i][j])
        assert all(s.expand(joined[k]-ref[k])==0 for k in joined.keys()|ref.keys()),name
    with gzip.GzipFile(str(HERE/"data/mixed_spin_wick.jsonl.gz"),"wb",mtime=0) as out:
        for row in records:
            out.write((json.dumps(row,separators=(",",":"))+"\n").encode())
    print(len(records),"oriented spin and angular sums checked,",sum(len(r["wick"]) for r in records),"allowed Wick attachments,",
          sum(bool(w["amplitudes"]) for r in records for w in r["wick"]),"with nonzero projected colour terms")

if __name__=="__main__":
    main()
