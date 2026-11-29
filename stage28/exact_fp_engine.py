#!/usr/bin/env python3
"""Exact original-field Feynman-parameter one-loop BMHV engine.

No external momentum, polarization, colour or equation-of-motion reduction
is used.  Primitive coefficients lie in QQ(i), represented by the checked
integer Tensor backend of Stage 26.  The Wick/hat/colour enumeration is the
existing engine; every physical vertex is rebuilt from the exact original
Clifford matrices.  A graph with n denominators and angular rank 2t has pole
    (-1)**k Delta(x)**k / (2**t k!),  k=t+2-n >= 0,
times its pairing numerator.  In particular the shifted-denominator terms
discarded by the old holomorphic-momentum specialization are retained.
"""
import ast
import hashlib
import inspect
import itertools
import math
import sys
import textwrap
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage26"))
sys.path.insert(0, str(ROOT / "stage25"))
import bmhv as B
import fp as OLD_FP
from original_fp_wick import evaluate as ORIGINAL_WICK_EVALUATE
import dr_g3_engine as EX
import dr_g3_f_vertices as FV
from dr_g3_tensors import Tensor

QQ_I = EX.QQ_I
CV = EX.CV
array = EX.array
zero = EX.zero
EXACT_HALF = EX.EXACT_HALF
EXACT_I = EX.EXACT_I
GEN_E_ONE = array([1, 0, 0, 0, 0])


class ExactFPEngine(EX.ExactEngine):
    def __init__(self, n_ext, nx=4):
        B.Engine.__init__(self, n_ext, 10**6)
        self.NX = nx
        self.zero_e = (0,) * (4*n_ext + nx)
        self.lines = []
        self.nl = 0
        self.angular_ranks = set()
        self.delta_powers = set()
        self.raw_barred_degrees_in_evanescent_branches = set()
        self._delta_powers = {}

    def set_lines(self, lines):
        assert len(lines) <= self.NX
        self.lines = lines
        self.nl = len(lines)
        delta = {}
        def add(ee, value):
            key = tuple(ee)
            delta[key] = delta.get(key, 0) + value
        for i, (ski, ci) in enumerate(lines):
            for j, a in enumerate(ci):
                for k, b in enumerate(ci):
                    if not a*b:
                        continue
                    for mu in range(4):
                        ee = list(self.zero_e)
                        ee[4*j+mu] += 1
                        ee[4*k+mu] += 1
                        ee[4*self.NE+i] += 1
                        add(ee, a*b)
        for i, (ski, ci) in enumerate(lines):
            for h, (skh, ch) in enumerate(lines):
                for j, a in enumerate(ci):
                    for k, b in enumerate(ch):
                        if not a*b:
                            continue
                        for mu in range(4):
                            ee = list(self.zero_e)
                            ee[4*j+mu] += 1
                            ee[4*k+mu] += 1
                            ee[4*self.NE+i] += 1
                            ee[4*self.NE+h] += 1
                            add(ee, -ski*skh*a*b)
        self._delta_powers = {0:{self.zero_e:1},
                              1:{e:c for e,c in delta.items() if c}}

    def delta_power(self, degree):
        if degree not in self._delta_powers:
            prev = self.delta_power(degree-1)
            out = {}
            for a, ca in prev.items():
                for b, cb in self._delta_powers[1].items():
                    e = tuple(x+y for x,y in zip(a,b))
                    out[e] = out.get(e, 0) + ca*cb
            self._delta_powers[degree] = {e:c for e,c in out.items() if c}
        return self._delta_powers[degree]

    def momvec(self, mom, axis):
        sk, cs = mom
        out = {}
        def put(ke, ee, mu, value):
            key = (0, tuple(ke), tuple(ee))
            if key not in out:
                out[key] = zero((4,))
            out[key][mu] = out[key][mu] + QQ_I(value)
        for mu in range(4):
            if sk:
                ke = list(self.zero_k)
                ke[mu] += 1
                put(ke, self.zero_e, mu, sk)
            for j,c in enumerate(cs):
                if c:
                    ee = list(self.zero_e)
                    ee[4*j+mu] += 1
                    put(self.zero_k, ee, mu, c)
            if sk:
                for i,(ski,ci) in enumerate(self.lines):
                    for j,c in enumerate(ci):
                        if c:
                            ee = list(self.zero_e)
                            ee[4*j+mu] += 1
                            ee[4*self.NE+i] += 1
                            put(self.zero_k, ee, mu, -sk*ski*c)
        return B.PT([axis], {k:v for k,v in out.items() if not v.is_zero})

    def inv_sq(self, mom):
        return self.scalar(1)

    def uv(self, polynomial, hat_count):
        out = {}
        for (_,ke,ee), value in polynomial.t.items():
            degree = sum(ke) + hat_count
            if degree % 2 or any(power % 2 for power in ke):
                continue
            t = degree//2
            k = t+2-self.nl
            if k < 0:
                continue
            self.angular_ranks.add(t)
            self.delta_powers.add(k)
            pairing = math.prod(B.dfact(power-1) for power in ke)
            factor = sp.Rational((-1)**k * pairing, 2**t * math.factorial(k))
            for de,dc in self.delta_power(k).items():
                key = tuple(a+b for a,b in zip(ee,de))
                term = value * (factor*dc)
                out[key] = out[key] + term if key in out else term
        return {key:v for key,v in out.items() if not v.is_zero}


class ExactFPRing(OLD_FP.FPRing):
    propagator = EX.ExactRing.propagator

    def record_raw_degree(self, degree, hat_polynomial):
        if any(power>0 and coefficient for power,coefficient in hat_polynomial.items()):
            self.E.raw_barred_degrees_in_evanescent_branches.add(degree)
            assert degree <= self.ldeg, ("insufficient null-direction expansion",degree,self.ldeg)

    def lfactor(self, term, momenta):
        engine = self.E
        linear = {}
        for si in range(len(term.slots)):
            sk = momenta[(0,si)][0]
            if not sk or term.letter[si] is None:
                continue
            for dotted in range(2):
                linear[2*si+dotted] = {}
                for mu in range(4):
                    power = [0]*4
                    power[mu] = 1
                    c = sp.I * sk * CV.SIG[mu][0,dotted]
                    if c:
                        linear[2*si+dotted][tuple(power)] = c
        output = {}
        def put(power, monomial, coefficient):
            key = (0,power,engine.zero_e)
            if key not in output:
                output[key] = zero((len(self.mons),))
            output[key][monomial] = output[key][monomial] + QQ_I.from_sympy(coefficient)
        for mi,mon in enumerate(self.mons):
            if not mon:
                put(engine.zero_k,mi,sp.Integer(1))
                continue
            factors = [linear.get(var,{}) for var in mon]
            multiplicities = {v:mon.count(v) for v in set(mon)}
            denominator = math.prod(math.factorial(n) for n in multiplicities.values())
            for choice in itertools.product(*[list(f.items()) for f in factors]):
                ke = tuple(sum(e[mu] for e,c in choice) for mu in range(4))
                coefficient = sp.prod(c for e,c in choice)/denominator
                put(ke,mi,coefficient)
        return B.PT(["genL"],{key:v for key,v in output.items() if not v.is_zero})


def exact_evaluate():
    source = textwrap.dedent(inspect.getsource(ORIGINAL_WICK_EVALUATE))
    tree = ast.parse(source)
    floating = [n.value for n in ast.walk(tree)
                if isinstance(n,ast.Constant) and isinstance(n.value,float)]
    assert floating == [0.5], floating
    replacements = {"half":0,"basis":0,"degree_before":0,"degree_after":0}
    class Lift(ast.NodeTransformer):
        def visit_Constant(self,node):
            if isinstance(node.value,float):
                assert node.value == 0.5
                replacements["half"] += 1
                return ast.copy_location(ast.Name(id="EXACT_HALF",ctx=ast.Load()),node)
            return node
        def visit_Subscript(self,node):
            if ast.unparse(node) == "np.eye(5, dtype=complex)[0]":
                replacements["basis"] += 1
                return ast.copy_location(ast.Name(id="GEN_E_ONE",ctx=ast.Load()),node)
            return self.generic_visit(node)
        def visit_Assign(self,node):
            if ast.unparse(node.value)=="E.mul(Rb, lfac)":
                replacements["degree_before"]+=1
                statement=ast.parse("raw_barred_degree = max((sum(key[1]) for key in Rb.t), default=-1)").body[0]
                return [statement,self.generic_visit(node)]
            if len(node.targets)==1 and ast.unparse(node.targets[0])=="(r, hv)":
                replacements["degree_after"]+=1
                statement=ast.parse("self.record_raw_degree(raw_barred_degree, hv)").body[0]
                return [self.generic_visit(node),statement]
            return self.generic_visit(node)
    tree = ast.fix_missing_locations(Lift().visit(tree))
    assert replacements == {"half":1,"basis":1,"degree_before":1,"degree_after":1},replacements
    ns = dict(OLD_FP.__dict__)
    ns.update(EXACT_HALF=EXACT_HALF,GEN_E_ONE=GEN_E_ONE)
    exec(compile(tree,str(Path(__file__))+":exact_original_wick","exec"),ns)
    return ns["evaluate"],hashlib.sha256(source.encode()).hexdigest()


ExactFPRing.evaluate, ORIGINAL_FP_EVALUATOR_SHA256 = exact_evaluate()


def decorated_term(base, letter, weight=None, tensor=None, genE=False,
                   slots=None, mom_slots=None, hat_mom=None, bilinears=None,
                   colour=None, name=None, order=None):
    result = B.Term.__new__(B.Term)
    for attr in ("slots","mom_slots","hat_mom","bilinears","colour","name","order"):
        value = locals()[attr]
        setattr(result,attr,getattr(base,attr) if value is None else value)
    result.tensor = base.tensor if tensor is None else Tensor.from_values(tensor)
    result.letter = list(letter)
    result.weight = list(weight or ["1"]*len(result.slots))
    result.genE = genE
    assert result.tensor.ndim == sum(s.axis() for s in result.slots)+len(result.mom_slots)+int(genE)
    return result


def duhamel(term, colour, letter):
    tensor = zero((4,)+term.tensor.shape+(5,))
    gi = (1,2) if letter == "X" else (3,4)
    for mu in range(4):
        for dotted in range(2):
            for ix in np.ndindex(term.tensor.shape):
                tensor[(mu,)+ix+(gi[dotted],)] = term.tensor[ix]*QQ_I.from_sympy(CV.SIG[mu][0,dotted])
    colours=[]
    for c in term.colour:
        assert c[0]=="d"
        a,b=c[1:]
        colours.append(("d",a,"_k") if b==colour else ("d","_k",b) if a==colour else c)
    slots=[B.Slot("V","v")]+list(term.slots)
    return decorated_term(term,[letter]*len(slots),weight=["s"]+["1"]*len(term.slots),
        tensor=tensor,genE=True,slots=slots,mom_slots=[j+1 for j in term.mom_slots],
        hat_mom=[(j+1,w) for j,w in term.hat_mom],
        bilinears=[(a if a=="c" else a+1,b if b=="c" else b+1,w) for a,b,w in term.bilinears],
        colour=[(colour,"v","_k")]+colours,name="D["+term.name+"]",order=term.order+1)


def letter_pieces(kind,colour,letter,evanescent=False):
    if kind=="f":
        base=FV.E_f(colour) if evanescent else FV.f_part(colour)
    elif kind.startswith("lb"):
        if evanescent:return []
        base=FV.spinor_component(2+int(kind[2]),colour)
    elif kind=="c":
        if evanescent:return []
        base=[EX.term([B.Slot("c","x")],1,colour=[("d","x",colour)],name="c")]
    else:raise ValueError(kind)
    output=[decorated_term(t,[letter]*len(t.slots)) for t in base]
    linear=[t for t in base if t.order==0]
    assert len(linear)==1
    output.append(duhamel(linear[0],colour,letter))
    return output


def product(left,right,sign=1):
    output=[]
    for a,b in itertools.product(left,right):
        if a.genE and b.genE:
            # At g^2 the two-output one-loop graph is then a scaleless
            # source tadpole (or its zero-momentum mixing subdivision).
            continue
        na,nb=sum(s.axis() for s in a.slots),sum(s.axis() for s in b.slots)
        ma,mb=len(a.mom_slots),len(b.mom_slots)
        ga,gb=int(a.genE),int(b.genE)
        start=na+ma+ga
        perm=list(range(na))+list(range(start,start+nb))+list(range(na,na+ma))+list(range(start+nb,start+nb+mb))
        perm+=([na+ma] if ga else [])+([start+nb+mb] if gb else [])
        tensor=np.transpose(np.multiply.outer(a.tensor,b.tensor),perm)*sign
        count=len(a.slots)
        slots=[]
        for prefix,t in (("1",a),("2",b)):
            slots += [B.Slot(s.f,prefix+s.col,s.hat,None if s.label is None else prefix+s.label) for s in t.slots]
        def rc(c,prefix,names):
            vals=(("d",)+tuple(prefix+x if x in names else x for x in c[1:])) if c[0]=="d" else tuple(prefix+x if x in names else x for x in c)
            return tuple("_"+prefix+x[1:] if isinstance(x,str) and x.startswith("_") else x for x in vals)
        colour=[rc(c,"1",{s.col for s in a.slots}) for c in a.colour]
        colour += [rc(c,"2",{s.col for s in b.slots}) for c in b.colour]
        output.append(decorated_term(a,a.letter+b.letter,weight=a.weight+b.weight,tensor=tensor,
            genE=bool(ga or gb),slots=slots,mom_slots=list(a.mom_slots)+[count+j for j in b.mom_slots],
            hat_mom=[(j,"1"+w) for j,w in a.hat_mom]+[(count+j,"2"+w) for j,w in b.hat_mom],
            bilinears=[(x,y,["1"+w for w in ws]) for x,y,ws in a.bilinears]+[
                (x if x=="c" else count+x,y if y=="c" else count+y,["2"+w for w in ws]) for x,y,ws in b.bilinears],
            colour=colour,name=a.name+"*"+b.name,order=a.order+b.order))
    return output


def family(left,right):
    parity={"f":0,"lb0":1,"lb1":1,"c":1}
    ox,oy=letter_pieces(left,"A","X"),letter_pieces(right,"B","Y")
    ex,ey=letter_pieces(left,"A","X",True),letter_pieces(right,"B","Y",True)
    return {"E":B.Vertex("E",product(ex,oy)+product(ox,ey,(-1)**parity[left]),0),
            "O":B.Vertex("O",product(ox,oy),0),"odd":bool((parity[left]+parity[right])%2)}


def ghost_gluon():
    return B.Vertex("gh",[
        EX.term([B.Slot("cb","x"),B.Slot("V","y"),B.Slot("c","z")],
                (-sp.I*sp.eye(4)).tolist(),mom_slots=[0],colour=[("x","y","z")],name="gh_bar"),
        EX.term([B.Slot("cb","x"),B.Slot("V","y",True,"m"),B.Slot("c","z")],
                -sp.I,hat_mom=[(0,"m")],colour=[("x","y","z")],name="gh_hat")],1)


def mixing():
    bar=sp.MutableDenseNDimArray.zeros(4,4)
    for j,mu in itertools.product(range(4),repeat=2):
        bar[j,mu]=(CV.XI4.T*CV.C4*CV.GAMMA[mu])[j]
    return B.Vertex("mix",[
        EX.term([B.Slot("cb","x"),B.Slot("L","y")],bar.tolist(),mom_slots=[0],
                bilinears=[("c",1,[])],colour=[("d","x","y")],name="mix_bar"),
        EX.term([B.Slot("cb","x"),B.Slot("L","y")],list(CV.XI4.T*CV.C4*CV.G5),
                hat_mom=[(0,"m")],bilinears=[("c",1,["m"])],colour=[("d","x","y")],name="mix_hat")],0)


def sequences(with_delta=False,xi2=False):
    gg,delta=EX.exact_vertices()
    ordinary=(gg,FV.three_gluon(),ghost_gluon())
    output=[]
    for length in range(3):
        for seq in itertools.product(ordinary,repeat=length):
            if length+int(with_delta)>2:continue
            inserted=[list(seq)]
            if with_delta:
                inserted=[list(seq[:p])+[delta]+list(seq[p:]) for p in range(length+1)]
            if xi2:
                inserted=[s[:p]+[mixing()]+s[p:] for s in inserted for p in range(len(s)+1)]
            output+=inserted
    return output


def expression(value):
    return QQ_I.to_sympy(value) if isinstance(value,QQ_I.dtype) else sp.sympify(value)


def serial_tensor(tensor):
    # Complete array: every unlisted coordinate is exactly zero, not discarded.
    return {"shape":list(tensor.shape),"unlisted_entries":"0",
            "entries":[[list(ix),str(expression(tensor[ix]))] for ix in np.ndindex(tensor.shape) if tensor[ix]]}

