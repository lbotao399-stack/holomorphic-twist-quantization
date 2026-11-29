#!/usr/bin/env python3
"""Exact original-field two-loop BMHV contractions and forest preparation.

Primitive tensors use the checked Gaussian-rational Tensor backend.  The
external data are complete rational four-vectors and every original
Majorana/vector index is retained.  Scalar denominator Taylor expansions
include the hatted outer momentum.  Each such scalar monomial is attached
to the same global metric/Clifford graph as the original numerator before
internal and outer dimension cycles are classified.

The inherited topology, Wick signs, colour algebra and Schwinger formulas
are unchanged.  This module never calls the incoming floating evaluator.
It implements the declared source-forest prescription; completing a full
restored Q_2 also requires its finite action/source normalization terms.
"""
from __future__ import annotations

import ast
import hashlib
import inspect
import itertools
import math
import sys
import textwrap
from collections import defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage28"))
import exact_fp_engine as EXACT
from two_loop_exact_denominator import denominator, fraction
from dr_g3_tensors import bound
sys.path.insert(0, str(ROOT / "stage26" / "twoloop"))
import eng2 as OLD
import series as SE

B = EXACT.B
PT = B.PT
Tensor = EXACT.Tensor
QQ_I = EXACT.QQ_I
array, zero = EXACT.array, EXACT.zero
SOURCE_HASH = hashlib.sha256(Path(OLD.__file__).read_bytes()).hexdigest()
assert SOURCE_HASH == "ddab97315cf03c3fa00ce168fd5914259232bbee1c5c7c6fc3b94f54d885c55a"


def normalized(value):
    """Reduce a checked Tensor's common integer denominator exactly."""
    if value.is_zero:
        return value
    divisor = value.denominator
    for part in (value.real, value.imaginary):
        for number in part.flat:
            divisor = math.gcd(divisor, abs(int(number)))
            if divisor == 1:
                return value
    if divisor > 1:
        return Tensor(value.real // divisor, value.imaginary // divisor,
                      value.denominator // divisor)
    return value


def put_tensor(output, key, value):
    if value.is_zero:
        return
    if key in output:
        value = output[key] + value
    if value.is_zero:
        output.pop(key, None)
    else:
        output[key] = normalized(value)


class ExactE2:
    """Polynomial tensors with the denominator helper's four-part key."""
    def __init__(self, external_momenta, external_degree=4):
        self.P0 = tuple(tuple(fraction(x) for x in p) for p in external_momenta)
        assert all(len(p) == 4 for p in self.P0)
        self.NE, self.EMAX = len(self.P0), external_degree
        self.zero_k, self.zero_e = (0,)*8, (0,)*self.NE
        self.number_lines = 0

    def set_lines(self, number):
        self.number_lines = number
        self.zero_h = (0,)*(2*number)

    def key0(self):
        return ((0, 0, 0), self.zero_k, self.zero_e, self.zero_h)

    def scalar(self, coefficient=1):
        return PT([], {self.key0(): array(coefficient)})

    def const(self, axes, values):
        value = array(values)
        return PT(axes, {} if value.is_zero else {self.key0(): value})

    def momvec(self, momentum, axis):
        c1, c2, coefficients = momentum
        output = {}
        def add(key, mu, coefficient):
            if not coefficient:
                return
            value = output.get(key)
            if value is None:
                value = zero((4,))
                output[key] = value
            value[mu] = value[mu] + QQ_I(coefficient)
        for mu in range(4):
            for offset, coefficient in ((0, c1), (4, c2)):
                if coefficient:
                    powers = [0]*8
                    powers[offset+mu] = 1
                    add(((0, 0, 0), tuple(powers), self.zero_e, self.zero_h),
                        mu, coefficient)
            for j, coefficient in enumerate(coefficients):
                value = coefficient*self.P0[j][mu]
                if value:
                    degrees = [0]*self.NE
                    degrees[j] = 1
                    add(((0, 0, 0), self.zero_k, tuple(degrees), self.zero_h),
                        mu, value)
        return PT([axis], {key:value for key,value in output.items() if not value.is_zero})

    def mul(self, left, right, contract=()):
        ia = [left.axes.index(a) for a,b in contract]
        ib = [right.axes.index(b) for a,b in contract]
        axes = [a for i,a in enumerate(left.axes) if i not in ia] + [
            b for i,b in enumerate(right.axes) if i not in ib]
        output = {}
        for key1, value1 in left.t.items():
            for key2, value2 in right.t.items():
                if sum(key1[2])+sum(key2[2]) > self.EMAX:
                    continue
                value = value1.contract(value2, ia, ib)
                if value.is_zero:
                    continue
                key = tuple(tuple(a+b for a,b in zip(x,y)) for x,y in zip(key1,key2))
                put_tensor(output, key, value)
        return PT(axes, output)

    @staticmethod
    def transpose_to(polynomial, axes):
        permutation = [polynomial.axes.index(a) for a in axes]
        return PT(axes, {key:np.transpose(value, permutation)
                         for key,value in polynomial.t.items()})


def _exact_numerator():
    """Reuse the original Wick/slot attachment, with asserted local edits.

    Only its float conversion and optional two-component output branch
    are removed.  Tensor contractions themselves dispatch to ExactE2.
    """
    tree = ast.parse(textwrap.dedent(inspect.getsource(OLD.TwoLoop.numerator)))
    function = tree.body[0]
    converted = removed_list = removed_loop = removed_if = 0
    body = []
    for node in function.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)):
            if node.targets[0].id == "mv":
                assert isinstance(node.value, ast.Lambda)
                node.value = ast.Lambda(args=node.value.args, body=ast.Name(id="m", ctx=ast.Load()))
                converted += 1
            elif node.targets[0].id == "proj":
                removed_list += 1
                continue
        if (isinstance(node, ast.For) and isinstance(node.target, ast.Name)
                and node.target.id == "x" and isinstance(node.iter, ast.Name)
                and node.iter.id == "ext_order"):
            removed_loop += 1
            continue
        if isinstance(node, ast.For) and isinstance(node.target, ast.Tuple):
            inside = []
            for child in node.body:
                if (isinstance(child, ast.If) and isinstance(child.test, ast.Attribute)
                        and child.test.attr == "project"):
                    removed_if += 1
                    continue
                inside.append(child)
            node.body = inside
        body.append(node)
    assert (converted,removed_list,removed_loop,removed_if) == (1,1,1,1)
    function.body = body
    tree = ast.fix_missing_locations(tree)
    assert not any(isinstance(node, ast.Constant) and isinstance(node.value,float)
                   for node in ast.walk(tree))
    namespace = dict(OLD.__dict__)
    exec(compile(tree, "<exact-original-two-loop-numerator>", "exec"), namespace)
    return namespace["numerator"]


class ExactTwoLoop(OLD.TwoLoop):
    numerator = _exact_numerator()

    def __init__(self, external_momenta, external_degree=4, maximum_order=4):
        self.E = ExactE2(external_momenta, external_degree)
        self.NE = self.E.NE
        self.maximum_order = maximum_order
        self.ring = B.Ring(EXACT.EX.Model, None)
        self.dcache, self.cache1, self.cache2 = {}, {}, {}
        self.statistics = defaultdict(int)

    def prop_num(self, left, right, momentum, axis_left, axis_right, unused):
        if left.f == "V":
            if left.hat:
                return [(self.E.scalar(1), None)]
            return [(self.E.const([axis_left,axis_right], sp.eye(4).tolist()), None)]
        if left.f == "L":
            vector = self.E.momvec(momentum, "_mu")
            tensor = self.E.const(["_mu",axis_left,axis_right],
                                  EXACT.EX.Model.GCI*(-EXACT.EX.EXACT_I))
            output = [(self.E.mul(vector,tensor,[("_mu","_mu")]), None)]
            if momentum[0] or momentum[1]:
                tensor = self.E.const([axis_left,axis_right],
                                      EXACT.EX.Model.G5CI*(-EXACT.EX.EXACT_I))
                output.append((tensor,[(momentum[0],momentum[1])]))
            return output
        if (left.f,right.f) == ("c","cb"):
            return [(self.E.scalar(1),None)]
        if (left.f,right.f) == ("cb","c"):
            return [(self.E.scalar(-1),None)]
        raise ValueError((left.f,right.f))


def substitute(polynomial, name):
    if name in ("G","L1","ct_a"):
        return polynomial
    output = {}
    for (densities,powers,external,hats),value in polynomial.t.items():
        assert not any(hats), "numerator substitution precedes denominator attachment"
        first,second = powers[:4],powers[4:]
        terms = [((0,)*8,1)]
        for mu in range(4):
            new = []
            for loop,coefficient in terms:
                if name == "ct_c":
                    updated = list(loop)
                    updated[mu] += second[mu]
                    updated[4+mu] += first[mu]
                    new.append((tuple(updated),coefficient))
                    continue
                degree = first[mu] if name == "ct_ab" else second[mu]
                assert name in ("ct_ab","ct_bc")
                for i in range(degree+1):
                    updated = list(loop)
                    updated[mu] += i
                    updated[4+mu] += first[mu]+second[mu]-i
                    new.append((tuple(updated),coefficient*math.comb(degree,i)))
            terms = new
        for loop,coefficient in terms:
            put_tensor(output,(densities,loop,external,hats),value*coefficient)
    return PT(polynomial.axes,output)


def multiply_denominator_reference(polynomial, scalar, keep):
    output = {}
    for key1,value in polynomial.t.items():
        for key2,coefficient in scalar.items():
            key = tuple(tuple(a+b for a,b in zip(x,y)) for x,y in zip(key1,key2))
            if keep(key):
                put_tensor(output,key,value*coefficient)
    return PT(polynomial.axes,output)


def _sum_integer_rows(keys, real, imaginary):
    """Exact lexicographic key aggregation with a proved reduction bound."""
    if len(keys) == 0:
        return keys,real,imaginary
    order = np.lexsort(keys.T[::-1])
    keys,real,imaginary = keys[order],real[order],imaginary[order]
    starts = np.flatnonzero(np.r_[True,np.any(keys[1:] != keys[:-1],axis=1)])
    counts = np.diff(np.r_[starts,len(keys)])
    maximum = max(int(np.max(np.abs(real),initial=0)),
                  int(np.max(np.abs(imaginary),initial=0)))
    bound(maximum*int(np.max(counts,initial=0)))
    real = np.add.reduceat(real,starts,axis=0)
    imaginary = np.add.reduceat(imaginary,starts,axis=0)
    nonzero = (np.any(real.reshape(len(starts),-1) != 0,axis=1)
               |np.any(imaginary.reshape(len(starts),-1) != 0,axis=1))
    return keys[starts][nonzero],real[nonzero],imaginary[nonzero]


def multiply_denominator(polynomial, scalar, keep, keep_rows=None):
    """Range-checked integer batching; no coefficient threshold occurs.

    This computes precisely the reference dictionary product.  Common
    denominators are exact Python integers; every machine multiplication
    and reduction is preceded by the checked backend's range bound.
    """
    if not polynomial.t or not scalar:
        return PT(polynomial.axes,{})
    if keep_rows is None:
        return multiply_denominator_reference(polynomial,scalar,keep)
    keys_a = list(polynomial.t)
    keys_b = list(scalar)
    lengths = [len(part) for part in keys_a[0]]
    ends = np.cumsum([0]+lengths)
    rows_a = np.array([sum((list(part) for part in key),[]) for key in keys_a],dtype=np.int64)
    rows_b = np.array([sum((list(part) for part in key),[]) for key in keys_b],dtype=np.int64)
    bound(int(np.max(rows_a,initial=0))+int(np.max(rows_b,initial=0)))
    values = [polynomial.t[key] for key in keys_a]
    coefficients = [scalar[key] for key in keys_b]
    denominator_a = math.lcm(*(value.denominator for value in values))
    denominator_b = math.lcm(*(value.denominator for value in coefficients))
    scales_a = [denominator_a//value.denominator for value in values]
    maximum_a = max(value._maximum*scale for value,scale in zip(values,scales_a))
    bound(maximum_a)
    real_a = np.stack([value.real*scale for value,scale in zip(values,scales_a)])
    imaginary_a = np.stack([value.imaginary*scale for value,scale in zip(values,scales_a)])
    integers_b = [value.numerator*(denominator_b//value.denominator) for value in coefficients]
    maximum_b = max(map(abs,integers_b),default=0)
    bound(maximum_b)
    bound(maximum_a*maximum_b)
    integers_b = np.array(integers_b,dtype=np.int64)
    shape = values[0].shape
    chunk = max(1,60000//len(rows_b))
    collected = []
    for start in range(0,len(rows_a),chunk):
        block = rows_a[start:start+chunk]
        keys = (block[:,None,:]+rows_b[None,:,:]).reshape(-1,rows_a.shape[1])
        mask = keep_rows(keys)
        positions = np.flatnonzero(mask)
        if not len(positions):
            continue
        index_a = start+positions//len(rows_b)
        index_b = positions%len(rows_b)
        scales = integers_b[index_b].reshape((-1,)+(1,)*len(shape))
        real = real_a[index_a]*scales
        imaginary = imaginary_a[index_a]*scales
        collected.append(_sum_integer_rows(keys[mask],real,imaginary))
    if not collected:
        return PT(polynomial.axes,{})
    keys,real,imaginary = _sum_integer_rows(*[
        np.concatenate([part[i] for part in collected],axis=0) for i in range(3)])
    result = {}
    for row,re,im in zip(keys,real,imaginary):
        key = tuple(tuple(int(x) for x in row[ends[i]:ends[i+1]]) for i in range(4))
        result[key] = normalized(Tensor(re,im,denominator_a*denominator_b))
    return PT(polynomial.axes,result)


def attach_denominator_hats(structure, powers, substitution):
    """Use complete momentum vectors and preserve original line ownership.

    Each cross factor supplies two nodes with vectors (1,0),(0,1), and
    each square factor supplies (0,1),(0,1).  The metric edge between them
    records the dot product.  Pairing the outer nodes is always flagged
    outer, even when their owner is an inner denominator line.
    """
    result = dict(structure)
    result["K"] = [(node,substitution(*vector),owner)
                    for node,vector,owner in structure["K"]]
    result["owner"] = dict(structure["owner"])
    result["label_edges"] = list(structure["label_edges"])
    for line in range(len(powers)//2):
        for kind in (0,1):
            for occurrence in range(powers[2*line+kind]):
                nodes = [("denominator",line,kind,occurrence,side) for side in (0,1)]
                vectors = ((1,0),(0,1)) if kind == 0 else ((0,1),(0,1))
                for node,vector in zip(nodes,vectors):
                    result["K"].append((node,vector,("l",line)))
                    result["owner"][node] = ("l",line)
                result["label_edges"].append(tuple(nodes))
    return result


def add_series(accumulator, tensor, series, factor):
    """Final sums use unbounded QQ(i); all primitive contractions are checked."""
    if not factor or tensor.is_zero:
        return
    assert series.top >= 0, ("finite Laurent order unavailable",series.top)
    values = tensor.objects()
    for degree,polynomial in series.c.items():
        if degree > 0:
            continue
        for monomial,coefficient in polynomial.items():
            exact = QQ_I(coefficient*factor)
            if not exact:
                continue
            key = (degree,monomial)
            value = values*exact
            accumulator[key] = accumulator[key]+value if key in accumulator else value


def evaluate(engine, terms, lines, assign, externals, weight, results):
    """Prepare one labelled Wick contraction, keeping every tensor entry."""
    weight = fraction(weight)
    engine.E.set_lines(len(lines))
    raw,loops = OLD.route(terms,lines,assign,engine.NE)
    momenta,classes,kind = OLD.theta_basis(lines,raw,engine.NE,loops)
    numerator = engine.numerator(terms,lines,assign,momenta,externals)
    engine.statistics["contractions"] += 1
    if numerator is None:
        return
    sign,colour,line_pairs,branches = numerator
    engine.statistics["numerator_branches"] += len(branches)
    zeros = (Fr(0),)*engine.NE
    for name,substitution,inner in OLD.scheme_maps(kind):
        if inner is None:
            inner_lines = inner_vertices = None
            special = False
        else:
            inner_lines = {i for i in range(len(lines)) if classes[i] in inner}
            inner_vertices = {vertex for i in inner_lines
                              for vertex in (line_pairs[i][0][0],line_pairs[i][1][0])}
            # The exact original vertices use Delta_bar/Delta_hat;
            # the incoming numeric model called them D0_*.  Preserve the
            # insertion's finite internal-dimension subtraction under
            # that purely descriptive name change.
            special = (0 in inner_vertices or any(
                terms[vertex].name in ("Delta_bar","Delta_hat")
                or terms[vertex].name.startswith("D0") for vertex in inner_vertices))
        denominator_list = []
        for line,(left,right) in enumerate(line_pairs):
            first,second,physical = momenta[left]
            s1,s2 = substitution(first,second)
            if inner is None:
                role = "massless" if classes[line] == 1 else ("a" if classes[line] == 0 else "c")
            elif classes[line] in inner:
                role = "massless" if classes[line] == 1 else "in"
            else:
                role = "out"
            key = (len(lines),line,role,s1,s2,physical)
            scalar = engine.dcache.get(key)
            if scalar is None:
                if role == "massless":
                    if inner is not None:
                        assert s2 == 0 and not any(physical)
                    base,shift,slot,massive = None,(0,0,zeros),1,False
                elif role == "a":
                    base,shift,slot,massive = (s1,0),(0,0,physical),0,True
                elif role == "c":
                    base,shift,slot,massive = (0,s2),(0,0,physical),2,True
                elif role == "in":
                    base,shift,slot,massive = (s1,0),(0,s2,physical),0,True
                else:
                    assert s1 == 0
                    base,shift,slot,massive = (0,s2),(0,0,physical),2,True
                scalar = denominator(base,shift,slot,massive,engine.E.P0,
                    maximum_order=engine.maximum_order,external_degree_limit=engine.E.EMAX,
                    line_index=line,number_lines=len(lines))
                engine.dcache[key] = scalar
            denominator_list.append((role in ("in","massless") and inner is not None,scalar))
        denominator_list.sort(key=lambda entry:not entry[0])
        count_inner = sum(flag for flag,scalar in denominator_list)
        group = "L1" if name == "L1" else ("G" if name == "G" else "CT")
        for polynomial,structure in branches:
            current = substitute(polynomial,name)
            if not current.t:
                continue
            maximum_inner_numerator_hats = (sum(bool(substitution(*vector)[0])
                for node,vector,owner in structure["K"]) if inner is not None else 0)
            remaining = count_inner
            for is_inner,scalar in denominator_list:
                if is_inner:
                    remaining -= 1
                def keep(key,remaining=remaining):
                    densities,powers,external,hats = key
                    if sum(external) > engine.E.EMAX:
                        return False
                    if inner is None:
                        return True
                    # Each added cross factor contains exactly one inner
                    # momentum; outer-square factors contain none.
                    maximum_inner_denominator_hats = sum(hats[::2])
                    uv_degree = (sum(powers[:4])+maximum_inner_numerator_hats
                                 +maximum_inner_denominator_hats+4
                                 -2*(densities[0]+densities[1]+remaining))
                    return uv_degree >= 0
                def keep_rows(rows,remaining=remaining):
                    external_end = 11+engine.NE
                    mask = rows[:,11:external_end].sum(axis=1) <= engine.E.EMAX
                    if inner is not None:
                        uv_degree = (rows[:,3:7].sum(axis=1)+maximum_inner_numerator_hats
                                     +rows[:,external_end::2].sum(axis=1)+4
                                     -2*(rows[:,:2].sum(axis=1)+remaining))
                        mask &= uv_degree >= 0
                    return mask
                current = multiply_denominator(current,scalar,keep,keep_rows)
                engine.statistics["maximum_polynomial_terms"] = max(
                    engine.statistics["maximum_polynomial_terms"],len(current.t))
                if not current.t:
                    break
            if not current.t:
                continue
            pairing_cache = {}
            accumulator = results.setdefault(group,{}).setdefault(colour,{})
            for (densities,powers,external,hats),tensor in current.t.items():
                if sum(external) != engine.E.EMAX:
                    continue
                if hats not in pairing_cache:
                    attached = attach_denominator_hats(structure,hats,substitution)
                    pairing_cache[hats] = engine.hat_pairs(attached,
                        "G" if name == "G" else ("L1" if name == "L1" else "ct"),
                        lambda first,second:(first,second),inner_lines,inner_vertices)
                    if any(hats):
                        engine.statistics["denominator_hat_monomials"] += 1
                hat_pairings = pairing_cache[hats]
                if not hat_pairings:
                    continue
                tensor = tensor*(weight*sign)
                slot = accumulator.setdefault(external,{})
                if name == "G":
                    for barred,count in engine.bar_pairs2(powers).items():
                        for hatted,dimension in hat_pairings.items():
                            first,cross,second = (barred[i]+hatted[i] for i in range(3))
                            mass_power,series = engine.int2(first+cross+second,densities,
                                                            first,cross,second)
                            if series is None:
                                continue
                            if mass_power != 0:
                                engine.statistics["nonzero_mass_power"] += 1
                                continue
                            for (internal,outer),coefficient in dimension.items():
                                add_series(slot,tensor,OLD.eps_pow(internal+outer,series),
                                           count*coefficient)
                elif name == "L1":
                    if any(powers[4:]) or any(power%2 for power in powers[:4]):
                        continue
                    barred = sum(powers[:4])//2
                    count = math.prod(OLD.dfact(power-1) for power in powers[:4])
                    for hatted,dimension in hat_pairings.items():
                        integral = engine.int1(barred+hatted[0],densities[0],0)
                        if integral is None or integral[0] != 0:
                            continue
                        for (internal,outer),coefficient in dimension.items():
                            add_series(slot,tensor,OLD.eps_pow(internal+outer,integral[1]),
                                       count*coefficient)
                else:
                    for (barred_inner,barred_outer),count in engine.bar_pairs_sep(powers).items():
                        for hatted,dimension in hat_pairings.items():
                            rank_inner,rank_outer = barred_inner+hatted[0],barred_outer+hatted[1]
                            if densities[0]+densities[1]-2-rank_inner > 0:
                                continue
                            first = engine.int1(rank_inner,densities[0],densities[1])
                            second = engine.int1(rank_outer,densities[2],0)
                            if first is None or second is None or first[0]+second[0] != 0:
                                continue
                            for (internal,outer),coefficient in dimension.items():
                                inner_series = OLD.eps_pow(internal,first[1])
                                selected = {degree:value for degree,value in inner_series.c.items()
                                            if degree < 0 or (degree == 0 and internal >= 1 and special)}
                                if not selected:
                                    continue
                                counterterm = SE.Ser(selected,min(selected),50)
                                product = counterterm*OLD.eps_pow(outer,second[1])
                                add_series(slot,tensor,product,-count*coefficient)


def four_gluon():
    slot = B.Slot
    term = EXACT.EX.term
    colour = [("_x","b","c"),("_x","d","e")]
    full = np.empty((4,4,4,4),dtype=object)
    for a,b,c,d in itertools.product(range(4),repeat=4):
        full[a,b,c,d] = -sp.Rational(int(a == c and b == d),4)
    metric = (-sp.eye(4)/4).tolist()
    terms = [term([slot("V",c) for c in "bcde"],full,colour=colour,name="4g_bbbb"),
             term([slot("V","b",True,"m"),slot("V","c"),
                   slot("V","d",True,"m"),slot("V","e")],metric,colour=colour,name="4g_hbhb"),
             term([slot("V","b"),slot("V","c",True,"n"),
                   slot("V","d"),slot("V","e",True,"n")],metric,colour=colour,name="4g_bhbh"),
             term([slot("V","b",True,"m"),slot("V","c",True,"n"),
                   slot("V","d",True,"m"),slot("V","e",True,"n")],
                  -sp.Rational(1,4),colour=colour,name="4g_hhhh")]
    return B.Vertex("4g",terms,2)


def original_data():
    multiply = EXACT.FV.exact_product
    f = EXACT.FV.f_part
    physical = multiply(multiply(f("A"),f("B"),"x").terms,f("E"),"O")
    evanescent = []
    for position in range(3):
        terms = [EXACT.FV.E_f(colour) if i == position else f(colour)
                 for i,colour in enumerate("ABE")]
        evanescent += multiply(multiply(terms[0],terms[1],"x").terms,terms[2],"y").terms
    gg,delta = EXACT.EX.exact_vertices()
    return {"E":(B.Vertex("E_fff",evanescent,0),()),
            "Delta0":(physical,(delta,)),
            "pool":[gg,EXACT.FV.three_gluon(),EXACT.ghost_gluon(),four_gluon()]}


def merge(destination,source):
    for group,colours in source.items():
        for colour,degrees in colours.items():
            for degree,series in degrees.items():
                target = destination.setdefault(group,{}).setdefault(colour,{}).setdefault(degree,{})
                for key,value in series.items():
                    target[key] = target[key]+value if key in target else value.copy()


def encode(results):
    """Deterministic complete original tensor output, retaining zero entries."""
    output = []
    for group,colours in sorted(results.items()):
        for colour,degrees in sorted(colours.items(),key=lambda pair:str(pair[0])):
            for degree,series in sorted(degrees.items()):
                coefficients = []
                for (order,monomial),value in sorted(series.items()):
                    coefficients.append({"epsilon_order":order,"scalar_monomial":list(monomial),
                        "tensor":[[str(QQ_I.to_sympy(entry)) for entry in row] for row in value]})
                output.append({"part":group,"colour":colour,"external_degrees":list(degree),
                               "coefficients":coefficients})
    return output
