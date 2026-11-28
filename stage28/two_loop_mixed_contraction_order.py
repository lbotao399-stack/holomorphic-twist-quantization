#!/usr/bin/env python3
"""Exact tensor attachment ordering; all physics and routing are unchanged.

The only transformed statement is the order in which already supplied
vertices enter the numerator tensor network. Wick signs, original slot
order, line orientation, loop routing, colours and open hat structures
are computed from the unchanged original graph. The source is still first.
"""
from __future__ import annotations
import ast
import inspect
import itertools
import textwrap
from types import FunctionType,SimpleNamespace
import two_loop_exact_engine as BASE


def numerator_with_attachment_order():
    original=ast.parse(textwrap.dedent(inspect.getsource(BASE.OLD.TwoLoop.numerator)))
    changed=0
    for node in original.body[0].body:
        if isinstance(node,ast.For) and isinstance(node.target,ast.Name) and node.target.id=='vi':
            assert ast.unparse(node.iter)=='range(1, len(terms) + 1)'
            node.iter=ast.parse('self.attachment_order(terms, line_pairs) + [len(terms)]',mode='eval').body
            changed+=1
    assert changed==1
    rewritten=ast.unparse(ast.fix_missing_locations(original))
    # Reuse every asserted exact-conversion edit from the frozen engine.
    # The new inspector is local to this cloned builder; no module or
    # global callable is mutated.
    namespace=dict(BASE._exact_numerator.__globals__)
    namespace['inspect']=SimpleNamespace(getsource=lambda target:
        rewritten if target is BASE.OLD.TwoLoop.numerator else inspect.getsource(target))
    builder=FunctionType(BASE._exact_numerator.__code__,namespace)
    return builder()


class OrderedExactTwoLoop(BASE.ExactTwoLoop):
    numerator=numerator_with_attachment_order()

    @staticmethod
    def attachment_order(terms,line_pairs):
        ranks=[sum(bool(slot.axis()) for slot in term.slots) for term in terms]
        def cost(order):
            present={0}; done=set(); free=ranks[0]; peaks=[]
            for vertex in order:
                peaks.append(free+ranks[vertex]); free+=ranks[vertex]; present.add(vertex)
                for line,(a,b) in enumerate(line_pairs):
                    if line in done or a[0] not in present or b[0] not in present:continue
                    done.add(line)
                    if terms[a[0]].slots[a[1]].axis():free-=2
            assert len(done)==len(line_pairs) or len(terms)==1
            return max(peaks,default=free),sum(4**rank for rank in peaks),order
        return list(min(itertools.permutations(range(1,len(terms))),key=cost))
