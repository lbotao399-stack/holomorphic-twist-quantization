"""Attach the two one-loop factors to the ordered Wick and external field labels."""
from collections import Counter, defaultdict
from functools import lru_cache
import json
import sympy as s
from two_site_forests import HERE, load, logT, logLmu2, window, write


@lru_cache(None)
def expr(v):
    return s.sympify(v)


def main():
    x = s.symbols("x", positive=True)
    assert window(0,(0,),1) == logT
    assert window(1,(1,),2) == logT-s.log(2)-s.Rational(1,2)
    assert window(0,(0,0),2) == logT-2*s.log(2)
    assert s.expand(-6*window(0,(0,0,0,0),4)+logT-10*s.log(2)+4*s.log(3)) == 0
    forests = load("two_site_one_loop_forests")
    amplitudes = load("two_site_mellin_amplitudes")
    diagrams = json.loads((HERE/"two_site_incidence.json").read_text())
    diagrams_by_id = set()
    field_total = defaultdict(lambda: defaultdict(Counter))
    graph_rows, first = [], {}
    for *at, terms in amplitudes:
        seg, graph, a, b, part1, part2, cut, mark, f, h = at
        values = defaultdict(Counter)
        for j, coeff in terms:
            for inner, outer, split in forests[j]:
                for kind, degree, value in split:
                    values[tuple(inner),tuple(outer),kind,degree][value] += expr(coeff)
        rec = []
        for (inner,outer,kind,degree),v in values.items():
            result = s.expand(sum(expr(value)*coeff for value,coeff in v.items()))
            if result:
                diagrams_by_id.add((graph,cut,mark,inner))
                rec.append([inner,outer,kind,degree,str(result)])
                field_total[seg,a,b,f,h][kind][result] += s.Rational(1,3**((f=="be")+(h=="be")))
        g = diagrams[graph]
        if graph == 0 and (a,b,f,h) == ("b",)*4:
            first[cut+"/"+("R" if cut==mark else mark)] = {
                kind: str(s.cancel(sum(expr(v) for _,_,k,_,v in rec if k==kind)/
                                   (s.Symbol("g")**4*(s.Symbol("unused")-1)**3)).expand())
                for kind in sorted({row[2] for row in rec})}
        graph_rows.append([*at,rec])
    write("two_site_forest_amplitudes", graph_rows)
    totals = []
    for word, subs in sorted(field_total.items()):
        row={kind:str(s.expand(sum(value*coeff for value,coeff in vals.items())))
             for kind, vals in sorted(subs.items())}
        totals.append([*word,row])
    write("two_site_forest_word_sums",totals)
    old=json.loads((HERE/"two_site_periods.json").read_text())
    for key, (residue,finite) in old["entries"].items():
        short = expr(first.get(key,{}).get("inner-cut","0"))
        assert s.expand(short).coeff(logT) == expr(residue), (key,short,residue)
    for key in ("L4/R","L5/R"):
        assert expr(first[key]["inner-cut"])==10*s.log(2)-4*s.log(3)-logT
    out=dict(nonzero_graph_cut_mark_cycles=len(diagrams_by_id),first_graph=first)
    (HERE/"two_site_forest_checks.json").write_text(json.dumps(out,indent=2)+"\n")
    print(len(graph_rows),"field rows",len(diagrams_by_id),"nonzero decorated contractions",len(totals),"word channels")


if __name__ == "__main__":
    main()
