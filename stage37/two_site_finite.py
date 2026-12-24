"""The common-window coefficients after the recorded proper one-loop insertions."""
from functools import lru_cache
from itertools import product
import json
import sympy as s
from two_site_forests import HERE,load,write,logT,logLmu2


@lru_cache(None)
def parse(v):return s.sympify(v)


def main():
    bare={tuple(r[:5]):r[5] for r in load("two_site_word_sums")}
    forests={tuple(r[:5]):r[5] for r in load("two_site_forest_word_sums")}
    entries=[];letters=("c","b","g","be")
    for seg in (1,2):
        for word in product(letters,repeat=4):
            key=(seg,*word)
            f=forests.get(key,{})
            # log T = log(L mu^2) - log(epsilon mu^2). Taking the finite
            # coefficient of the singular variable sets log T to log(L mu^2).
            subtract=sum(parse(v) for v in f.values())
            local=s.factor(s.sympify(subtract).subs(logT,logLmu2))
            if "uncut-log" in f:assert parse(f["uncut-log"]).subs(logT,logLmu2).expand()==0
            entries.append([*key,bare.get(key,[]),str(-local)])
    write("two_site_finite_words",entries)
    print(len(entries),"word coefficients;",sum(bool(row[5]) for row in entries),"with a nonempty bare sector sum")
    check=json.loads((HERE/"two_site_periods.json").read_text())
    sub=json.loads((HERE/"two_site_forest_checks.json").read_text())["first_graph"]
    recovered={}
    for key,(res,constant) in check["entries"].items():
        forest=sum(parse(v) for v in sub.get(key,{}).values())
        result=s.expand((parse(res)*logT+parse(constant)-forest).subs(logT,logLmu2))
        assert not result.has(logLmu2)
        recovered[key]=str(result)
    for k in ("L4/R","L5/R"):
        assert parse(recovered[k])==7*s.log(2)-18*s.log(3)+10*s.log(5)-1
    (HERE/"two_site_first_subtracted.json").write_text(json.dumps(recovered,indent=2)+"\n")


if __name__=="__main__":main()
