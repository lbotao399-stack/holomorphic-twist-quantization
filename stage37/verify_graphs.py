"""Reassemble published coefficients from the archived graph and forest rows."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path
import gzip
import json
import sympy as sp

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


def lines(name):
    with gzip.open(HERE / "data" / (name + ".jsonl.gz"), "rt") as stream:
        yield from map(json.loads, stream)


@lru_cache(None)
def expression(text):
    return sp.sympify(text)


def mixed():
    from mixed_exact import F

    @lru_cache(None)
    def value(x):
        return sp.sympify(x)

    diagrams = list(lines("mixed_spin_wick"))
    assert (len(diagrams),sum(len(x["wick"]) for x in diagrams)) == (101,8548)
    assert sum(bool(w["amplitudes"]) for x in diagrams for w in x["wick"]) == 874
    for n in (11,14):
        blocks = list(lines(f"mixed_colour_{n}"))
        assert Counter(r[0] for r in blocks) == dict.fromkeys(("fixed","block","transported"),42)
        tensors={(pairing,name):{tuple(indices):value(v) for *indices,v in entries}
                 for pairing,name,entries in blocks}
        diagonal=sp.Rational(3,5)
        off_diagonal=4*sp.I/5
        for pairing,name in tensors:
            if pairing!="block":
                continue
            expected=Counter()
            for (spin,i,j,k),v in tensors[pairing,name].items():
                if i in (0,8):
                    expected[spin,i,j,k]+=diagonal*v
                    expected[spin,8-i,j,k]+=off_diagonal*v
                else:
                    expected[spin,i,j,k]+=v
            assert {k:v for k,a in expected.items() if (v:=a.expand())}==tensors["transported",name]
        sums={p:Counter() for p in ("fixed","transported")}
        for (pairing,name),tensor in tensors.items():
            # The amputated spectator enters once, restricted to the complex blocks.
            if pairing in sums and not name.startswith("G3:"):
                sign=-1 if name.startswith("completion:") else 1
                for key,v in tensor.items():
                    sums[pairing][key]+=sign*v
        assert sums["fixed"][2,9,6,6].expand()==-516*sp.sqrt(2)/625
        unit=sp.I if n==14 else sp.I/2
        residual=sums["transported"]
        for i,j,k in product(range(n),range(8),range(8)):
            if i in (0,8):
                contracted=(diagonal if i==0 else off_diagonal)*F[0,k,j]
            else:
                contracted=F[i,k,j] if i<8 else 0
            residual[1,i,j,k]+=unit*contracted
            residual[2,i,j,k]-=unit*contracted
        assert sum(bool(sp.expand(x)) for x in residual.values())==(0 if n==14 else 128)
    for name, orders in read("mixed_exact.json").items():
        if "3" in orders:
            assert len(orders["3"]) == 23
            witness = sum(map(sp.sympify,orders["3"].values()))
            assert witness == (-516*sp.sqrt(2)/625 if name.endswith("; rotated") else 0), name
    print("Mixed matter: 8,548 Wick attachments; 42 colour tensors per representation and pairing choice.")


def gauges():
    measured = []
    variations = {}
    for source in ("O","B"):
        with gzip.open(HERE/"data"/f"covariant_marked_{source}.json.gz","rt") as fp:
            data = json.load(fp)
        measured.append((len(data["cuts"]),sum(any(row[2]!="0" for row in r[-1]) for r in data["cuts"])))
        terms=Counter()
        for *placement,monomials in data["cuts"]:
            for fields,_,finite,_ in monomials:
                terms[tuple(fields)]+=expression(finite)
        totals={k:v for k,x in terms.items() if (v:=x.expand())}
        assert totals=={tuple(k):expression(v) for k,v in data["total"]}
        if source=="B":
            variations=totals
    assert measured == [(244,0),(76,12)], measured
    contacts = read("covariant_marked_match.json")
    assert len(contacts["log3_2"]["finite_contact_word"]) == 24
    attached=defaultdict(Counter)
    for part,source,placement,leg,monomials in lines("covariant_external_contacts"):
        for row in monomials:
            attached[part][tuple(row["fields"])]+=expression(row["coefficient"])
    reconstructed=Counter()
    for part,rows in contacts.items():
        assert {k:v for k,x in attached[part].items() if (v:=x.expand())}=={
            tuple(r["fields"]):expression(r["coefficient"]).expand() for r in rows["finite_contact_word"]}
        for r in rows["bare_variation"]:
            factor=1 if part=="rat" else sp.Symbol(part)
            reconstructed[tuple(r["fields"])]+=factor*expression(r["coefficient"])
        for r in rows["bare_variation"]+rows["finite_contact_word"]:
            assert not (expression(r["coefficient"]).free_symbols & set(sp.symbols("sigma unused")))
    assert {k:v.expand() for k,v in reconstructed.items()}==variations
    print("Covariant gauges: 244 operator and 76 variation placements; 12 nonzero finite variations.")


def fans():
    x=read("fan_window.json"); y=read("fan_dressings.json")
    expected=sp.Rational(5,3)+sp.Rational(103,3)*sp.log(2)-sp.Rational(68,3)*sp.log(3)
    expected+=2*(sp.polylog(2,-sp.Rational(1,2))-sp.polylog(2,-sp.Rational(1,3)))
    assert x.keys()==y.keys() and len(y)==8
    for key,r in y.items():
        z=sp.Symbol("z")
        residue=sum(sp.integrate(sp.sympify(f["bubble_density"]),(z,0,1)) for f in r["forests"])
        assert sp.expand_log(residue-sp.sympify(x[key]["log_T"]),force=True).expand()==0
        assert sp.expand(sp.sympify(x[key]["edge_constant"])-sp.sympify(r["dressing_constant"])
                         -sp.sympify(r["finite_after_dressings"]))==0
    # Li2(-x)+Li2(-1/x)=-pi^2/6-log(x)^2/2 on x>0.
    inversion={sp.polylog(2,-x):-sp.pi**2/6-sp.log(x)**2/2-sp.polylog(2,-1/x)
               for x in map(sp.Integer,(2,3))}
    direct=sum(sp.sympify(r["finite_after_dressings"]) for r in y.values())
    assert sp.expand(direct.xreplace(inversion)-expected)==0
    print("Eight fan periods; all eight subgraph logarithms and the subtracted finite sum agree.")


def two_letters():
    graphs=read("two_site_incidence.json")
    cut_totals=[sum(len(g["edges"])**2 for g in gs) for gs in (graphs[:38],graphs[38:48],graphs[48:])]
    assert len(graphs)==58 and cut_totals==[917,187,187]
    assert all(("O" in g["external"].values())==(j>=38) for j,g in enumerate(graphs))
    # Compress the zero-momentum and holomorphic Gaussian polynomials back to the
    # independent covariance powers. The two momenta at the saddle have no surviving powers.
    plane=list(lines("two_site_plane_wick")); assert len(plane)==2*len(graphs)
    field_moments = {}
    counts=Counter()
    for rec, zero in zip(plane,lines("two_site_zero_wick"),strict=True):
        seg,idx=rec["segment"],rec["index"]
        assert all(rec[k]==zero[k] for k in ("graph","chords","route","placements_and_inputs","segment","index"))
        comparison={tuple(row[:-1]):row[-1] for row in zero["moments"]}
        assert rec["graph"]==graphs[idx]
        counts[seg,"placements"]+=rec["placements_and_inputs"]
        for *word,coefficients in rec["moments"]:
            val=[]
            for a,b,c,*shift,polynomial in coefficients:
                assert shift==[0]*4 and "c0" not in polynomial
                val.append(((a,b,c),polynomial))
            assert [[*p,z] for p,z in val]==comparison.pop(tuple(word))
            field_moments[(seg,idx,*word)]=val
            counts[seg,"terms"]+=len(val)
        assert not comparison
    assert len(field_moments)==2852 and counts[1,"terms"]==6574 and counts[2,"terms"]==0
    assert counts[1,"placements"]==counts[2,"placements"]==14816
    for aligned,general in zip(plane,lines("two_site_general_plane"),strict=True):
        assert all(aligned[k]==general[k] for k in ("index","segment","graph","chords","route","placements_and_inputs"))
        fields=lambda rec:{tuple(row[:-1]):row[-1] for row in rec["moments"]}
        assert fields(aligned)==fields(general)
        assert all(not any(term[3:7]) and not any(v in term[-1] for v in ("c0","c1","c2","c3"))
                   for row in general["moments"] for term in row[-1])
        # Four independent flow coefficients: two loop and two external momenta.
        graph=general["graph"]
        flows=defaultdict(lambda:[0]*4)
        for ((start,_),(end,_)),route,offset in zip(graph["edges"],general["route"],general["offsets"],strict=True):
            for j,n in enumerate(route+offset):
                flows[start][j]+=n
                flows[end][j]-=n
        for j,leg in enumerate(("E","E'"),2):
            flows["O"][j]-=1
            flows[graph["external"][leg]][j]+=1
        assert all(not any(momentum) for momentum in flows.values())
    masters=list(lines("two_site_mellin_masters")); sectors=list(lines("two_site_mellin_sectors"))
    assert len(masters)==1184 and len(sectors)==5341
    assert all(0<=i<len(sectors) for _,_,_,_,terms in masters for i,_ in terms)
    routes={(r["segment"],r["index"]):r["route"] for r in plane}
    by_master=defaultdict(Counter)
    for *key,terms in lines("two_site_mellin_amplitudes"):
        expected=field_moments.pop(tuple(key))
        assert [(tuple(masters[j][3]),p) for j,p in terms]==expected
        seg,idx,a,b,_,_,cut,mark,f,h=key
        edge=int(cut[1:])
        marked=None if cut==mark else int(mark[1:])
        normalization=sp.Rational(1,3**((f=="be")+(h=="be")))
        for master,weight in terms:
            assert masters[master][:3]==[routes[seg,idx],edge,marked]
            by_master[seg,a,b,f,h][master]+=normalization*expression(weight)
    assert not field_moments
    finite=list(lines("two_site_finite_words"))
    words=set(product((1,2),*([("c","b","g","be")]*4)))
    assert {tuple(row[:5]) for row in finite}==words and len(finite)==512
    assert sum(bool(row[5]) for row in finite)==27
    assert all(not row[5] and row[6]=="0" for row in finite if row[0]==2)
    # Sum Wick coefficients first on each master, then in each Mellin sector.
    # Keep the subtraction sign, external representative and scale of each word.
    logT,logLmu2=sp.symbols("logT logLmu2")
    parents=set()
    forest_total=defaultdict(Counter)
    for seg,idx,a,b,_,_,cut,mark,f,h,forests in lines("two_site_forest_amplitudes"):
        for inner,outer,kind,degree,value in forests:
            parents.add((idx,cut,mark,tuple(inner)))
            forest_total[seg,a,b,f,h][value]+=sp.Rational(1,3**((f=="be")+(h=="be")))
    assert len(parents)==651
    for seg,a,b,f,h,stored,proper in finite:
        word=(seg,a,b,f,h)
        sectors_for_word=defaultdict(Counter)
        for master,coefficient in by_master[word].items():
            factor,monomial=sp.factor(coefficient).as_coeff_Mul()
            if not factor:
                continue
            for sector,weight in masters[master][4]:
                sectors_for_word[sector][monomial]+=factor*sp.Rational(weight)
        expected=dict(stored)
        assert len(expected)==len(stored)
        for sector,weights in sectors_for_word.items():
            value=sum(monomial*q for monomial,q in weights.items() if q)
            assert (value-expression(expected.pop(sector,"0"))).expand()==0,(word,sector)
        assert not expected
        subtraction=sum(q*expression(value) for value,q in forest_total[word].items())
        assert (sp.sympify(subtraction).subs(logT,logLmu2)+expression(proper)).expand()==0,word
    print("Two letters: 58 ribbon graphs, 1,291 placements, 6,574 Gaussian coefficients and 512 projected word coefficients.")


def polygons():
    a=list(lines("standard_polygons"));b=list(lines("standard_spectators"))
    assert sum(len(g["cut"]) for g in a)==4330 and sum(len(g["cut"]) for g in b)==980
    counts=Counter(i for *_,row in lines("polygon_momentum_degrees") for i in row)
    assert counts=={None:3280,0:1050}
    q=sp.symbols("q0:4")
    @lru_cache(None)
    def cut_integral(n,numerator):
        # Independent angular integral on the common-time Gaussian. A monomial
        # contributes at the finite scale only with n-3 even Wick pairs.
        if n<3:
            return sp.S.Zero
        moments=sp.S.Zero
        for powers,coefficient in sp.Poly(expression(numerator),*q).terms():
            if sum(powers)==2*(n-3) and all(d%2==0 for d in powers):
                moments+=coefficient*prod(sp.factorial2(d-1) for d in powers if d)
        logarithm=sp.Symbol({3:"log3_2",4:"log4_3",5:"log5_4"}[n])
        return -moments*logarithm/(2**(n-3)*factorial(n-2))

    raw=defaultdict(Counter)
    for row in a+b:
        pair=" ".join(row["input"])
        order="".join(p[1:] for p in row["boundary"])
        for monomials in row["cut"].values():
            for output,(numerator,integral) in monomials.items():
                assert (cut_integral(len(row["edges"]),numerator)-expression(integral)).expand()==0
                f,h,_,_=output.split()
                raw[pair,order,output][integral]+=sp.Rational(1,3**((f=="be")+(h=="be")))
    totals=read("polygon_checks.json")["combined_totals"]
    for (pair,order,output),weights in raw.items():
        value=sum(count*expression(term) for term,count in weights.items())
        assert (value-expression(totals[pair][order].get(output,"0"))).expand()==0
    assert all((pair,order,output) in raw for pair,orders in totals.items()
               for order,sums in orders.items() for output in sums)
    key="be g 1 3"
    g,log32,log43=sp.symbols("g log3_2 log4_3")
    combined=read("polygon_checks.json")["combined_totals"]["b b"]["1234"]
    assert sp.expand(sp.sympify(combined[key])-sp.sqrt(2)*sp.I*g**4*(log43/8-3*log32/2))==0
    print("Standard gauge: 4,330 two-site cuts and 980 spectator cuts.")


def bulk():
    tadpoles=read("bulk_one_point.json")
    assert len(tadpoles)==8
    q=sp.symbols("q0:4")
    for record in tadpoles:
        for fields,raw,value in record["coefficients"]:
            polynomial=sp.sympify(raw)
            assert value=="0" and (polynomial+polynomial.xreplace({x:-x for x in q})).expand()==0
    lower={(r["segment"],r["legs"]):r for r in lines("local_action")}
    assert {k:len(r["J"]) for k,r in lower.items()}=={(1,2):86,(1,3):204,(2,2):0,(2,3):0}
    t=sp.Symbol("unused")

    @lru_cache(None)
    def scalar(txt,leg=0):
        v=sp.expand_log(sp.sympify(txt),force=True)
        if leg:
            v=v.xreplace(dict(zip(sp.symbols("b0:4"),sp.symbols(f"p{leg}_0:4"))))
        return v.expand()

    def coefficients(rows):
        return {tuple(fields):scalar(value) for fields,value in rows}

    for segment in (1,2):
        raw=defaultdict(Counter)
        sites=Counter()
        for row in lines(f"higher_bulk_cuts_{segment}"):
            n,leg=row["legs"],row["direction"]
            for label,terms in row["values"].items():
                kind="ordinary" if label.endswith("/None") else "marked"
                if leg==0:
                    sites[n,kind]+=1
                for fields,value in terms:
                    assert [f.split("(")[1] for f in fields]==[f"p{i})" for i in range(1,n+1)]
                    raw[n,kind][tuple(fields)]+=scalar(value,leg)
        assert sites=={(4,"ordinary"):20,(4,"marked"):60,(5,"ordinary"):40,
                       (5,"marked"):150,(6,"ordinary"):78,(6,"marked"):348}
        for r in lines(f"higher_local_{segment}"):
            n=r["legs"]
            for kind in ("ordinary","marked"):
                assert {k:v for k,x in raw[n,kind].items() if (v:=x.expand())}==coefficients(r[kind])
            assert r["J"]==r["ordinary_remainder"]==r["marked_remainder"]==[]
            marked=coefficients(r["marked"])
            F,J3,J4=(coefficients(r[k]) for k in ("F","J3","J4"))
            for k in marked.keys()|F.keys()|J3.keys()|J4.keys():
                assert (marked.get(k,0)-sp.diff(F.get(k,0),t)-J3.get(k,0)-J4.get(k,0)).expand()==0
            if n==4 and segment==1:
                assert (len(r["ordinary"]),len(r["marked"]),len(F))==(604,126,674)
            if n==5 and segment==1:
                f3,f4=coefficients(r["F3"]),coefficients(r["F4"])
                assert len(f3)==680 and f3=={k:-v for k,v in f4.items()}
    print("Local action: both gauge segments, four-field momentum polynomials and all 680 five-field graft cancellations.")


def plates():
    with gzip.open(HERE/"figure_panels.json.gz","rt") as stream:
        panels=json.load(stream)
    sections=read("atlas_index.json")
    page=1
    for s in sections:
        n=len(panels[s["section"]])
        assert s["panels"]==n and s["first"]==page
        page+=(n+23)//24
        assert s["last"]==page-1
    print(f"Atlas: {sum(s['panels'] for s in sections):,} panels on {page-1} pages.")


def dimensional_regularization():
    with gzip.open(HERE/"dr_catalogue.json.gz","rt") as f: catalog=json.load(f)
    exact=read("dr_exact_results.json")
    multiplicity=Counter()
    total=defaultdict(lambda:[Fraction(0),Fraction(0)])
    for serial,parent,word,part,terms in lines("dr_parent_coefficients"):
        assert catalog["wick_to_diagram"][serial-1]==parent-1
        diagram=catalog["diagrams"][parent-1]
        assert diagram["word"]==word
        multiplicity[parent-1]+=1
        fields=word.partition(":")[2] or "LL"
        for child,forest,(p,q),eps,(z,l),re,im,colour in terms:
            assert (child is None and forest=="G") or (child-1 in diagram["forests"])
            a,b=Fraction(re),Fraction(im)
            for _ in range(fields.count("L")):a,b=-b/2,a/2
            for seq,orderings in zip(("ABE","EAB","BEA"),colour):
                for order,mult in zip(("CD","DC"),orderings):
                    k=(word,seq,order,part,forest,p+(fields[0]=="L"),q+(fields[1]=="L"),eps,z,l)
                    total[k][0]+=mult*a;total[k][1]+=mult*b
    assert sum(multiplicity.values())==48552 and len(multiplicity)==2378 and len(catalog["forests"])==320
    assert all(multiplicity[i]==r["multiplicity"] for i,r in enumerate(catalog["diagrams"]))
    expected={(w,*r[:-2]):list(map(Fraction,r[-2:])) for w,rows in exact["graph_sums"].items() for r in rows}
    assert {k:v for k,v in total.items() if any(v)}==expected
    channels=defaultdict(lambda:[Fraction(0),Fraction(0)])
    for (word,seq,order,part,forest,p,q,eps,z,l),(re,im) in expected.items():
        coeff=channels[word,seq,order,p,q,eps,z,l]
        coeff[0]+=re
        coeff[1]+=im
    assert {k:v for k,v in channels.items() if any(v)}=={
        (word,*r[:-2]):list(map(Fraction,r[-2:])) for word,rows in exact["totals"].items() for r in rows}
    outputs=defaultdict(lambda:[Fraction(0),Fraction(0)])
    for (word,seq,order,p,q,eps,z,l),(re,im) in channels.items():
        if not (re or im):
            continue
        assert (eps,z,l)==(0,0,0)
        source=word.partition(":")[0]
        assert (p,q)==((2,2) if source=="cff" else (3,2))
        value=outputs[source,seq,order]
        value[0]+=re
        value[1]+=im
    report=read("dr_comparison.json")["results"]
    for seq,orders in report.items():
        for order,row in orders.items():
            for code,column in (("cff","ghost"),("dff","partial_ghost"),("vff","connection_ghost"),("lff","gaugino")):
                assert outputs[code,seq,order]==list(map(Fraction,row[column]))
            sign=1 if order=="CD" else -1
            slot=seq.index("A") if sign==1 else 2-seq.index("A")
            moment=sign*Fraction((3,2,1)[slot],144)
            assert outputs["cff",seq,order]==[Fraction(sign,24),0]
            assert outputs["dff",seq,order]==[0,moment]
            assert outputs["vff",seq,order]==[0,0]
            assert outputs["lff",seq,order]==[0,moment/2]
    controls=list(lines("dr_finite_composite"))
    assert len(controls)==144 and all(not r["projected_laurent"] for r in controls)
    print("BMHV: all 48,552 Wick multiplicities and all diagram/forest Laurent sums agree; 144 finite-vertex insertions.")


if __name__=="__main__":
    mixed();gauges();fans();two_letters();bulk();polygons();dimensional_regularization();plates()
