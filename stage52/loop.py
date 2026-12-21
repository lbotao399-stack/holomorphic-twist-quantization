"""Generate every labelled contraction of the Stage 26 sterile chiral ring."""
from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product, combinations
from vertices import vertices, source, CR, NT, SM, FP, MD, MM, cring
from tensor import contract, vertex, propagator, decode

ENGINE = SM.SRing(MD.Model, FP.FPEngine(2,5))
ZERO, B, C = (0,0), (1,0), (0,1)


@cache
def variants(v):
    out = []
    for t in v.terms:
        for a,b in permutations(range(len(t.slots)),2):
            ext = tuple(i for i in range(len(t.slots)) if i not in (a,b))
            if not any(t.slots[s].hat for s in ext):
                out.append((t, (a,b), ext, tuple(cring.fkey(t.slots[s]) for s in ext)))
    return out


def diagrams(seq, channels):
    limit = 2 - sum(v.order for v in seq[1:])
    labels = {f for code in channels for f in code.split(".")}
    byext = defaultdict(list)
    for code in channels:
        fields = code.split(".")
        for perm in permutations((0,1)):
            byext[tuple(fields[i] for i in perm)].append((code,perm))
    terms, legs, exts = [], [], []

    def visit(i, previous, remaining, names):
        if i == len(seq):
            if remaining or names not in byext:
                return
            if not SM.can_line(previous, terms[0].slots[legs[0][1]]):
                return
            for code,perm in byext[names]:
                yield tuple(terms), tuple(legs), dict(zip(exts,perm,strict=True)), code
            return
        for t, l, e, f in variants(seq[i]):
            if t.order > remaining or len(names)+len(f)>2 or any(k not in labels for k in f):
                continue
            if i and not SM.can_line(previous,t.slots[l[0]]):
                continue
            if len(names)+len(f)==2 and names+f not in byext:
                continue
            terms.append(t)
            legs.append(l)
            exts.extend((i,s) for s in e)
            yield from visit(i+1, t.slots[l[int(i!=0)]], remaining-t.order, names+f)
            del exts[len(exts)-len(e):]
            legs.pop()
            terms.pop()
    yield from visit(0,None,limit,())


def routing(terms, legs, assign):
    """Wick positions and all momenta, incoming at every vertex."""
    n = len(terms)
    line_pairs = []
    for i, (a,b) in enumerate(legs):
        front = (i, b if i else a)
        back = (i+1,legs[i+1][0]) if i+1<n else (0,legs[0][1])
        line_pairs.append(tuple(sorted((front,back))))
    # When closing at vertex 0 the earlier slot supplies the momentum,
    # even if this reverses the geometrical orientation of the trace.
    order = [s for pair in line_pairs for s in pair] + sorted(assign,key=assign.get)
    odd = [s for s in order if FP.PARITY[terms[s[0]].slots[s[1]].f]]
    sign = (-1)**sum(y < x for i,x in enumerate(odd) for y in odd[i+1:])
    P = ZERO
    mom = {p:(0,(B,C)[j]) for p,j in assign.items()}
    for i in range(1,n):
        a,b = legs[i]
        mom[i,a] = (1,P)
        for s in range(len(terms[i].slots)):
            if (i,s) in assign:
                q = mom[i,s][1]
                P = (P[0]+q[0], P[1]+q[1])
        mom[i,b] = (-1,(-P[0],-P[1]))
    mom[0,legs[0][0]] = (-1,ZERO)
    mom[0,legs[0][1]] = (1,P)
    lines = tuple(mom[a] for a,b in line_pairs if ENGINE.den_line(terms[a[0]].slots[a[1]]))
    t = terms[0]
    sig = (len(lines),lines,tuple((t.letter[j], t.weight[j], *mom[0,j]) for j in range(len(t.slots))))
    return line_pairs,sign,mom,sig


def branches(a,b):
    if a.f != "L":
        return (0,)
    m,n = MM.species(a), MM.species(b)
    return (0,1) if m=='G' else (int(m!=n),)


def raw(terms,legs,assign,code,stats,branch_rule=branches,*,routed=None,externals=None,basis=None):
    pairs,sign,mom,sig = routing(terms,legs,assign) if routed is None else routed
    if sig[0]<2:
        return
    stats['routed n_max'] = max(stats['routed n_max'],sig[0])
    if sig[0]>=5:
        stats['five or more denominators'] += 1
    colour = ENGINE.colour if basis is None else basis.colour
    col = colour(terms,pairs,assign,CR.parse_channel(code) if externals is None else externals)
    if not col:
        return
    csign, ckey = col
    sign *= csign
    labels = {}
    def glab(i,label):
        return labels.setdefault((i,label),len(labels))
    nodes = {}
    for i,t in enumerate(terms):
        for j,label in t.hat_mom:
            sk = mom[i,j][0]
            if not sk:
                return
            sign *= sk
            node = ("Kh", i,j,label)
            assert node not in nodes
            nodes[node] = glab(i,label)
    merges = []
    props = []
    for a,b in pairs:
        sa,sb = terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]
        if sa.f=='V' and sa.hat:
            merges.append((glab(a[0],sa.label),glab(b[0],sb.label)))
        props.append(branch_rule(sa,sb))
    vs = []
    for i,t in enumerate(terms):
        a,b = legs[i] if i else legs[i][::-1]
        assigned = tuple((j,assign[i,j]) for j in range(len(t.slots)) if (i,j) in assign)
        vs.append(vertex(t,a,b,assigned,tuple(mom[i,j] for j in t.mom_slots),basis))
    if not all(m for _,m in vs):
        return
    power = sum(t.power for t in terms)
    for branch in product(*props):
        stats['branches'] += 1
        words = [(i,[('K',)] if h else []) for i,h in enumerate(branch)]
        hatted = ENGINE.hat(terms,pairs,words,assign,list(nodes), nodes,merges,glab)
        if not hatted:
            continue
        r,hv = hatted
        if basis is None and r > 2*sig[0]-4:
            continue
        es = []
        degree = sum(len(t.mom_slots) for t in terms)
        for i,(a,b) in enumerate(pairs):
            sa = terms[a[0]].slots[a[1]]
            reverse = (i+1 == len(terms)) if len(terms)>1 else (a[1]!=legs[0][0])
            degree += int(sa.f=='L' and not branch[i])
            es.append(propagator(sa.f,sa.hat,branch[i],reverse,mom[a],basis))
        shift, tr = contract(vs,es,degree)
        allowed = {k:v for k,v in tr.items() if 2*sum(decode(k)[3:5])+r==2*sig[0]-4}
        if basis is not None:
            allowed = basis.select(tr,r,sig)
        if allowed:
            stats['pole candidates'] += 1
            stats['n_max'] = max(stats['n_max'],sig[0])
            stats['v_max'] = max(stats['v_max'],sig[0]-2-r//2)
            if 1 in hv:
                stats['finite v_max'] = max(stats['finite v_max'],sig[0]-2-r//2)
            for p,h in hv.items():
                yield ckey,sig,r,p,power%2,shift-power//2,sign*h,allowed


def sequences(V,insert,m):
    """Choose the positions of m identical mixing vertices, each exactly once."""
    for seq in CR.sequences(V,insert,False):
        length = len(seq)+m
        for pos in combinations(range(length),m):
            ordinary = iter(seq)
            yield [V['MIX'] if j in pos else next(ordinary) for j in range(length)]


def sweep(x,y,channels,stats,*,extra_only=False,action=vertices,branch_rule=branches,classify=None):
    V, fam = action(), source(x,y)
    acc = defaultdict(dict)
    for part, op, insert in (('E','E',None), ('DS','O',[V['DS2'],V['DS3']]), ('DB','O',[V['DB']])):
        X = fam[op]
        if not X.terms:
            continue
        flip = -1 if part.startswith('D') and fam['odd'] else 1
        available = (x=='c') + (y=='c') + (part=='DB')
        for mix in range(2 if extra_only else 0,max(1,available)+1):
            label = part + '_mix'*mix
            for seq in sequences(V,insert,mix):
                if not seq:  # single massless tadpole has no external scale
                    continue
                for terms,legs,assign,code in diagrams([X]+seq,channels):
                    stats['wick'] += 1
                    if mix>=2:
                        stats['extra mixing'] += 1
                    for ck,sig,r,p,e,d,v,tr in raw(terms,legs,assign,code,stats,branch_rule):
                        if mix>=2:
                            stats['extra mixing poles'] += 1
                        source_tag = label if classify is None else classify(label,terms)
                        dct = acc[code,source_tag,ck,sig,r,p,e,d]
                        for k,coeff in tr.items():
                            dct[k] = dct.get(k,0) + flip*v*coeff
    return {k:{w:v for w,v in poly.items() if v} for k,poly in acc.items() if any(poly.values())}


if __name__ == '__main__':
    import sys
    for name in sys.argv[1:] or NT.fams('P'):
        x,y,base = NT.fams('P')[name]
        stats = Counter()
        acc = sweep(x,y,NT.with_ghost_channels(base),stats)
        print(name,len(acc),stats,flush=True)
