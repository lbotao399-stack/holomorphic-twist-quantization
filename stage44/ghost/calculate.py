"""Two-loop ghost/current segments. All colour contractions are exact."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction as Fr
from itertools import product
from contractions import amplitudes,test_mixing
from moments import den_data,forests,add

@lru_cache(None)
def planar(ck,inputs):
    # Trace with a distinguished test T so CD and DC stay independent.
    F,deltas=ck
    sums=Counter()
    for bits in product([0,1],repeat=len(F)):
        traces=[('T',*inputs),*deltas]+[(a,c,b) if z else (a,b,c) for (a,b,c),z in zip(F,bits)]
        names=Counter(x for t in traces for x in t)
        assert all(names[x]==(1 if x in ('C','D','T') else 2) for x in names)
        for key in sorted(set(names)-{'C','D','T'}):
            i=next(i for i,t in enumerate(traces) if key in t)
            u=traces.pop(i)
            j=u.index(key)
            u=u[j+1:]+u[:j]
            if key in u:
                j=u.index(key)
                traces.extend([u[:j],u[j+1:]])
            else:
                i=next(i for i,t in enumerate(traces) if key in t)
                v=traces.pop(i)
                j=v.index(key)
                traces.append(u+v[j+1:]+v[:j])
        if traces.count(())!=len(inputs)-1:
            continue
        nonempty=[t for t in traces if t]
        if len(nonempty)!=1:
            continue
        u=nonempty[0]
        j=u.index("T")
        out=''.join(u[j+1:]+u[:j])
        sums[out]+=(-1)**sum(bits)
    return tuple((k,v) for k,v in sorted(sums.items()) if v)

def orderings(word):
    if word=='cff':
        return {'cff':'ABE','fcf':'BAE','ffc':'BEA'}
    if word=='cf':
        return {'cf':'AB','fc':'BA'}
    return {word:'ABE'[:len(word)]}

def assemble(word,channel,polarization=0,jets=((),)):
    N=len(word)-1
    phase=(N+int(word[0] in '01'))%2
    stats=Counter()
    counts=Counter()
    raw=Counter()
    for ts,lines,assign,mom,cls,kind,ck,hs,mon,im,x,part in amplitudes(word,channel,polarization,stats):
        den=den_data(lines,cls,mom)
        # Convert lambda_bar(p) to i p_+ c(p)/2. Jets supply a further i each,
        # common to the direct heat comparison and kept outside all tables.
        nm=channel.count('L')
        assert (im+nm)%2==phase
        x*=Fr((-1)**((im+nm)//2),2**nm)
        root=[]
        start=0
        for name in ts[0].name.split('*'):
            end=start+(2 if name.endswith('_nl') else 1)
            root.append(tuple(map(sum,zip(*(mom[0,j] for j in range(start,end))))))
            start=end
        assert start==len(ts[0].slots) and len(root)==len(word)
        for jet in jets:
            # d=2*i+a puts a plus derivative with dotted component a
            # on the entire original factor i, including both nonlinear legs.
            pm=tuple(sorted(mon+tuple((d%2,root[d//2]) for d in jet)))
            for group,ni,no,z,terms in forests(lines,ts,pm,den,hs,cls,kind):
                if not terms:
                    continue
                counts[group,part,ni,no]+=1
                for key,y in terms:
                    add(raw,(ck,part,group,jet,key),z*x*y)
    return stats,counts,raw

def reduce(word,channel,raw):
    rows=Counter()
    for (ck,part,group,jet,key),x in raw.items():
        for out,inp in orderings(word).items():
            for order,y in planar(ck,inp):
                sign=1
                target=tuple(sorted(2*inp.index("ABE"[d//2])+d%2 for d in jet))
                label=order
                if order=='DC' and channel in ('Lc','LL'):
                    # Two odd external slots. Swapping momenta changes
                    # det(b,c)^N and permutes the input derivative indices.
                    sign=-(-1)**(len(word)-1)
                    label='CD'
                    target=tuple(sorted(d^1 for d in target))
                add(rows,(out,part,group,label,target,key),sign*x*y/(2 if channel=='LL' else 1))
    return rows

def combined(rows,keep):
    sums=Counter()
    for k,n in rows.items():
        add(sums,tuple(k[j] for j in keep),n)
    return sums

def run(word,channel,polarization=0,jets=((),)):
    stats,counts,raw=assemble(word,channel,polarization,jets)
    rows=reduce(word,channel,raw)
    print(word,channel,polarization,"contractions",sum(v for (p,g),v in stats.items() if g=='all'),flush=True)
    for (w,p,g,o,jet,key),v in sorted(rows.items()):
        print(w,p,g,o,jet,key,v)
    print('total',combined(rows,(0,3,4,5)),flush=True)
    return rows

if __name__=="__main__":
    test_mixing()
    for word,channel in [('cf','Lc'),('cf','LL'),('cff','Lc'),('cff','LL'),('fff','LV')]:
        run(word,channel)
