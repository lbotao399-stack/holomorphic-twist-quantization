#!/usr/bin/env python3
"""Two exact censuses of local exterior jet packets for chiral BMHV s_1(bb)."""
from collections import Counter, defaultdict
import json

# Name, twice dimension, ordinary ghost number, highest twice left weight,
# twice right spin. Each chiral doublet has component weights +/- 1.
# The ordinary gauge ghost is treated separately because its dimension is zero.
FIELDS = (
    ("derivative", 2, 0, 1, 1),
    ("V", 2, 0, 1, 1),
    ("lambda_L", 3, 0, 1, 0),
    ("lambda_R", 3, 0, 0, 1),
    ("auxiliary", 4, 0, 0, 0),
    ("antighost", 4, -1, 0, 0),
    ("V_antifield", 6, -1, 1, 1),
    ("lambda_L_antifield", 5, -1, 1, 0),
    ("lambda_R_antifield", 5, -1, 0, 1),
    ("auxiliary_antifield", 4, -1, 0, 0),
    ("ghost_antifield", 8, -2, 0, 0),
    ("antighost_antifield", 4, 0, 0, 0),
)
NAMES = ("ghost", *(s[0] for s in FIELDS))

def direct(n):
    cap, want_l, want_gh = 8+n, 4-n, 1-n
    def partitions(i, left, word):
        if i==len(FIELDS):
            if left==0: yield word
            return
        dim=FIELDS[i][1]
        for k in range(left//dim+1):
            yield from partitions(i+1, left-k*dim, (*word,k))

    ans = set()
    for v in partitions(0,cap,()):
        c = want_gh - sum(k*g for k, (_, _, g, _, _) in zip(v,FIELDS))
        half_l = sum(k*l for k, (_, _, _, l, _) in zip(v,FIELDS))
        half_r = sum(k*r for k, (_, _, _, _, r) in zip(v,FIELDS))
        if c >= 0 and half_l >= abs(want_l) and not (half_l-want_l)%2 and not half_r%2:
            ans.add((c, *v))
    return ans

def cartan_character(n):
    # Independent weight bookkeeping using component characters; impose
    # a right singlet by subtracting its weight-2 multiplicity from weight 0.
    # Treat the Lorentz factors as distinguishable for an upper bound.
    cap, want_l, want_gh = 8+n, 4-n, 1-n
    states = {(0, 0, 0, 0, ()): 1}
    for _, d, g, l, r in FIELDS:
        coeff = Counter((ll, rr) for ll in range(-l,l+1,2) for rr in range(-r,r+1,2))
        powers = [Counter({(0,0):1})]
        for _ in range(cap//d):
            row = Counter()
            for (x,y),a in powers[-1].items():
                for (ll,rr),b in coeff.items():
                    row[x+ll,y+rr] += a*b
            powers.append(row)
        out = defaultdict(int)
        for (D,G,L,R,v), a in states.items():
            for k in range((cap-D)//d+1):
                for (ll,rr), b in powers[k].items():
                    out[D+k*d,G+k*g,L+ll,R+rr,(*v,k)] += a*b
        states = out
    multiplicities = defaultdict(int)
    for (d,g,l,r,v),a in states.items():
        c = want_gh-g
        if d==cap and l==want_l and c>=0 and r in (0,2):
            multiplicities[c,*v] += a*(1 if r==0 else -1)
    assert all(a>=0 for a in multiplicities.values())
    return {k for k,a in multiplicities.items() if a}

def packet(v):
    ans={name:k for name,k in zip(NAMES,v) if k}
    return {"jets":ans, "g_order":sum(v)-ans.get("derivative",0)}

def main():
    assert all(d>=-4*g for _,d,g,_,_ in FIELDS)
    assert 4*(5-1)>8+5 and 4>1
    rows = {}
    for n in range(5):
        match = direct(n)
        assert match == cartan_character(n),n
        rows[n] = sorted(map(packet,match),key=lambda x:(x["g_order"],list(x["jets"].items())))
    assert tuple(map(len,rows.values())) == (5,8,7,9,6)
    assert all(all(2<=x["g_order"]<=3 for x in rows[n]) for n in (2,3,4))
    assert max(x["g_order"] for n,v in rows.items() if n for x in v)==4
    assert max(x["g_order"] for x in rows[0])==5
    print(json.dumps({"ordinary_GH_1_total":True,"dual_enumerations_agree":True,
                      "imposes_right_Spin4_singlet_before_statistics":True,
                      "degrees":rows},indent=2))

if __name__=="__main__":
    main()
