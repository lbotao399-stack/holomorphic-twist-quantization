#!/usr/bin/env python3
"""Cross-check the archived four-factor packet against a resumable lower journal."""
from collections import Counter,defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import lcm
import argparse,json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=load("check-open-derivative-g5-mixed-lower-integer")

def main():
    p=argparse.ArgumentParser()
    for f in ("packet","journal","dest"):p.add_argument(f,type=Path)
    a=p.parse_args()
    packet=json.loads(a.packet.read_bytes())
    observed={}
    data=a.journal.read_bytes()
    if not data.endswith(b"\n"):data=data[:data.rfind(b"\n")+1]
    for line in data.splitlines():
        sig,row=json.loads(line)
        key=tuple(row[:4])
        assert key not in observed
        observed[key]=row
    expected={tuple(row[:4]):row for row in packet["raw"]}
    assert len(expected)==84
    overlap=set(expected)&set(observed)
    assert overlap
    for k in overlap:
        assert expected[k]==observed[k],k
    mm,pv,_=L.L.X.P.R.settings(5)
    raw={}
    counts=Counter()
    for ch in ("antighost","vector-antifield"):
        jobs={(ch,j,w,"barred") for w in L.expected_words(ch) for j in range(1,5) if ch!="antighost" or mm[j]@pv[j]!=0}
        counts[ch]=len(jobs&observed.keys())
        # Check every full journal channel immediately, even before the
        # remainder has graduated from the resumable journal.
        if not jobs<=observed.keys():continue
        checks=defaultdict(dict)
        den=1
        for _,j,w,h,n,rs in [observed[k] for k in sorted(jobs)]:
            if not L.L.admissible(5,ch,w):assert n==0 and not rs
            for r,ts in rs:
                r=tuple(map(tuple,r))
                for e,hr,t,z in ts:
                    assert hr==t==0
                    pair=L.J.parts(z)
                    den=lcm(den,*(v.denominator for v in pair))
                    checks[j,w,r][tuple(e)]=pair
        checks={k:{e:tuple(int(x*den) for x in v) for e,v in g.items()} for k,g in checks.items()}
        for (j,w,r),g in checks.items():
            seq,src=w.split("/")
            s,q=L.J.orient(r,g)
            assert checks[j,seq[::-1]+"/"+src,s]==q
            L.check(r,g,ch)
            count,rank=L.geom(r)
            assert count==1 and rank==len(r)-1
        raw[ch]={"full_job_census":len(jobs),"routed_exact_checks":len(checks),"dyadic_denominator":den}
    r={"prefix_sha256":sha256(data).hexdigest(),"journal_job_count":len(observed),
       "four_factor_packet_matched_rows":len(overlap),"complete_four_factor_match":len(overlap)==len(expected),
       "seen_channels":dict(counts),"completed_channel_checks":raw}
    a.dest.write_text(json.dumps(r,indent=2)+"\n")
    print(r,flush=True)

if __name__=="__main__":main()
