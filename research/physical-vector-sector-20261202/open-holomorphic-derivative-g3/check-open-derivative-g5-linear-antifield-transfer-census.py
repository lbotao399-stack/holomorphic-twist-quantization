#!/usr/bin/env python3
"""Determine possible true-full-transfer supports of the linear antifield words."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
R=load("replay-open-derivative-g5-ordinary-gaugino-antifield")
T=load("check-open-derivative-g5-transfer-master-labels")

def main():
    p=ArgumentParser()
    p.add_argument("journal",type=Path)
    p.add_argument("support",type=Path)
    p.add_argument("dest",type=Path)
    a=p.parse_args()
    done={tuple(r[:5]) for s,r in map(json.loads,a.journal.read_text().splitlines())}
    low,high=R.jobs(5,False),R.jobs(5,True)
    assert len(low)==118 and len(high)==10 and not set(low)&set(high)
    source={}
    for j in low+high:
        g,f,power,w,mode=j
        ch,kind=f.split("/")
        v=R.V.W.G.P.F.relative_sources(ch=="source-minus")[kind]
        terms=[t for t in v.terms if t.order==power and len(t.slots)==power+2]
        # Some words have no terms at that coupling degree. They cannot
        # produce a transfer channel. For the remaining ones exactly two
        # source legs join the loop, leaving the following exterior count.
        source[j]=None if not terms else power
    five=[j for j in low if len(j[3])+1==5]
    assert set(source[j] for j in five)=={0,1}
    assert all(j in done for j in five if source[j]==0)
    assert all(source[j]==0 for j in high)
    assert all(source[j] is None or source[j]>=1 for j in low+high if j[1].startswith("source-minus/"))
    docs=json.loads(a.support.read_text())
    marked=[k for f in ('box','triangle') for k in docs[f]['true_only']['literal_partial_coefficients']]
    cat=T.census(T.PRIMARY)['scalar_labels']
    assert set(marked)<=set(cat[3]['true_only'])|set(cat[4]['true_only'])
    d={
        'scope':'Structural support only. Allowed words can still vanish by color or Lorentz contractions.',
        'original_five_denominator_words':len(five),
        'five_denominator_words_with_source_attached_exterior_leg':sum(source[j]>0 for j in five),
        'five_denominator_words_already_complete_in_checked_journal':sum(j in done for j in five),
        'five_denominator_words_without_source_exterior_already_complete':sum(source[j]==0 for j in five),
        'five_denominator_words_still_pending':sum(j not in done for j in five),
        'original_six_denominator_words':len(high),
        'six_denominator_words_without_source_exterior':sum(source[j]==0 for j in high),
        'six_denominator_words_by_action_antifield_spin':dict(sorted(Counter(j[1].split('/')[0] for j in high).items())),
        'current_true_transfer_box_and_triangle_label_count':len(marked),
        'proof':'A route difference in a single anchored cycle cannot include any legs at the source vertex. A proper-subset norm alias is separate.'}
    a.dest.write_text(json.dumps(d,indent=2)+"\n")
    print(d,flush=True)

if __name__=='__main__':main()
