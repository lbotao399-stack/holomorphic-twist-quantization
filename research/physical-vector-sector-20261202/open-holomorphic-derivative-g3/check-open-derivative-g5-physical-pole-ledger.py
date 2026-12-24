#!/usr/bin/env python3
"""Check separate literal input, bulk, action, and outgoing pole data."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import sympy as S

def main():
    p=ArgumentParser()
    for k in ('directory','ward','action','output'):p.add_argument(k,type=Path)
    gauge=p.add_mutually_exclusive_group()
    gauge.add_argument('--full-gauge',type=Path)
    gauge.add_argument('--gauge-uv-only',type=Path)
    p.add_argument('--full-rigid',type=Path,help='Use the specified full rigid replay and verify its already-recorded hash')
    p.add_argument('--bulk4-packet-summary',type=Path,help='Remaining valence-five spectator slot 4')
    a=p.parse_args()
    d=json.loads(a.ward.read_text())
    hashes=d['source_sha256']; used={}
    def read(name,slot=None):
        q=Path(name)
        if not q.is_absolute() and q.parent==Path('.'):
            q=a.directory/q
        r=q.read_bytes()
        actual=sha256(r).hexdigest()
        assert hashes[q.name if slot is None else slot]==actual,q
        used[q.name]=actual
        return json.loads(r)
    def lit(x):return list(map(S.sympify,[x['literal_pole'],x['literal_explicit_hat_finite']]))
    incoming=[lit(read('g5-verified-partial-ward-plus-p0-five-and-04.json','incoming')),
              lit(read('g5-nonlinear-word-02-rigid-summary.json','pair02')['total'])]
    for code in ('01-rigid','12','13','23','24','34'):
        x=read(f'g5-nonlinear-word-{code}-summary.json')
        l=lit(x['total'])
        assert l==[0,0]
        incoming.append(l)
    for name,ch in [('rigid-plus-six','rigid-plus'),('rigid-minus-six','rigid-minus'),('power-one-five','finite_channel_total')]:
        q=read(f'g5-antifield-{name}-analytic.json')['results'][ch]
        assert [S.sympify(q[k]) for k in ('signed_pole','signed_explicit_hat_finite')]==[0,0]
    P,H=(S.expand(sum(z)) for z in zip(*incoming))
    b,h=lit(read('g5-bulk-lower-summary.json','bulk'))
    assert lit(read('g5-bulk-middle-summary.json','bulk_middle'))==[0,0]
    for name in ('g5-bulk-upper-partial-repeated.json','g5-bulk-upper-spectator-three-check.json'):
        assert all(lit(r)==[0,0] for r in read(name)['packets'])
    if a.bulk4_packet_summary:
        rows=read(a.bulk4_packet_summary.name)['packets']
        assert {(r['channel'],r['spectator']) for r in rows}=={('Euler','4'),('rigid','4')}
        assert all(lit(r)==[0,0] for r in rows)
    f=read(a.full_rigid if a.full_rigid else 'g5-outgoing-rigid-full-summary.json','rigid_outgoing')
    assert f['family']=='rigid' and max(x[0] for x in f['candidate_live_words'])==5
    R,HR=map(S.sympify,(f['pole'],f['explicit_hat_finite']))
    action_data=json.loads(a.action.read_text())
    C=S.sympify(action_data['literal_action_pole'])
    assert action_data['two_point_and_cubic_bulk_poles_match']
    assert C==-b
    assert action_data['literal_finite_restoring_direct_bracket']=='0'
    G,HG=map(S.sympify,[0,0])
    measured=False
    if a.full_gauge:
        q=read(a.full_gauge,'gauge_outgoing')
        assert q['family']=='gauge' and {v[0] for v in q['candidate_live_words']}=={3,4,5,6}
        measured=True
    else:q=read('g5-outgoing-gauge-low-summary.json','gauge_outgoing')
    G,HG=map(S.sympify,[q['pole'],q['explicit_hat_finite']])
    ordinary=S.expand(P-R-G+b)
    assert ordinary==S.sympify(d['literal_pole'])
    assert S.expand(H-HR-HG+h)==S.sympify(d['literal_explicit_hat_finite'])
    gauge_status='measured_full' if measured else 'measured_low_only'
    if a.gauge_uv_only:
        uq=a.gauge_uv_only.read_bytes()
        uv=json.loads(uq)
        words=uv['words']
        assert len({(tuple(w),o,n) for w,o,n,*_ in words})==uv['high_words']==40
        high=[S.expand(-sum(S.sympify(row[i]) for row in words)/4) for i in (3,4)]
        assert high==[S.sympify(uv[k]) for k in ('literal_high_pole','literal_high_explicit_hat_finite')]
        uv_gauge=[S.expand(z+u) for z,u in zip(high,(G,HG))]
        assert uv_gauge==[S.sympify(uv[k]) for k in ('literal_full_pole','literal_full_explicit_hat_finite')]
        G,HG=uv_gauge
        ordinary=S.expand(P-R-G+b)
        used[a.gauge_uv_only.name]=sha256(uq).hexdigest()
        gauge_status='measured_full_uv_only'
    out={'input_pole':str(P),'input_hat_finite':str(H),
         'bulk_pole':str(b),'bulk_hat_finite':str(h),'action_ct_pole':str(C),
         'ordinary_rigid_outgoing_pole':str(R),'ordinary_gauge_outgoing_pole':str(G),
         'ordinary_gauge_outgoing_status':gauge_status,
         'ordinary_ward_pole':str(ordinary),
         'ordinary_ward_explicit_hat_finite':str(S.expand(H-HR-HG+h)),
         'gauge_full_pole_required_for_zero_ordinary_ward_pole_not_inferred_amplitude':str(S.expand(P+b-R)),
         'checked_source_sha256':used}
    # For full data, the local pole bracket is independently assembled from
    # the negative of the incoming unsubtracted source pole, direct action
    # counterterm, and the computed outgoing unsubtracted source pole.
    if (measured or a.gauge_uv_only) and a.bulk4_packet_summary:
        ct=S.expand(-P+C+R+G)
        assert ct+ordinary==0
        eps,c=S.symbols('epsilon MSbar_constant')
        alpha,beta,gamma=S.symbols('a_input a_action a_outgoing')
        full=(-P*(1-2*eps*alpha)+C*(1-2*eps*beta)+(R+G)*(1-2*eps*gamma))*(1/eps+c)
        finite=S.expand(S.limit(full-ct/eps,eps,0))
        assert S.expand(finite-(c*ct+2*(alpha*P-beta*C-gamma*(R+G))))==0
        out.update(literal_strict_barred_counterterm_pole=str(ct),
                   literal_strict_barred_MSbar_constant_coefficient=str(ct),
                   literal_independent_scalar_lift_response=str(finite),
                   zero_ordinary_pole=ordinary==0)
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k!='checked_source_sha256'},flush=True)
if __name__=='__main__':
    main()
