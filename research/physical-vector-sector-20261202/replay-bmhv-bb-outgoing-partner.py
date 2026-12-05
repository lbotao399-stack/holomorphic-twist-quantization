"""Audit the common projected classical outgoing partner of contracted BMHV bb.

Run: python replay-bmhv-bb-outgoing-partner.py /path/to/pinned-stage25
"""
import collections
import json
import runpy
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import model as M
import bmhv as B
def from_curvature():
    f,h=M.f_part("A")
    Q=M.QV_bar_spinor()
    linear=Q.T@f.tensor
    first=np.einsum('mn,mi->ni',h.tensor,Q)
    second=np.einsum('mn,ni->mi',h.tensor,Q)
    return [linear,second-first]
def from_eom():
    t=np.array([(M.C4@g)[M.CV.L_MINUS,:] for g in M.GAM])
    return [1j*t.T,M.g*t]
A=runpy.run_path(str(Path(__file__).with_name('replay-bmhv-xi2-auxiliary-antifield.py')))
R=A['R']
B.PARITY['D']=0
def variation(col,tensors):
 lin,nl=tensors
 return [B.Term([B.Slot('L','z')],lin,mom_slots=[0],bilinears=[('c',0,[])],
                colour=[('d','z',col)],name='barred_linear'),
         B.Term([B.Slot('V','y'),B.Slot('L','z')],nl,bilinears=[('c',1,[])],
                colour=[(col,'y','z')],name='barred_connection',order=1)]
def partner(tensors):
 def spectator(c):
  return M.f_part(c)+[B.Term([B.Slot('D','z')],np.array(1.+0j),
              colour=[('d','z',c)],name='minus_antifield')]
 return B.Vertex('ordinary_barred_partner',M.product(variation('A',tensors),spectator('B'),'left').terms+
   M.product(spectator('A'),variation('B',tensors),'right').terms,0)
def pole(src,seq,xt,method,degree):
 engine=R["Parameters"](len(xt),degree) if method else B.Engine(len(xt),degree)
 ring=R["ParamRing"](M.Model,engine)
 if not method: ring.evaluate=lambda *args:R["attach"](ring,*args)
 ring.run(src,seq,xt,order=2)
 return A["read_attachment"](ring.store)
def main():
    # Curvature side: substitute the independent rigid vector variation
    # in each slot. EOM side: vary the quadratic Majorana action, then
    # read the same spin row in its ordinary connection.
    curv,eom=from_curvature(),from_eom()
    for left,right in zip(curv,eom):
        assert np.array_equal(left,-right)
        assert np.count_nonzero(left)==4
    p,q=partner(curv),partner(eom)
    assert len(p.terms)==len(q.terms)==12
    for u,v in zip(p.terms,q.terms):
        assert (u.name,u.order,u.mom_slots,u.hat_mom,u.bilinears,u.colour)==(
                v.name,v.order,v.mom_slots,v.hat_mom,v.bilinears,v.colour)
        assert [(s.f,s.col,s.label,s.hat) for s in u.slots]==[(s.f,s.col,s.label,s.hat) for s in v.slots]
        assert np.array_equal(u.tensor,-v.tensor)
    gg,vg=M.gaugino_gluon(),M.three_gluon()
    out={}
    for field,degree in [("V",2),("D",1)]:
        ext=(("L",0,"C"),(field,1,"D"))
        for seq in [(gg,),(vg,),(gg,vg),(vg,gg),(gg,gg)]:
            left=[pole(p,seq,ext,r,degree) for r in (False,True)]
            right=[pole(q,seq,ext,r,degree) for r in (False,True)]
            assert left[0]==left[1] and right[0]==right[1]
            assert {key:-v for key,v in left[0].items()}==right[0]
            desc=("gaugino_vector" if field=="V" else "gaugino_minus_antifield")
            out[desc+":"+":".join(v.name for v in seq)]=dict(
                sorted(collections.Counter(key[3] for key in left[0]).items()))
    assert sum(sum(counts.values()) for counts in out.values())==1304
    assert sum(counts.get(0,0) for counts in out.values())==472
    print(json.dumps({"opposite_barred_source_tensors":12,
                      "all_nonzero_residue_entries_pair_with_opposite_sign":True,
                      "one_side_counts_by_hat_power":out},indent=2))


if __name__=="__main__":
    main()
