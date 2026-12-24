"""Audit local physical BMHV antighost packets and their vector-antifield partner.

Run: python replay-bmhv-bb-antighost.py /path/to/pinned-stage25
"""
from pathlib import Path
import runpy,itertools,json
import numpy as np
A=runpy.run_path(str(Path(__file__).with_name('replay-bmhv-xi2-auxiliary-antifield.py')))
B,M=A['B'],A['M']; gg=A['gg']; gh=M.ghost_gluon(); mix=M.mixing()
B.PARITY.update({'J':0,'W':1});B.HAS_AXIS.update({'J':False,'W':True})
ordinary=M.product(M.f_part('A'),M.f_part('B'),'bb')
marked=B.Vertex('marked',[t for v in [M.product(M.E_f('A'),M.f_part('B'),'left'),M.product(M.f_part('A'),M.E_f('B'),'right')] for t in v.terms],0)
w=B.Vertex('vector_antifield',[
 B.Term([B.Slot('W','x'),B.Slot('V','y'),B.Slot('c','z')],-M.g*np.eye(4),
     colour=[('x','y','z')],name='vector_antifield_Vc')],1)
def lad(j):
 return B.Vertex('dotted_antifield',[
  B.Term([B.Slot('J','a'),B.Slot('c','b'),B.Slot('L','c')],-M.g*np.eye(4)[j],
     bilinears=[('c',2,[])],colour=[('a','b','c')],name=f'gauge_dotted_antifield_{j}')],1)
def evaluate(src, exterior, order, depth, sequences, expected):
    ext=[(f,i,"CDE"[i]) for i,f in enumerate(exterior)]
    attachment_count=0
    table=[]
    for seq in sorted({s for q in sequences for s in itertools.permutations(q)},
                      key=lambda seq:tuple(v.name for v in seq)):
        r=A["evaluate"](src,seq,ext,order,depth)
        assert not r["nonzero_tensor_residue_components"]
        assert not r["counts"].get("nonzero_attachments",0)
        count=r["counts"].get("candidate_attachments",0)
        if count:
            table.append({"sequence":[v.name for v in seq],"attachments":count})
        attachment_count+=count
    assert attachment_count==expected
    return {"g_order":order+(src is bulk_defect),"attachments":expected,"sequence_rows":table}


bulk_defect=M.delta0()
R=A['R']
def raw_amplitudes(src,field,degree,parameter):
 ext=[(field,0,"C"),("c",1,"D")]
 eng=R["Parameters"](2,degree) if parameter else B.Engine(2,degree)
 ring=R["ParamRing"](M.Model,eng)
 if not parameter: ring.evaluate=lambda *args:R["attach"](ring,*args)
 ring.run(src,(gh,),ext,order=1)
 return A["read_attachment"](ring.store)
def normal_label(label):
 return label[0][1:], tuple(sorted(("paired" if x in ('cb0','W0') else x,j) for x,j in label[1]))
def positive_pairing_control():
 w_candidates=[raw_amplitudes(w,"W",1,p) for p in (False,True)]
 cb_candidates=[raw_amplitudes(gh,"cb",2,p) for p in (False,True)]
 assert w_candidates[0]==w_candidates[1] and cb_candidates[0]==cb_candidates[1]
 want={}
 for (label,color,powers,n,comp),v in w_candidates[0].items():
  assert n==0 and len(comp)==1
  i=comp[0]
  shift=tuple(a+int(j==i) for j,a in enumerate(powers))
  want[normal_label(label),color,shift,n,()]=M.CV.I*v
 got={(normal_label(lab),col,p,n,j):v for (lab,col,p,n,j),v in cb_candidates[0].items() if ("cb0",0) in lab[1]}
 assert got and want==got,(want,got)
 return len(got)



def main():
    res={
        "integrated_bulk_t2_antighost":evaluate(bulk_defect,("cb","L","L"),2,0,[(mix,gh,gg)],384),
        "source_t2_antighost_operator_cut":evaluate(marked,("cb","L","L"),3,0,
                                                    [(mix,gh),(mix,gh,gg),(mix,gh,gg,gg)],512),
        "source_t2_antighost_bulk_mark":evaluate(ordinary,("cb","L","L"),3,0,
                                                 [(bulk_defect,mix,gh,gg)],384),
    }
    for j in (2,3):
        res[f"source_t3_antighost_dotted_{j}"]=evaluate(marked,("cb","J"),2,1,
                                                       [(gh,lad(j),mix,mix)],32)
        res[f"source_t3_vector_antifield_dotted_{j}"]=evaluate(marked,("W","J"),2,0,
                                                              [(w,lad(j),mix,mix)],32)
    assert sum(x["attachments"] for x in res.values())==1408
    control=positive_pairing_control()
    print(json.dumps({"all_physical_residues_zero":True,"physical_attachments":1408,
                      "nonzero_one_loop_pairing_control_components":control,"packets":res},indent=2))


if __name__=="__main__":
    main()
