"""Transport on the fhat fhat word and its classical variation, two-field output.

Input polynomials are the finite Wick sums across the sigma family. Attach the
manuscript's local external-line contraction to these polynomials, and check the
two transport equations coefficient by coefficient, in independent momenta.
"""
from pathlib import Path
import json
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage34/gauge_family"))
import sigma_engine as se
import holo_exact as hx
import analysis_sigma as data
import opbasis as basis
from op_sigma import OpModes, MODES

def main():
    md=OpModes(MODES)
    S=md.S
    M=hx.HoloSolver(md,["p1","p2"])
    D=json.loads((se.OUT/"opsig_b_b_matter.json").read_text())
    P=json.loads((se.OUT/"s0sig_b_b_matter_cut.json").read_text())
    report={}
    for part in data.PARTS:
        get=lambda entries:data.parse(md,entries,part=part)
        contributions={}
        for cls in ("D","I"):
            contributions[cls]=(get(D[f"delta_cut_finite[{cls}]"]),get(P[f"delta_s1P_cut_finite[{cls}]"]))
        d=S.clean(S.add(*(row[0] for row in contributions.values())))
        e=S.clean(S.add(*(row[1] for row in contributions.values())))
        assert not S.clean(S.add(M.M(d),e))
        primitive,cls,ok=M.primitive(e)
        assert ok and not cls
        up=basis.symmetrize(md,primitive)
        assert not S.clean(S.sub(M.M(up),e))
        u,cls,ok=M.primitive(S.clean(S.add(d,up)))
        assert ok
        u=basis.symmetrize(md,u)
        # A possible cohomology component of U(s0 O) is fixed by the first equation.
        up=S.clean(S.sub(up,cls))
        assert not S.clean(S.sub(S.sub(M.M(u),up),d))
        assert not S.clean(S.sub(M.M(up),e))
        report[part]=dict(U_word=se.show(md,u),U_variation=se.show(md,up),
                          closed_component=se.show(md,cls),
                          cut={k:[se.show(md,z) for z in v] for k,v in contributions.items()})
        print(part,'cut',len(d),len(e),'primitives',len(u),len(up),'class',len(cls),flush=True)
    (HERE/"covariant_transport.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    main()
