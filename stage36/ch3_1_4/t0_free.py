"""Check 0: free d-dimensional matter action invariance under the author's O(xi) continuation (Delta_SUSY has no
quadratic part), and the same for the barred-only continuation (cmodel), as control."""
import sys, json
import majmodel as MJ
import mmodel as MM
out = {}
for susy4 in (False, True):
    V = MJ.build(susy4=susy4, with_w=True)
    res = MM.canonical_two_point(V["D2_terms"])
    mx = max(res.values()) if res else 0.0
    out["susy4" if susy4 else "author_d"] = dict(n_terms=len(V["D2_terms"]), max_two_point=mx,
                                                 nonzero={str(k): v for k, v in res.items() if v > 1e-12})
    print("susy4" if susy4 else "author d-dim", "quadratic Delta_SUSY terms:", len(V["D2_terms"]), "max |sum| =", mx)
    for k, v in res.items():
        if v > 1e-12:
            print("    nonzero:", k, v)
json.dump(out, open("out/t0_free.json", "w"), indent=1)
