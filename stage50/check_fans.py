"""Test signs and mixed compositions of the actual differentiated vertices."""
from fans import (F,jet,jets,act,square,linear,ordered,opposite,
                  product,put,defaultdict)
def main():
    slots=[jet(x) for x in sorted(opposite)]
    for x in slots:
        row=defaultdict(F)
        for v,w in ordered((x,),0).items():put(row,v,w/2)
        assert {v:w for v,w in row.items() if w}=={
            v:w for v,w in jets.rhs[x[0]].items() if len(v)==2}
        assert not square(1,(x,))
        defect=linear(1,act(0,(x,)),0)
        if x[0] in ("b1","b2"):
            assert defect
            print("unrestored square",x[0],len(defect),"terms, restored 0")
    for L in (1,2):
        for w in product(slots,repeat=2):
            assert not square(L,w)
        print("all ordered length-two squares at order",L,"passed")
    for word in (("b1","b1","b1"),("b1","b2","n"),("b1","c1","b2")):
        w=tuple(jet(t) for t in word)
        for L in (1,2,3):
            assert not square(L,w)
            print("mixed",word,"L",L,"output terms",len(act(L,w)),"square 0")
    for w in ((jet("b1",0,1),jet("n",1)),(jet("b1",1),jet("c1",0),jet("b2"))):
        for L in (1,2):
            assert not square(L,w)
        for i in (0,1):
            x=jets.d(i,{w:1})
            assert linear(1,x)==jets.d(i,act(1,w))
    print("derivative composition and translation passed")
    for L,pick,expect in (
       (1,(jet("b1",1),jet("c1",0,0,0)),F(1)),
       (2,(jet("b1",0,1,1),jet("c1",0,0,0,0)),F(1,60)),
       (3,(jet("b1",0,1,1,1),jet("c1",0,0,0,0,0,0)),F(-19,6300))):
        out=act(L,(jet("b1"),)*(L+1),0)
        print("fan L",L,"terms",len(out),"row",pick,"=",out.get(pick))
        assert out and out[pick]==expect
if __name__=="__main__":main()
