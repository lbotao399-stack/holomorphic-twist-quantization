"""Compare Lc/E, LL/E and LL/D separately with the full Stage 44 Wick sum."""
from collections import defaultdict,Counter
from chains import ThreeArms,b,c,parameters,I,sp
from check_symbolic import calc,ORDERS


def from_raw(word,channel):
    coeff=defaultdict(Counter)
    calc(word,channel,coeff,separate_cuts=True)
    polynomials=defaultdict(int)
    p,q=parameters('p'),parameters('q')
    momenta=(p,q)
    variables=tuple(p[:4,0])+tuple(q[:4,0])
    trace=sp.Symbol("trace")
    for key,row in coeff.items():
        for (t,h,exp),v in row.items():
            hat=1
            if h:
                assert len(h)==2
                hat=momenta[h[0]][4:,0].dot(momenta[h[1]][4:,0])
            polynomials[key]+=v*trace**t*hat*sp.prod(variables[j] for j in exp)
    return {k:e for k,val in polynomials.items() if (e:=sp.expand(val))}


def main():
    p,q=parameters('p'),parameters('q')
    w=ThreeArms(b,c,[p,q,b+c-p-q])
    left=((1,0,-1,-1),(1,0,-1,0))
    middle=((1,0,-1,0),(1,1,-1,0))
    right=((1,1,-1,0),(1,1,0,0))
    coeff={}
    for kind in ('c',0,1):
        for pos in range(3):
            for rail,f in ((left,(0,(1,2))),(middle,(0,1,2)),(right,((0,1),2))):
                coeff[kind,pos,rail]=w.check_position(f,pos,kind,True)
    for word,ch in [('cff','Lc'),('cff','LL'),('0ff','LL')]:
        actual=from_raw(word,ch)
        if word=='0ff':
            # Reversal swaps the two dotted components. Add before comparing.
            for k,t in from_raw('1ff','LL').items():
                actual[k]=sp.expand(actual.get(k,0)+t)
            actual={k:e for k,e in actual.items() if e}
        expected={}
        for order in ORDERS:
            pos=order.index('A')
            for kind in (('c',) if word=='cff' else (0,1)):
                for rail in (left,middle,right):
                    for i,part in ([(0,'E')] if ch=='Lc' else [(1,'E'),(2,'D')]):
                        key=(order,'cc' if kind=='c' else str(kind),rail,part)
                        # Forward projection at two loops is -1. Stage 44
                        # strips the common i on a physical spinor input.
                        # The raw evaluator records the dimension trace of
                        # the subsequent hatted pairing as a separate power.
                        val=coeff[kind,pos,rail][i]*(-1 if kind=='c' else I)*sp.Symbol('trace')
                        if val:
                            expected[key]=val
        for k in sorted(set(actual)|set(expected)):
            diff=sp.expand(actual.get(k,0)-expected.get(k,0))
            assert diff==0,(k,diff)
        print(word,ch,'coefficient groups by cut',
              dict(sorted(Counter(k[-1] for k in actual).items())),flush=True)


if __name__=='__main__':
    main()
