"""Direct physical gaugino insertion. Do not replace the input by a ghost."""
from collections import Counter
from calculate import assemble,combined,planar,add,Fr
from check_forest import jets,FIN,fan_moment
from check_symbolic import ORDERS

def main():
    data=jets(2)
    rows=Counter()

    for d in (0,1):
        stats,weights,raw=assemble(str(d)+'ff','LL',0,data)
        reduced=combined(raw,(0,3,4))
        assert all(key==FIN for ck,jet,key in reduced)
        print("dotted component",d,"contractions",sum(stats[k,'all'] for k in ('E','D')),
              "nonzero open entries",len(reduced),"poles and logarithms",0,flush=True)
        for (ck,jet,key),x in reduced.items():
            for inputs in ORDERS:
                for output,col in planar(ck,inputs):
                    swap=int(output=='DC')
                    p=tuple(sorted(2*inputs.index('ABE'[j//2])+((j%2)^swap) for j in jet))
                    add(rows,(inputs,d^swap,p),Fr((-1)**swap*col,2)*x)
    for inputs in ORDERS:
        for d in (0,1):
            for jet in data:
                p=tuple(sorted(2*inputs.index('ABE'[j//2])+(j%2) for j in jet))
                q=(*p,2*inputs.index('A')+d)
                powers=tuple((q.count(2*j),q.count(2*j+1)) for j in range(3))
                assert rows[inputs,d,p]==fan_moment(powers)/2,(inputs,d,p,rows[inputs,d,p])
        print(inputs,"undifferentiated, coefficient of i",rows[inputs,0,()],rows[inputs,1,()])
    assert len(rows)==len(ORDERS)*len(data)*2
    print(len(rows),"rational gaugino coefficients agree with the differentiated integral")

if __name__=='__main__':
    main()
