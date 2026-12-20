"""All additional V_+ root fields at g^3. Leave their colours open."""

from itertools import product
from graphs import graphs
from contractions import reduce_graph, route, spin_sum, hat_data

def count(word,ch,extra):
    seen=0
    for ts,lines,assign,ext,den,part in graphs(word,ch,extra=extra):
        if any(t.name=='mix_hat' for t in ts):
            continue
        ts,lines,assign,cl=reduce_graph(ts,lines,assign,ext)
        mom,cls,kind=route(ts,lines,assign)
        seen+=1
        for pol in range(2 if ch=='LV' else 1):
            for (im,mon,hats),x in spin_sum(ts,lines,assign,ext,mom,pol).items():
                hs=hat_data(ts,lines,assign,mom,cl,hats)
                assert sum(len(a)>=3 for a in hs['words'])<=1
                assert any(len(a)%2 for a in hs['words']), (word,ch,extra,part,ts[0].name,mon,hats)
    return seen

def main():
    total=0
    for word,channels in [('cff',('Lc','LL')),('fff',('LV','cA','LA')),
                          ('0ff',('LL',)),('1ff',('LL',))]:
        for ch in channels:
            row=[]
            for n in (1,2,3):
                row.append(sum(count(word,ch,extra) for extra in product((0,1),repeat=n)))
            total+=sum(row)
            print(word,ch,'1,2,3 extra plus vectors, after bivalent contraction',row,'surviving 0')
    print("total contractions",total)
    assert total>10000

if __name__=='__main__':
    main()
