"""Contract the short triangle at fixed spectator-loop momentum, then contract the outer bubble.

This factors the numerator before either Gaussian. The lower cut is the
ordinary s1 when the marked line is outside and the marked u1 otherwise.
Compare with the long-time face of the original five-propagator integral.
"""
from functools import lru_cache
from pathlib import Path
import sys,json
import sympy as s
from fan_integrals import HERE,q,g,t,spin_metric
from fan_window import angular,z
sys.path.insert(0,str(HERE.parent/'stage24'))
import oneloop_int as oi
r=tuple(s.symbols('r0:4'));k=tuple(s.symbols('k0:4'))
rvec=s.Matrix(r);p1=s.Matrix([1,0,0,0]);p2=s.Matrix([0,1,0,0]);metric=spin_metric.inv()
def pairing(pol,variables):
    return -s.diff(pol,variables[0],variables[3])+s.diff(pol,variables[1],variables[2])

def lower(num,outer,cut,mark):
    if cut in outer:return None
    if outer==(0,3):
        ksub,rsub=rvec,s.Matrix(k);ids=(1,2,4);d=[s.zeros(4,1),p1+p2-rvec,p1-rvec];p=p1
    else:
        ksub,rsub=s.Matrix(k),p1+p2-rvec-s.Matrix(k);ids=(0,1,3);d=[s.zeros(4,1),p1+p2-rvec,p1];p=p2
    num=s.expand(num.xreplace(dict(zip((*q[0],*q[1]),(*ksub,*rsub)))))
    C=ids.index(cut);tm=s.symbols('v0:3');inv=s.Symbol('inv')
    beta=sum((ti*v for ti,v in zip(tm,d)),s.zeros(4,1))
    eta=(inv*(beta.T*metric*beta)[0]-sum(ti*(v.T*metric*v)[0] for ti,v in zip(tm,d)))
    saddle=dict(zip(k,inv*beta));h=inv*pairing(num,k).xreplace(saddle)
    if mark in outer:
        pol=inv**2*(num.xreplace(saddle)+h*eta)
        family='s1'
    else:
        pol=inv**2*h*(tm[ids.index(mark)] if mark!=cut else 1)
        family='u1'
    result=0
    for (a,b,c,m),cf in s.Poly(pol,*tm,inv).terms():
        if not cf:continue
        ex=(a,b,c);free=tuple(j for i,j in enumerate(ex) if i!=C)
        v,l=oi.F_param(1,free,m)
        if not ex[C] and mark!=cut:
            v0,l0=oi.F_param(0,free,m);assert l==l0
            v=v-v0-l*s.log(s.Rational(3,2))
        else:assert not l
        result+=v*cf
    result=s.expand(result)
    angular_pol=pairing(result,r)*(z if mark==outer[0] else 1-z) if family=='s1' else result
    density=s.expand_log(s.expand(angular_pol.xreplace(dict(zip(r,(1-z)*p)))),force=True).expand()
    return dict(insertion=family,triangle=list(ids),external_polynomial=str(result),bubble_density=str(density)),density

def main():
    nums=json.load((HERE/'fan_numerators.json').open())
    windows=json.load((HERE/'fan_window.json').open());data={}
    for key,num in nums.items():
        c,m=key.split('/');cut=int(c[1]);mark=cut if m=='R' else int(m[1])
        n=s.cancel(s.sympify(num)/(s.I*g**3*(t-1)));sub=[];total=s.S.Zero
        for outer,k in [((0,3),'long_pair_03'),((2,4),'long_pair_24')]:
            pair=lower(n,outer,cut,mark)
            predicted=s.sympify(windows[key][k],locals={'z':z})
            if pair is None:
                assert predicted==0
                continue
            row,density=pair;assert s.simplify(density-predicted)==0,(key,outer,density,predicted)
            total+=density;sub.append(row)
        l=s.expand(s.integrate(total,(z,0,1)));f=s.expand(angular(total,'max')+angular(total,'min'))
        assert s.simplify(l-s.sympify(windows[key]['log_T']))==0
        assert s.simplify(f-s.sympify(windows[key]['homogeneous_outer_constant']))==0
        data[key]=dict(forests=sub,log_after_dressings='0',dressing_constant=str(f),finite_after_dressings=windows[key]['after_outer_face'])
        print(key,[a['insertion'] for a in sub],l,flush=True)
    (HERE/'fan_dressings.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
