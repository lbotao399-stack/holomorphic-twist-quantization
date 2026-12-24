"""Closed heat-window integrals of all 36 placements on the first linear curvature-pair graph."""
from pathlib import Path
import gzip,json
import sympy as s
HERE=Path(__file__).resolve().parent
h,z=s.symbols('h z',positive=True);H=s.Rational(1,2)
def rational(a):
    # Weight after integrating z is 2-1/h on [1/2,1] and 1/h on [1,infinity).
    return (2*s.log((1+a)/(H+a))-(s.log(2)-s.log((1+a)/(H+a)))/a+s.log(1+a)/a)
def logarithm():
    def f(x,a):return (x+a)*(s.log(x+a)-1)
    def G(x,a):return s.log(a)*s.log(x)-s.polylog(2,-s.sympify(x)/a)
    return (2*(f(1,3)-f(H,3)-f(1,4)+f(H,4))-
           (G(1,3)-G(H,3)-G(1,4)+G(H,4))-s.polylog(2,-3)+s.polylog(2,-4))

def main():
    row=json.loads(next(iter(gzip.open(HERE/'data/two_letter_gaussian.jsonl.gz','rt'))))
    assert row['graph']==0
    p=s.sympify;g,t,A,B,C=s.symbols('g unused A B C')
    charges=[tuple(map(int,j)) for j in row['route']]
    assert charges==[(1,0),(-1,0),(1,0),(-1,0),(0,1),(-1,-1)]
    T=s.symbols('T',positive=True)
    a,b,c=s.symbols('a b c',positive=True)
    U=a*(b+c)+b*c
    vals={A:(b+c)/(2*U),B:-c/(2*U),C:(a+c)/(2*U)}
    rows={};l=logarithm();j3,j4=map(rational,map(s.Integer,(3,4)))
    for key,(_,moment) in row['entries'].items():
        cut,mark=key.split('/');i=int(cut[1:])
        pol=s.cancel(s.sympify(moment)/(g**4*(t-1)**3)).subs(vals)/U**2
        weight=(1 if mark=='R' else (a if mark in ('L2','L3') else b if mark=='L4' else c))
        # For a marked member of the group of three free a-times the average is (a-cut_time)/3.
        if not pol:res,const=0,0
        elif mark=='R':
            assert s.cancel(pol+12*(b+c)**2/U**4)==0
            if i in (2,3):res,const=0,-2*j4
            else:
                assert i in (4,5)
                # Integral over the four free a-times is a fourth finite difference of -log/6.
                res,const=-1,8*s.log(2)-4*s.log(3)+10*s.log(5)-9*s.log(s.Rational(9,2))-1
        elif mark in ('L2','L3'):
            assert s.cancel(pol-12*(b+c)**2/U**4)==0
            res,const=0,2*(l+j4-j3)
        else:
            x,y=(b,c) if mark=='L4' else (c,b)
            assert s.cancel(pol-(4*(b+c)*(a+b*c/(b+c))+6*y**2)/U**4)==0
            res,const=0,l+(3*j3-4*j4)/2
        rows[key]=[str(res),str(s.expand_log(s.sympify(const),force=True).expand())]
    assert sum(v!=['0','0'] for v in rows.values())==10
    totals=[s.expand(sum(s.sympify(v[j]) for v in rows.values())) for j in (0,1)]
    assert totals[0]==-2
    (HERE/'two_site_periods.json').write_text(json.dumps(dict(graph=1,input='b b',output='b b',external_momenta='zero',
         common='g**4*(unused-1)**3/(16*pi**2)**2',columns=['log(L/epsilon)','edgewise finite part'],entries=rows,
         total=list(map(str,totals))),indent=2)+'\n')
    print('first graph',totals,flush=True)
if __name__=='__main__':main()
