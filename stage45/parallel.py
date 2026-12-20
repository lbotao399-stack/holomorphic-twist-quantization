"""One W vertex, one M(psi_- dual) bar_phi^n, n+1 parallel lines.
Superpotential, external p, hbar and 1/(16 pi^2) per loop are left outside.
"""
from lines import s,seg,t,q2
from math import factorial,comb

def integral(k,power,offset):
    # Integrate (offset+x1+...+xk)^(-power) over the unit cube.
    assert power>k
    return s.Rational(factorial(power-k-1),factorial(power-1))*sum(
        (-1)**i*comb(k,i)/s.Integer(offset+i)**(power-k) for i in range(k+1))

def main():
    d,M,G,K,P,B,R=next(seg('chiral'))
    ip=s.I*s.sqrt(2)
    # The three root-to-bulk line substitutions. Check full rows before
    # extracting the four allowed unbarred species at the potential.
    Mrow=lambda A: (M[:,10].T*A[:,:4]).applyfunc(s.expand)
    assert Mrow(K)==s.Matrix([[ip,0,0,0]])
    assert Mrow(P)==s.Matrix([[0,0,-q2,0]])
    assert Mrow(R)==Mrow(B)==s.zeros(1,4)
    assert K[4,:4]==s.zeros(1,4)
    assert P[4,:4]==s.Matrix([[1-t,0,0,0]])
    assert B[4,:4]==s.Matrix([[0,0,-ip*q2/2,0]]).applyfunc(s.expand)
    assert R[4,:4]==s.Matrix([[1,0,0,0]])
    print("coefficients of (-p^2)^n, W derivatives, heat units and first-segment weights stripped")
    for n in range(1,13):
        A=integral(n,n+2,1)/factorial(n)
        C=integral(n-1,n+2,2)/factorial(n)
        assert A==s.harmonic(n+1)/(factorial(n)*factorial(n+1)*(n+1))
        # R has the minus sign from crossing the uncontracted psi_+.
        # B crosses psi_+ after K has contracted the odd root.
        ordinary=P[4,0]**(n-1)
        r=-n*ordinary*R[4,0]*s.cancel(Mrow(P)[2]/q2)*C
        b=-n*ordinary*Mrow(K)[0]*s.cancel(B[4,2]/q2)*(A+C)
        row=Mrow(K)[0]*A*ordinary*P[4,0]
        assert s.expand(row.diff(t)-ip*(b+r))==0
        assert s.expand(row.diff(t)-ip*b)!=0
        assert s.expand(row.diff(t)-ip*r)!=0
        assert s.integrate(r+b,(t,0,1))==-A
        if n<=5:
            print(n,"ordinary / i sqrt2",A,"R",s.cancel(r/ordinary),
                  "K with B",s.cancel(b/ordinary),"sum",s.cancel((r+b)/ordinary))
        if n==2:
            assert A==s.Rational(11,216) and C==s.Rational(19,1296)
    print("identity, two deletion controls and endpoint integral through 12 loops")
    # Physical input bar_phi^{n+1}, R only. Different Taylor order!
    for n in range(1,13):
        v=integral(n,n+1,1)/factorial(n-1)
        assert s.cancel((n+1)*v)==s.Rational(1,factorial(n)*factorial(n-1))
    print("physical scalar input: integrated u_n = 1/((n+1)! (n-1)!) through 12 loops")

if __name__=='__main__':
    main()
