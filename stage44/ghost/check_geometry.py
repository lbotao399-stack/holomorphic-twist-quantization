"""Jacobi coordinates, full five-parameter Jacobian and proper triangles."""
from sympy import Matrix, symbols, cancel, eye, zeros
from check_symbolic import ORDERS,planar

def main():
    for r in ORDERS:
        j,k,l=r
        tree=((('C',j,'x1'),('x1',k,'x2'),('x2',l,'D')),())
        assert {s:planar(tree,s) for s in ORDERS if planar(tree,s)}=={
            r:(('CD',-1),),r[::-1]:(('DC',1),)}
    print("forward open trace matrix -I6, reverse +I6 in reversed order")
    x,z,y,w,tau=symbols("x z y w tau")
    a=1-x-z
    v=1-y-w
    m=(1-x)*w+y*z
    resist=Matrix([tau/y,tau/m,tau/a,tau*(x*w-z*y)/(y*m),tau*(z*v-w*a)/(m*a)])
    t0,t1,t2,u1,u2=resist
    b,c=eye(2)[:,0],eye(2)[:,1]
    q0=x*b+y*c
    q1=z*b+w*c
    q2=a*b+v*c
    assert (q0*t0+(q0-b)*u1-q1*t1).applyfunc(cancel)==zeros(2,1)
    assert (q1*t1+(q0+q1-b)*u2-q2*t2).applyfunc(cancel)==zeros(2,1)
    # Factor common denominators one row at a time to keep the determinant small.
    U=cancel((t0+t1+u1)*(t1+t2+u2)-t1**2)
    assert cancel(U-tau**2/(y*m*a))==0
    J=resist.jacobian(Matrix([tau,x,z,y,w]))
    scale=Matrix.diag(y**2,m**2,a**2,(y*m)**2,(m*a)**2)
    num=(scale*J).applyfunc(cancel)
    jac=cancel(num.det(method="domain-ge")/scale.det())
    sign=cancel(jac*tau**2/U**3)
    assert sign in (-1,1)
    print("four Kirchhoff equations, U=tau^2/(y nu_1 alpha_2), det(J)*tau^2/U^3",sign)
    # Contract the two permissible internal hats on each triangle.
    h0,h1,h2=w*a,y*a,y*z
    assert cancel((h0+h1).subs(z,1-x))==0
    assert cancel((h1+h2).subs(y,0))==0
    assert cancel((h0+h1)/(w+y)-a)==0 and cancel((h1+h2)/y-(1-x))==0
    print("proper left triangle has alpha_2, right triangle beta_0: both zero after outer shift")

if __name__=='__main__':
    main()
