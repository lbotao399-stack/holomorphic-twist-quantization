"use strict";
const assert=(b,m)=>{if(!b)throw Error(m)};
const I=(k=1)=>new Map([[0,k]]);
const G=i=>new Map([[1<<i,1]]);
const lin=(...s)=>{let r=new Map();for(const x of s)for(const [i,v] of x){const a=(r.get(i)||0)+v;if(a)r.set(i,a);else r.delete(i)}return r};
const sc=(a,n)=>new Map([...a].filter(([_,v])=>n*v).map(([i,v])=>[i,n*v]));
const prod=(a,b)=>{let r=new Map();for(const [i,v] of a)for(const [j,w] of b){let n=0;for(let x=0;x<12;x++)if(i&(1<<x))for(let y=0;y<x;y++)if(j&(1<<y))n++;
const k=i^j, d=(r.get(k)||0)+v*w*((n%2)?-1:1);if(d)r.set(k,d);else r.delete(k)}
return r;};
const m=(...x)=>x.reduce(prod,I());
const c=(a,b)=>lin(m(a,b),sc(m(b,a),-1));
const eq=(a,b,msg)=>assert(lin(a,sc(b,-1)).size===0,msg);
let num=0;
for(let n=1;n<=3;n++)for(let mu=0;mu<4;mu++)for(let ix=0;ix<4;ix++)for(let iy=0;iy<4;iy++)for(let il=0;il<4;il++){
 const H=G(4),B=G(mu),X=G(ix),Y=G(iy),L=G(il);
 let full=new Map();
 for(let z=0;z<4+n;z++){
  const N=G(z);
  const E2=z<4?c(sc(H,-1),N):c(lin(L,sc(H,-1)),N);
  // Full source multiplied by 2. Average the sign of the hatted loop vector.
  const Em2=z<4?c(H,N):c(lin(L,H),N);
  full=lin(full,m(E2,lin(X,H),B,lin(Y,H),N),m(Em2,lin(X,sc(H,-1)),B,lin(Y,sc(H,-1)),N));
 }
 const pred=lin(sc(m(L,X,B,Y),-n),sc(m(L,B),n),
   I(4*(+(ix===mu)+ +(iy===mu))),sc(lin(m(B,Y),m(X,B)),n-1));
 eq(full,sc(pred,4),"even numerator");num++;
}
let coeff=0;
for(let mu=0;mu<4;mu++)for(let axis=0;axis<4;axis++)for(const which of ["p","q"]){
 const B=G(mu),p=which==="p"?G(axis):new Map(),q=which==="q"?G(axis):new Map(),r=lin(p,q);
 // A3=3 mean shift, C3=3(mean shift−p), D3=3(r−mean shift).
 const A3=lin(p,r),C3=lin(A3,sc(p,-3)),D3=lin(sc(r,3),sc(A3,-1));
 let w=new Map();
 for(let alpha=0;alpha<4;alpha++){
  const U=G(alpha);
  w=lin(w,m(D3,U,B,U),sc(m(U,U,B,C3),-1),sc(m(U,A3,B,U),-1));
 }
 const u3=A3.get(1<<mu)||0, pm=p.get(1<<mu)||0,qm=q.get(1<<mu)||0;
 // After radial integration the barred-average basis sum enters with coefficient 1.
 // Divide the shift numerators by 3 and the simplex volume by 2 at the end.
 const six=lin(w,I(-4*(2*u3-3*pm)),m(B,C3),m(A3,B));
 eq(six,lin(sc(m(B,p),3),I(-12*pm-18*qm)),"local momentum tensor");coeff++;
}
const eps=(a,b,c)=>a===b||b===c||a===c?0:((b-a+3)%3===1?1:-1);
const T=(b,a,d)=>eps(a,b,d);
let colours=0;
for(let b=0;b<3;b++)for(let d=0;d<3;d++){
 let route=0,trace=0;
 for(let a=0;a<3;a++)for(let A=0;A<3;A++){
  route+=T(b,a,A)*T(a,A,d);trace+=T(b,a,A)*T(d,A,a);
 }
 assert(route===-trace,"real-adjoint color sign");colours++;
}
console.log({evenNumerators:num,localCoefficients:coeff,independentColorFixtures:colours,status:"all pass"});
