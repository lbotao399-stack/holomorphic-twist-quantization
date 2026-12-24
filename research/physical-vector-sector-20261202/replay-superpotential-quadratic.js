/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
for(const p of [[1,2,3,4],[3,-7,2,8],[1,0,0,0]])for(const k of [[2,4,7,9],[-2,6,3,-9],[0,0,0,0]]){
 const l=k.map((x,i)=>x+p[i]);
 for(const h of [0,1,3,12]){
  const twiceContact=dot(k,k)+dot(l,l)+2*h;
  const twiceLoop=-2*dot(k,l);
  A(twiceContact+twiceLoop===dot(p,p)+2*h,"auxiliary plus fermion");
 }
}
const loop=[[2,3,-5],[-7,3,4],[4,-2,-2]];
for(const [ei,ej,ek] of loop){
 for(const r of [1,7,12]){
   const T=(ej+ek)*r, Y=2*r;
   A(2*T===-ei*Y,"charge sum with symmetric internal flavors");
   A(ej*r+ek*r===T,"two oriented Majorana weights");
 }
}
// Exact normalized simplex moments from a separate monomial integration rule:
// integral x1^a x2^b over x1+x2<=1 is a! b!/(a+b+2)!.
const f=n=>n>1?n*f(n-1):1;
const mom=(a,b)=>[2*f(a)*f(b),f(a+b+2)];
for(const [a,b] of [[1,0],[0,1]]){
 const [n,d]=mom(a,b); A(3*n===d && 3*(d-n)===2*d,"spectator simplex means");
}
// Simpson is exact for the quadratic Feynman parameter polynomial.
let s=0, N=12;
for(let j=0;j<=N;j++)s+=(j===0||j===N?1:j%2?4:2)*j*(N-j);
A(6*s===3*N**3,"hat tadpole Feynman parameter moment");
console.log("PASS: contact plus fermion numerator and charged-route identity");
