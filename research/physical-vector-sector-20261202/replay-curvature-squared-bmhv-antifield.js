"use strict";
const n=8, basis=i=>Array.from({length:n},(_,j)=>i===j?1:0);
const add=(a,b)=>a.map((x,i)=>x+b[i]), sc=(v,a)=>a.map(x=>v*x);
const sq=[1,1,-2];
function m(a,b){const c=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 let f=a[i]*b[j];for(let u=0;u<3;u++)if((i>>u)&1){
  for(let v=0;v<u;v++)if((j>>v)&1)f=-f;
  if((j>>u)&1)f*=sq[u];
 }c[i^j]+=f;}return c;}
const P=basis(1),Q=basis(2),J=basis(4),I=basis(0),PQ=m(P,Q);
const avg=(a,b)=>sc(0.5,add(a,b));
function check(a,b){if(a.some((v,i)=>v!==b[i]))throw Error(JSON.stringify(a)+" != "+JSON.stringify(b));}
function cut(sign){
 const K=sc(.5,add(add(sc(-1,P),Q),sc(sign,J))), A=add(P,K),B=add(Q,sc(-1,K));
 check(m(K,K),sc(0,I));check(m(A,A),sc(0,I));check(m(B,B),sc(0,I));
 const scalar=add(sc(2,m(P,B)),sc(-1,m(A,B)));
 const fermion=add(sc(2,I),m(m(m(B,A),K),A));
 const antifield=add(sc(-2,PQ),m(A,Q));
 return [scalar,fermion,antifield];
}
const a=cut(1),b=cut(-1),[S,F,H]=a.map((v,i)=>avg(v,b[i]));
check(S,PQ);check(F,I);check(H,add(sc(.5,I),sc(-1.5,PQ)));
check(add(add(add(S,F),H),sc(-1,I)),sc(.5,add(I,sc(-1,PQ))));
console.log("PASS: exact signed Clifford triangle-cut diagnostic");
