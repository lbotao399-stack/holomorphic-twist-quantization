"use strict";
const one=[1,0,0,0,0,0,0,0], P=[0,2,0,0,0,0,0,0], Q=[0,0,3,0,0,0,0,0];
const add=(...v)=>one.map((_,i)=>v.reduce((s,w)=>s+w[i],0));
const mul=(t,a)=>a.map(v=>t*v);
const eq=(a,b,tag)=>{if(a.some((v,i)=>v!==b[i]))throw Error(tag)};
function cl(a,b,sq){
 const c=Array(8).fill(0);
 for(let i=0;i<8;i++)for(let j=0;j<8;j++){
  let z=a[i]*b[j];
  for(let u=0;u<3;u++)if(i&(1<<u)){
   for(let w=0;w<u;w++)if(j&(1<<w))z=-z;
   if(j&(1<<u))z*=sq[u];
  }
  c[i^j]+=z;
 }
 return c;
}
for(const h of [1,2,3,-2]){
 const M=(a,...bs)=>bs.reduce((p,b)=>cl(p,b,[1,1,h]),a);
 const P2=M(P,P)[0],PQ=M(P,Q),z=(M(P,Q)[0]+M(Q,P)[0])/2;
 for(let i=-5;i<=5;i++)for(let j=-4;j<=4;j++)for(let r=-3;r<=3;r++){
  const K=[0,i,j,0,r,0,0,0], A=add(K,P), B=add(Q,mul(-1,K));
  const u=M(K,K)[0],x=M(K,P)[0],y=M(K,Q)[0],c=z+y-x-u;
  const scalar=mul(4*(c*z-(z-x)*(z+y)),one);
  const anti=add(mul(-2*c,PQ),mul(2*(z-x),M(A,Q)));
  const NS=add(mul(2*c,M(P,B)),mul(-2*(z-x),M(A,B)));
  const NF=add(mul(-4*c*(u+x),one),M(B,A,K,A));
  const fermion=M(P,add(mul(2*c,K),M(B,K,A)));
  const seagull=mul(3*u*c,one);
  const sum=add(scalar,anti,NS,NF,fermion,seagull);
  eq(sum,mul(u,add(mul(z-x-y,one),M(add(P,Q),K),mul(-1,PQ))),"generic pinching");
 }
}
const P1=mul(.5,P),Q1=mul(1/3,Q);
const M=(a,...bs)=>bs.reduce((p,b)=>cl(p,b,[1,1,-2]),a);
const pq=M(P1,Q1),J=[0,0,0,0,1,0,0,0];
const cut=s=>{const k=mul(.5,add(mul(-1,P1),Q1,mul(s,J)));return M(P1,add(mul(2,k),M(add(Q1,mul(-1,k)),k,add(P1,k))));};
eq(mul(.5,add(cut(1),cut(-1))),mul(.5,add(mul(-1,one),pq)),"prior negative control");
console.log("PASS: 2,772 exact generic Clifford pinching checks and prior cut");
