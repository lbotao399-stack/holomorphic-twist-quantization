/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
for(const p of [[3,6,-1,2],[1,0,0,0],[8,-2,7,4]])for(const k of [[4,1,9,5],[-7,5,-1,0],p]){
 const kp=k.map((x,i)=>-x-p[i]);
 for(let mu=0;mu<4;mu++)for(const s of [0,1,2,-2]){
  const nv=x=>x[mu]-p[mu], nd=x=>-s*(x[mu]+p[mu]);
  A(nv(k)+nv(kp)===-3*p[mu],"ordinary scalar current");
  A(nd(k)+nd(kp)===-s*p[mu],"auxiliary mixed current");
  if(s===1)A(nv(k)+nd(k)===-2*p[mu],"pointwise cancellation");
 }
}
// Numerically integrate log(min(x,1-x)) by x=exp(-t) on the half interval.
const a=Math.log(2), b=42, n=32768, dt=(b-a)/n;
let sum=0;
for(let j=0;j<=n;j++){
 const t=a+dt*j;
 sum+=(j===0||j===n?1:j%2?4:2)*(-2*t*Math.exp(-t));
}
A(Math.abs(sum*dt/3+1+a)<2e-12,"two-edge proper-time scale");
console.log("PASS: signed vector/auxiliary jets, symmetry, and log proper-time constant");
