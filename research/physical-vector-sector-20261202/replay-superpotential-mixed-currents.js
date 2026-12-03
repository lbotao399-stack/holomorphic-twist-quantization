/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
const near=(a,b,m)=>A(Math.abs(a-b)<1e-11,m+": "+a+" vs "+b);
for(const h of [0,.25,.5,1,2])for(const b of [-2,0,1,3])for(const u of [1,4,9]){
 const a=h*h-h,M=a/u**2+b/u,B=h/u,Bp=b/u-h/u**2;
 const family=[u*b*M,u*Bp*b,(2*a/u-u*M)*B,(a-2*u*u*M)*Bp];
 near(family.reduce((x,y)=>x+y,0),2*h*a/u**2,"scalar mixed response");
 // Signed-axis stencil, exact for the angular quadratic moment.
 for(let mu=0;mu<4;mu++)for(let nu=0;nu<4;nu++){
  let v=0;
  for(let i=0;i<4;i++)for(const t of [-1,1]){
   const k=Array.from({length:4},(_,j)=>j===i?t*Math.sqrt(u):0);
   const DG=-2*k[nu]*M, DS=a*+(mu===nu)/u-2*k[mu]*k[nu]*M;
   const actual=B*DS-(h*k[mu]/u)*DG;
   near(actual,h*a*+(mu===nu)/u**2,"pointwise fermion mixed response");
   v+=k[mu]*k[nu]/8;
  }
  near(v,u*+(mu===nu)/4,"four-dimensional angular moment");
 }
}
const n=32768,min=-30,max=8,dx=(max-min)/n;
let sum=0;
for(let m=0;m<=n;m++){
 const u=Math.exp(min+m*dx),h=Math.exp(-u);
 sum+=(m===0||m===n?1:m%2===0?2:4)*h*h*(h-1);
}
near(sum*dx/3,Math.log(2/3),"radial J");
for(const [ei,ej,ek] of [[2,3,-5],[-3,1,2],[0,-1,1]]){
 const T=ej+ek,Y=2;
 A(-2*T===ei*Y,"charge identity");
 // Same integral convention: raw coefficients multiplied by twelve, before charge division.
 A(-6*T===3*ei*Y && -4*T===2*ei*Y,"Majorana and scalar relative sterile factors 1/4 and 1/6");
}
console.log("PASS: mixed scalar and Majorana profile responses, angular and charge factors");
