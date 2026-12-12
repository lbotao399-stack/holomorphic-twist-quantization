/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);}, near=(a,b,m)=>A(Math.abs(a-b)<1e-11,m);
const add=(a,b)=>a.map((x,i)=>x+b[i]),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), times=(a,n)=>a.map(x=>x*n);
for(const p of [[1,2,4,9],[2,0,0,0],[3,5,6,7]])for(const q of [[3,7,5,2],[0,4,3,0],[-3,4,2,7]])for(const k of [[8,1,0,2],[3,7,4,6]]){
 const a=add(k,p), b=add(q,times(k,-1));
 const K=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>-dot(a,b)*+(i===j)+b[i]*a[j]));
 const form=(x,z)=>x.reduce((s,v,i)=>s+v*dot(K[i],z),0);
 A(form(a,q)===0 && form(p,b)===0,"separate mark transversality");
 A(form(add(k,times(p,-1)),add(k,q))===-4*form(p,q),"two scalar current reduction");
 A(2*dot(a,b)===dot(add(p,q),add(p,q))-dot(a,a)-dot(b,b),"seagull cancellation");
 const A0=add(times(p,.5),times(q,.125)), B0=add(times(p,.5),times(q,.875));
 near(dot(A0,B0)*dot(p,q)-dot(p,B0)*dot(A0,q),.0625*(dot(p,q)**2-dot(p,p)*dot(q,q)),"finite Gram coefficient");
}
const n=8192;
function simpson(f){let s=0;for(let j=0;j<=n;j++)s+=(j===0||j===n?1:j%2?4:2)*f(j/n);return s/(3*n);}
near(.5*simpson(x=>1-x/2),3/8,"profiled seagull slope");
for(const eta of [.01,.001]){
 const d=4-2*eta, A4=4*(1-1/d);
 A(Math.abs((3-A4)/eta-.5)<eta,"exchange BMHV evanescent coefficient");
 near((1.5-(d-1)/2)/eta,1,"seagull BMHV finite coefficient");
}
console.log("PASS: nonzero-transfer transverse mark, seagull and exchange residues, profiled contact");
