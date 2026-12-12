/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
const add=(x,y)=>x.map((v,i)=>v+y[i]), neg=x=>x.map(v=>-v);
const dot=(x,y)=>x.reduce((a,v,i)=>a+v*y[i],0);
const sl=x=>Array.from({length:16},(_,i)=>[1,2,4,8].includes(i)?x[[1,2,4,8].indexOf(i)]:0);
function mul(a,b){let z=Array(16).fill(0);
 for(let i=0;i<16;i++)for(let j=0;j<16;j++){
  let s=1;for(let m=0;m<4;m++)if(i&(1<<m))for(let n=0;n<m;n++)if(j&(1<<n))s=-s;
  z[i^j]+=s*a[i]*b[j];}return z;
}
const eq=(a,b,m)=>A(a.every((v,i)=>v===b[i]),m);
for(const q of [[1,3,4,7],[-2,4,2,7],[0,0,0,0]])for(const r of [[2,0,7,1],[2,2,3,-9],[0,0,0,0]])for(const l of [[8,0,3,2],[-2,3,4,5]]){
 const m=add(l,q), n=add(l,neg(r));
 const v=add(add(q,q),l), w=add(add(r,r),neg(l));
 for(const hat of [0,7,15]){
  const vv=dot(v,w)-hat, vd=-dot(v,l)-hat, dv=dot(w,l)-hat, dd=-dot(l,l)-hat;
  const scalar=vv+vd+dv+dd;
  A(scalar===-4*(dot(m,n)+hat),"signed auxiliary four orientations");
  const fermion=add(mul(sl(m),sl(n)),mul(sl(n),sl(l))).map(x=>-2*x);
  fermion[0]-=scalar;
  const eom=mul(sl(n),sl(q)).map(x=>2*x); eom[0]+=4*hat;
  eq(fermion,eom,"generic Clifford difference");
  const anti=mul(sl(n),sl(q)).map(x=>-2*x);
  eq(add(fermion,anti),Array.from({length:16},(_,i)=>i===0?4*hat:0),"independent barred antifield EOM cancellation");
  if(hat && !dot(q,q))A(fermion[0]!==0,"hatted numerator negative control");
 }
}
for(const eta of [.02,.001]){
 const shift=-4*(4/(4-2*eta)-1)/eta;
 A(Math.abs(shift+2)<2*eta,"dimension-dependent angular residue");
}
console.log("PASS: four orientations, ordered Clifford reduction, and finite BMHV residue");
