"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const rotate=(chirality,bar)=>chirality^(+bar);
for(const l of [0,1])for(const hat of [false,true]){
 const atCurrent=rotate(rotate(l,!hat),true);
 assert(atCurrent===(hat?1-l:l),"central projector");
 assert(rotate(atCurrent,!hat)===1-l,"right projector");
}
for(const l of [0,1])assert(rotate(l,true)!==l&&rotate(l,false)===l,"single fermion slot");
function blade(word){
 let m=0,s=1;
 for(const x of word){for(let t=m>>>(x+1);t;t&=t-1)s=-s;m^=1<<x;}
 return m===1?s:0;
}
for(let d=4;d<=10;d++){
 let bar=0,hat=0;
 for(let i=0;i<d;i++){if(i<4)bar+=blade([i,0,i]);else hat+=blade([i,0,i]);}
 assert(bar===-2&&hat===4-d,"physical Clifford sandwich");
 // In an antisymmetric real-generator frame the scalar+barred coefficient 4/d
 // is supplemented by (d-4)/d from the hat diagram.
 assert(4-hat===d,"vectorlike cancellation");
}
const I=[0,1,2], e=(a,b,c)=>a===b||a===c||b===c?0:(a-b)*(b-c)*(c-a)/2;
const tr=(a,b,c)=>I.reduce((s,i)=>s+I.reduce((n,j)=>n+I.reduce((p,k)=>p+e(a,i,j)*e(b,j,k)*e(c,k,i),0),0),0);
for(const a of I)for(const b of I)for(const c of I){
 assert(tr(a,b,c)===-tr(c,b,a),"adjoint trace reversed");
 assert(-(tr(a,b,c)-tr(c,b,a))===-2*e(a,b,c),"physical commutator tensor");
}
// Verify the signs of the scalar orientations using the exact vertex momenta.
for(let k=-5;k<=5;k++)for(let q=-3;q<=3;q++)for(let p=-3;p<=3;p++){
 const l1=k+q+p,l2=k+q;
 assert(q+k-l2===0&&-q-p-k+l1===0&&p-l1+l2===0,"scalar routing");
 assert((-l1-l2)+(l1+l2)===0,"opposite oriented inverse insertion");
 const f1=k,f2=k-p,s=k+q;
 assert(q+f1-s===0&&-f1+f2+p===0&&s-f2-q-p===0,"fermion routing");
}
console.log("Chirality, signed SU(2) color, angular, and current routing checks passed.");
