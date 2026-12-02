"use strict";
const assert=(x,m)=>{if(!x)throw Error(m);};
const I=[0,1,2], T=(b,a,e)=>a===b||a===e||b===e?0:(b-a)*(a-e)*(e-b)/2;
for(const b of I)for(const c of I)for(const e of I){
 let trace=0, F=0, U=0;
 for(const h of I)for(const f of I)for(const j of I){
  trace+=T(b,h,f)*T(c,f,j)*T(e,j,h);
  F+=T(h,e,f)*T(c,f,j)*T(b,h,j);
  U+=T(h,e,f)*T(c,h,j)*T(b,j,f);
 }
 assert(F===-trace&&U===-trace,"bulk Schur color");
 assert(-T(b,e,c)===trace&&T(c,b,e)===-trace,"incoming signs at C_A=2");
}
function cliff(word){
 let mask=0,sign=1;
 for(const i of word){for(let m=mask>>>(i+1);m;m&=m-1)sign=-sign;mask^=1<<i;}
 return mask===3?sign:0;
}
for(let d=4;d<=9;d++){
 const i=[...Array(d).keys()];let F=0,U=0;
 for(const k of i){
  F+=-cliff([0,k,1,k])+cliff([1,k,0,k]);
  if(k===1)U+=cliff([0,k]);if(k===0)U-=cliff([1,k]);
 }
 assert(F===2*(d-2)&&U===2,"bulk angular d="+d);
 assert(d+2+F+U===3*d,"three-edge numerator");
}
const coeff=[0,0,0];for(const a of [[-3,3,0],[0,4,0],[0,-13,6],[3,0,0]])for(const i of [0,1,2])coeff[i]+=a[i];
assert(String(coeff)==="0,-6,6","ordinary sewing, doubled coefficients");
console.log("Bulk-color, incoming-color, angular and local sewing checks passed.");
