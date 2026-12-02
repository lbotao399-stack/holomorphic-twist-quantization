'use strict';
(function check(assert){
const delta=(i,j)=>Number(i===j);
for(let d=4;d<=8;d++)for(let j=0;j<2;j++){
 const pp=[5,0,0,0,0,0,0,0].slice(0,d), k=[2,-7,3,5,-4,2,-11,17].slice(0,d), mu=j;
 const square=v=>v.reduce((s,x)=>s+x*x,0), kp=pp[0]*k[0], p2=square(pp), k2=square(k);
 let w2=0;
 for(let m=0;m<d;m++)for(let n=0;n<d;n++){
   const w=delta(m,n)*(pp[mu]-2*k[mu])+delta(n,mu)*(k[m]-2*pp[m])+delta(mu,m)*(pp[n]+k[n]);w2+=w*w;
 }
 const fp=k[mu]*(k[mu]-pp[mu]), majorana=2*(2*fp-k2+kp);
 const twoNumerator=-w2+2*fp+2*majorana;
 const explicit= j===1 ? (16-4*d)*k[mu]**2-6*(k2-kp)-5*p2 :
 (16-4*d)*k[0]**2+(4*d-10)*kp-6*k2-(d-1)*p2;
 assert.equal(twoNumerator,explicit);
}
})(require('node:assert/strict'));
console.log('PASS: transverse and longitudinal full-d numerator sums (d=4 through 8).');
