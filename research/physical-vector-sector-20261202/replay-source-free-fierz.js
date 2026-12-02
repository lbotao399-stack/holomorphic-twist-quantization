"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const axes=[0,1,2,3];
const prod=word=>{let bits=0,sign=1;for(const x of word){for(let t=bits>>>(x+1);t;t&=t-1)sign=-sign;bits^=1<<x;}return [bits,sign];};
const rk=([b,c],rho)=>b===(1<<rho)?c:0;
const Kr=(word,r)=>rk(prod(word),r);
const eq=(a,b)=>+(a===b);
let n=0;
for(const mu of axes)for(const nu of axes)for(const rho of axes)for(const a of axes){
 const vec=(i,j)=>[i===a?1:0,j===a?1:0];
 for(const lane of [0,1]){
  const z=lane===0?[2,-1,-1]:[1,1,-2];
  let v=0;for(const j of axes)v+=z[0]*Kr([a,mu,j,nu,j],rho)+z[1]*Kr([j,mu,a,nu,j],rho)+z[2]*Kr([j,mu,j,nu,a],rho);
  const target=(lane===0?eq(a,mu)*eq(nu,rho)-2*eq(a,nu)*eq(mu,rho)+eq(mu,nu)*eq(a,rho):
   2*eq(a,mu)*eq(nu,rho)-eq(a,nu)*eq(mu,rho)-eq(mu,nu)*eq(a,rho));
  assert(v===-4*target,"triangle first-jet sign");n++;
 }
}
function gammaWordWithA(mu,nu,ro,r,slots){
 return Kr([slots[0],mu,slots[1],nu,slots[2],ro,slots[3]],r);
}
for(const mu of axes)for(const nu of axes)for(const ro of axes)for(const r of axes){
 let y=0;
 for(const i of axes)for(const j of axes) y+=gammaWordWithA(mu,nu,ro,r,[i,i,j,j])+gammaWordWithA(mu,nu,ro,r,[i,j,i,j])+gammaWordWithA(mu,nu,ro,r,[i,j,j,i]);
 const t=eq(mu,nu)*eq(ro,r)+eq(nu,ro)*eq(mu,r)-2*eq(mu,ro)*eq(nu,r);
 assert(y===8*t,"box fourth-moment sign");n++;
}
for(const mu of axes)for(const p of axes)for(const rho of axes){
 const sum=axes.reduce((v,k)=>v+Kr([k,mu,k],rho),0);
 assert(-sum-2*Kr([p,mu,p],rho)===4*(eq(mu,rho)-eq(mu,p)*eq(p,rho)),"bubble pole");n++;
}
const I=[0,1,2], T=(b,a,e)=>a===b||a===e||b===e?0:(b-a)*(a-e)*(e-b)/2;
const Tr=(b,c,f,e)=>I.reduce((s,i)=>s+I.reduce((v,j)=>v+I.reduce((w,k)=>w+I.reduce((z,l)=>z+T(b,i,j)*T(c,j,k)*T(f,k,l)*T(e,l,i),0),0),0),0);
for(const b of I)for(const c of I)for(const f of I)for(const e of I){
 const x=Tr(b,c,f,e)+Tr(c,b,f,e)-2*Tr(b,f,c,e);
 const C=I.reduce((s,h)=>s+T(c,f,h)*T(b,h,e)+T(b,f,h)*T(c,h,e),0);
 assert(x===-C,"SU(2) color comparison");n++;
}
assert(Tr(0,0,1,1)===1&&Tr(0,1,0,1)===0,"fixed SU(2) polarization");
function ringWick(N){
 const size=2*N, P=Array.from({length:size},()=>Array(size).fill(0));
 let factor=1;for(let i=0;i<N;i++){let a=2*i+1,b=(2*i+2)%size;P[a][b]=i+2;P[b][a]=-(i+2);factor*=i+2;}
 function pf(q){
  if(q.length===0)return 1;let x=0;
  for(let j=1;j<q.length;j++)x+=(-1)**(j+1)*P[q[0]][q[j]]*pf(q.filter((_,i)=>i!==0&&i!==j));
  return x;
 }
 assert(pf([...P.keys()])===-factor,"Majorana Wick sign "+N);n++;
}
[2,3,4].forEach(ringWick);
console.log(n+" exact Clifford, color and Majorana checks passed.");
