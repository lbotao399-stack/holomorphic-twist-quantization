/* Exact integer Clifford checks for the ordered Euclidean vector box. */
"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
function trace(word) {
  let sign=1; const stack=[];
  for(const index of word){
    const prior=stack.indexOf(index);
    if(prior<0)stack.push(index);
    else {if((stack.length-1-prior)%2)sign=-sign;stack.splice(prior,1);}
  }
  return stack.length?0:4*sign;
}
let tensors=0;
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++){
  const v=[a,b,c,d], A=+(a===b&&c===d), B=+(a===c&&b===d), C=+(a===d&&b===c);
  const orderedTrace=(after)=>trace(v.flatMap((x,i)=>[x,...after(i)]));
  const T=trace(v); let M=0,K=0;
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let q=0;q<4;q++)
    M+=orderedTrace(k=>k===i||k===j?[q]:[]);
  for(let q=0;q<4;q++)for(let r=0;r<4;r++)
    for(const t of [[q,q,r,r],[q,r,q,r],[q,r,r,q]])K+=orderedTrace(i=>[t[i]]);
  assert(T===4*(A-B+C),"four gamma trace");
  assert(K===32*(A+C)-64*B,"barred log-residue tensor (multiply T_2 by 4)");
  assert(-2*T+M===-24*(A+C)+40*B,"hat local tensor (multiply by 12)");
  const wick5=(slots)=>trace([...v.flatMap((x,i)=>[x,slots[i]]),0,1,2,3]);
  let K5=0;
  for(let q=0;q<4;q++)for(let r=0;r<4;r++)
    for(const t of [[q,q,r,r],[q,r,q,r],[q,r,r,q]])K5+=wick5(t);
  assert(K5===0,"chiral parity-odd rank-four logarithmic tensor");
  tensors++;
}
const cycles=[[0,1,2,3],[0,1,3,2],[0,2,1,3],[0,2,3,1],[0,3,1,2],[0,3,2,1]];
const eq=(a,b)=>+(a===b);
let r3=0,cartanR3=0,cartanHat3=0;
let axial12= -2*trace([0,0,0,0]);
for(let i=0;i<4;i++) for(let k=i+1;k<4;k++){
  let m=0;for(let q=0;q<4;q++)m+=trace([0,0,0,0].flatMap((z,at)=>at===i||at===k?[z,q]:[z]));
  axial12+=((k-i)%2===1?-1:1)*m;
}
assert(axial12===56,"general-Majorana diagonal axial color control");
for(const p of cycles){
  const [a,b,c,d]=p.map(i=>[0,0,1,1][i]);
  const A=eq(a,b)*eq(c,d), B=eq(a,c)*eq(b,d), C=eq(a,d)*eq(b,c);
  r3+=(A+C)*(4*(A+C)-8*B);
  cartanR3+=4*(A+C)-8*B;
  cartanHat3+=-6*(A+C)+10*B;
}
assert(r3===16,"SU(2) labeled residue");
assert(cartanR3===0&&cartanHat3===-4,"Cartan cyclic local matching");
console.log(JSON.stringify({tensors,cyclicOrders:cycles.length,status:"all pass"}));
