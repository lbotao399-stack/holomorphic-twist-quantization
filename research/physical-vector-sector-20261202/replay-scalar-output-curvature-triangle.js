'use strict';
const assert=require('node:assert/strict');
const p=[2,-3,5,7], r=[-6,11,1,-8];
const at=(a,i)=>a[i]||0;
function word(...v) {
  let bits=0, sign=1;
  for(const i of v){
    let u=bits>>(i+1);
    while(u){if(u&1)sign=-sign;u>>=1;}
    bits^=1<<i;
  }
  return [bits,sign];
}
for(const d of [4,5,6,7,8]) for(let mu=0;mu<4;mu++){
  const denp=Array(1<<d).fill(0), denr=denp.slice(), expected=denp.slice();
  const add=(a,j,v)=>{const [bits,s]=word(...v);a[bits]+=s*j;};
  for(let l=0;l<d;l++)for(let n=0;n<d;n++)for(let m=0;m<d;m++){
    const z=(i,j)=>i===j?1:0;
    const W0=-2*z(n,m)*z(l,mu)+z(m,mu)*z(l,n)+z(n,mu)*z(l,m);
    const W1=z(n,m)*p[mu]-2*z(m,mu)*at(p,n)+z(n,mu)*at(p,m);
    const A=W1+2*at(p,l)*W0;
    add(denp,-A,[l,n,l,m]);add(denp,A,[n,l,l,m]);
    for(let j=0;j<d;j++){
      add(denr,at(r,j)*W0,[l,n,j,m]);add(denr,-at(r,j)*W0,[n,l,j,m]);
    }
    const C=2*at(r,l)*W0;
    add(denr,-C,[l,n,l,m]);add(denr,C,[n,l,l,m]);
  }
  // Values are 2*d times the angular mean; axis samples are exact for the reduced quadratic polynomials.
  expected[0]=(2*d*d-18*d+12)*p[mu];
  for(let j=0;j<d;j++)add(expected,(6*d-2)*at(p,j),[mu,j]);
  assert.deepEqual(denp,expected);
  expected.fill(0); expected[0]=(16-8*d)*r[mu];
  for(let j=0;j<d;j++)add(expected,(6*d-14)*at(r,j),[mu,j]);
  assert.deepEqual(denr,expected);
}
console.log('PASS: explicit Clifford chains and tensor first jet; exact checks at d=4..8.');
