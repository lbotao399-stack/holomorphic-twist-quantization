'use strict';
const assert = require('node:assert/strict');
// Clifford basis: index is the bit mask of an ordered product of distinct gamma matrices.
function times(a,b) {
  let s=1;
  for(let bit=1;bit<=a;bit*=2) if(a&bit)
    for(let j=1;j<bit;j*=2) if(b&j) s=-s;
  return [a^b,s];
}
function comm(a,b) {
  const [c,s]=times(1<<a,1<<b), [,t]=times(1<<b,1<<a);
  return [c,s-t];
}
for (const n of [4,6]) for(let mu=0;mu<4;mu++) {
  const p=[7,-3,5,2,0,0].slice(0,n), k=[13,8,-5,3,11,9].slice(0,n);
  const got=Array(1<<n).fill(0), exp=got.slice();
  for(let m=0;m<n;m++) for(let r=0;r<n;r++) {
    const w=(m===r ? p[mu]-2*k[mu]:0)+(r===mu ? k[m]-2*p[m]:0)+(mu===m ? p[r]+k[r]:0);
    const [blade,s]=comm(m,r);
    got[blade]+=s*w;
  }
  for(let m=0;m<n;m++){const [blade,s]=comm(mu,m);exp[blade]+=3*s*p[m];}
  assert.deepEqual(got,exp);
  // B0: projection-free identity BP = [B,P]/2 + p_mu.
  const bp=Array(1<<n).fill(0), dec=bp.slice();
  for(let m=0;m<n;m++) {const [b,s]=times(1<<mu,1<<m);bp[b]+=s*p[m];}
  for(let m=0;m<n;m++) {const [b,s]=comm(mu,m);dec[b]+=s*p[m]/2;}
  dec[0]+=p[mu];assert.deepEqual(bp,dec);
}
const ix=[0,1,2], f=(a,b,c)=>((b-a)*(c-a)*(c-b))/2;
const T=(b,a,d)=>-f(a,b,d);
for(const a of ix) for(const b of ix) {
  let tr=0,A0=0,B0=0;
  for(const c of ix) for(const e of ix) {
    tr+=T(b,c,e)*T(a,e,c);
    A0+=T(c,a,e)*f(c,e,b);
    B0+=T(c,e,a)*T(b,c,e);
  }
  assert.equal(A0,tr);assert.equal(B0,-tr);
}
console.log('PASS: full Clifford and SU(2) color factors; no first-jet hat dimension factor in A0');
