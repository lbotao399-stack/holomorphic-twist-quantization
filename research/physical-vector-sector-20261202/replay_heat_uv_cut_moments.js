'use strict';
// Exact rational and logarithmic coefficients of the scaled proper-time cut.
const abs=x=>x<0n?-x:x;
function gcd(a,b) { return b===0n?abs(a):gcd(b,a%b); }
function frac(a,b=1n) { const d=gcd(a,b);return [a/d,b/d]; }
function add([a,b],[c,d]) { return frac(a*d+c*b,b*d); }
function mul([a,b],[c,d]) { return frac(a*c,b*d); }
const fact=k=>k<=1?1n:BigInt(k)*fact(k-1);
function polynomial(alpha) {
  let p=[1n];
  for(const a of alpha) {
    const q=Array(p.length+a).fill(0n);
    for(let i=0;i<p.length;i++) for(let j=0;j<=a;j++)
      q[i+j]+=p[i]*fact(a)/fact(j);
    p=q;
  }
  return p;
}
// The answer is rational + logCoefficient * log((m+1)/m).
// Time of the cut edge is 1 in the first term and 0 in the second.
function cut(alpha,N,beta=0) {
  if(!alpha.length || ![...alpha,N,beta].every(x=>Number.isInteger(x)&&x>=0))
    throw Error('Nonnegative integer powers and at least one ordinary edge are required');
  const m=alpha.length,total=m+alpha.reduce((a,b)=>a+b,0);
  if(N<total || (N===total&&beta>0)) throw Error('Nonconvergent cut weight');
  let r=[0n,1n],l=[0n,1n];
  polynomial(alpha).forEach((c,j)=>{
    const v=N-total+j;
    if(v===0) { l=frac(-c,fact(N-1)); return; }
    const p=BigInt(m+1)**BigInt(v), q=BigInt(m)**BigInt(v);
    const radial=beta>0?frac(1n,p):frac(q-p,p*q);
    r=add(r,mul(frac(c*fact(v-1),fact(N-1)),radial));
  });
  return [r,l];
}
const show=r=>r.map(([n,d])=>d===1n?String(n):n+'/'+d);
const equal=(actual,expected)=>{if(JSON.stringify(show(actual))!==JSON.stringify(expected))
  throw Error(JSON.stringify({actual:show(actual),expected}));};
// Reproduce the three published standard-gauge box weights.
equal(cut([0,0,0],4,1),['1/24','0']);
equal(cut([0,0,0],3),['0','-1/2']);
equal(cut([1,0,0],4),['-1/72','-1/6']);
// Four ordinary propagators with a marked fifth edge.
equal(cut([0,0,0,0],4),['0','-1/6']);
equal(cut([1,0,0,0],5),['-1/480','-1/24']);
equal(cut([2,0,0,0],6),['-49/48000','-1/60']);
equal(cut([1,1,0,0],6),['-49/48000','-1/120']);
equal(cut([0,0,0,0],5,1),['1/120','0']);
equal(cut([1,0,0,0],6,1),['1/500','0']);
equal(cut([0,0,0,0],6,2),['1/3000','0']);
// Multiplication by the sum of the edge times reduces N.
// This identity includes the correctly different time-zero numerator.
for(let m=1;m<=5;m++) for(let a=0;a<=3;a++) for(let beta=0;beta<=2;beta++) {
  const alpha=Array(m).fill(0);
  alpha[0]=a;
  const N=m+a+3;
  let s=cut(alpha,N,beta+1);
  for(let i=0;i<m;i++) {
    const inc=alpha.slice();
    inc[i]++;
    const t=cut(inc,N,beta);
    s=s.map((v,j)=>add(v,t[j]));
  }
  equal(s,show(cut(alpha,N-1,beta)));
}
console.log('10 reference weights and 60 exact time-sum identities');
