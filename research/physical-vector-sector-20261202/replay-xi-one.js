"use strict";
const assert=(x,m)=>{if(!x)throw Error(m);};
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const Q=(a,b=1)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return b<0n?[-a/g,-b/g]:[a/g,b/g];};
const add=([a,b],[c,d])=>Q(a*d+c*b,b*d);
const mul=([a,b],[c,d])=>Q(a*c,b*d);
const eq=([a,b],[c,d])=>a*d===c*b;
const pow=(x,n)=>n<0?Q(1,BigInt(x)**BigInt(-n)):Q(BigInt(x)**BigInt(n));
const neg=x=>mul(Q(-1),x);
const zero=()=>[Q(0),Q(0),Q(0)]; // 1, log 2, log 3.
const plus=(a,b)=>a.map((x,i)=>add(x,b[i]));
const scale=(a,b)=>a.map(x=>mul(x,b));
function integerPowerIntegral(n,l,h) {
  const z=zero();
  if(n!==-1){z[0]=mul(Q(1,n+1),add(pow(h,n+1),neg(pow(l,n+1))));return z;}
  if(h>1)z[h-1]=Q(1);
  if(l>1)z[l-1]=add(z[l-1],Q(-1));
  return z;
}
const choose=(n,k)=>{let a=1;for(let i=0;i<k;i++)a=a*(n-i)/(i+1);return a;};
function J(i,j) {
  let total=zero();
  const base=-2-i-j;
  // First line in the square: U from 1 to 2; 1+v from 1 to U.
  total=plus(integerPowerIntegral(base+i+1,1,2),scale(integerPowerIntegral(base,1,2),Q(-1)));
  // Second: U from 2 to 3; 1+v from U-1 to 2.
  total=plus(total,scale(integerPowerIntegral(base,2,3),Q(2**(i+1))));
  for(let k=0;k<=i+1;k++)
    total=plus(total,scale(integerPowerIntegral(base+k,2,3),Q(-choose(i+1,k)*(-1)**(i+1-k))));
  return scale(total,Q(1,i+1));
}
const rows=[
  [0,0,Q(0),Q(2),Q(-1)],
  [0,1,Q(1,6),Q(0),Q(0)],
  [0,2,Q(11,108),Q(0),Q(0)],
  [1,0,Q(1,12),Q(1),Q(-1,2)],
  [1,1,Q(29,216),Q(0),Q(0)],
  [2,0,Q(19,216),Q(2,3),Q(-1,3)]
];
for(const [i,j,...expect] of rows)assert(J(i,j).every((x,k)=>eq(x,expect[k])),"exact heat moment "+i+","+j);
const reduceClifford=(word)=>{let sign=1,mask=0;for(const i of word){for(let j=i+1;j<31;j++)if(mask&(1<<j))sign=-sign;mask^=1<<i;}return [sign,mask];};
let contractions=0;
for(let n=1;n<=9;n++)for(let j=0;j<4+n;j++){
  let c=0;
  for(let m=4;m<4+n;m++){
    const v=reduceClifford([m,j,m]);assert(v[1]===(1<<j),"one-slash structure");c+=v[0];contractions++;
  }
  assert(c===(j<4?-n:2-n),"split-clifford contraction");
}
console.log({exactSquareMoments:rows.length,cliffordFixtures:contractions,status:"all pass"});
