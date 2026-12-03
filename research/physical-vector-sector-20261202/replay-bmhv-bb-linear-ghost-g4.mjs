// Exact noncommuting replay: ordinary constant-vector insertion Hessian jets.
import assert from 'node:assert/strict';
const n=3, d=5;
const zero=()=>Array(n*n).fill(0n);
const Id=zero().map((_,k)=>k%n===Math.floor(k/n)?1n:0n);
const add=(...X)=>X[0].map((_,k)=>X.reduce((s,X)=>s+X[k],0n));
const S=(s,A)=>A.map(a=>s*a);
const P=(A,B)=>A.map((_,k)=>[0,1,2].reduce((s,i)=>s+A[Math.floor(k/n)*n+i]*B[i*n+k%n],0n));
const tr=(a,b)=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>a===i&&b===j?1n:a===j&&b===i?-1n:0n));
let state=4919n;
const rnd=()=>{state=(48271n*state)%2147483647n;return state%17n-8n;};
for (let t=0;t<80;t++){
  const T=tr(t%3,3), k=Array.from({length:d},rnd), A=Array.from({length:d},(_,i)=>i<4?zero().map(rnd):zero());
  assert.notDeepEqual(P(A[0],A[1]),P(A[1],A[0]));
  const k2=k.reduce((s,x)=>s+x*x,0n), Q=add(...A.map((a,i)=>S(k[i],a)));
  const Lk=T.map(row=>row.reduce((s,x,i)=>s+x*k[i],0n));
  const LA=T.map(row=>add(...row.map((x,i)=>S(x,A[i]))));
  const aa=add(...A.map((a,i)=>S(Lk[i],a)));
  const BB=add(...LA.map((a,i)=>P(a,A[i])));
  const A2=add(...A.map(a=>P(a,a)));
  const K1=A.map((a,i)=>A.map((b,j)=>add(S(i===j?2n:0n,Q),S(-k[i],b),S(-k[j],a))));
  const K2=A.map((a,i)=>A.map((b,j)=>add(S(i===j?-1n:0n,A2),S(-1n,P(a,b)),S(2n,P(b,a)))));
  const act=(M,v)=>M.map(row=>add(...row.map((a,j)=>P(a,v[j]))));
  const col=k.map(x=>S(x,Id)), k1=act(K1,col), k11=act(K1,k1);
  const lkdot=v=>add(...v.map((x,j)=>S(Lk[j],x)));
  const ladot=v=>add(...v.map((x,j)=>P(LA[j],x)));
  assert.deepEqual(lkdot(col),zero()); // leading vector path
  assert.deepEqual(lkdot(k1),S(-k2,aa)); // imaginary coefficient of K1 contracted
  assert.deepEqual(ladot(col),S(-1n,aa));
  // Reinsert i^2=-1 in the double cubic path and clear k^4.
  const yy=lkdot(k11); assert.deepEqual(yy,S(-2n*k2,P(Q,aa)));
  const YY=yy.map(a=>a/k2), Y4=lkdot(act(K2,col)), UY=S(-1n,ladot(k1));
  assert.deepEqual(YY,S(-2n,P(Q,aa)));
  assert.deepEqual(Y4,add(S(-1n,P(aa,Q)),S(2n,P(Q,aa))));
  assert.deepEqual(UY,add(P(aa,Q),S(k2,BB)));
  assert.deepEqual(add(YY,Y4,UY),S(k2,BB));
  const normal=add(...T.flatMap((row,i)=>row.map((x,j)=>S(x,P(A[j],A[i])))));
  assert.deepEqual(normal,BB);
}
console.log('80 exact noncommuting rank-five vector-edge checks');
