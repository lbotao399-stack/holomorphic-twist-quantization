import assert from 'node:assert/strict';
const f=n=>{let o=1n;for(let i=1;i<=n;i++)o*=BigInt(i);return o;};
// Common denominator is 4!: all checks concern simplex degree 2.
const avg24=α=>2n*f(α[0])*f(α[1])*f(α[2]);
const mean=(x,y)=>x.reduce((F,a,i)=>F+y.reduce((s,b,j)=>{
 const α=[0,0,0];α[i]++;α[j]++;return s+BigInt(a*b)*avg24(α);
},0n),0n);
const P=[0,1,1],Q=[0,0,1],pc=[1,0,0],qc=[1,1,0];
const mat=(a,b)=>a.map(u=>b.map(v=>mean(u,v)));
assert.deepEqual(mat([P,Q],[pc,qc]),[[4n,10n],[2n,4n]]);
assert.deepEqual(mat([pc,qc],[pc,qc]),[[4n,6n],[6n,12n]]);
assert.deepEqual(mat([Q,P],[qc,pc]),[[4n,2n],[10n,4n]]);
assert.deepEqual(mat([qc,pc],[qc,pc]),[[12n,6n],[6n,4n]]);
for(const [x0,x1,x2] of [[1,0,0],[0,1,0],[0,0,1]]){
 const a=[x1+x2,x2], b=[1-a[0],1-a[1]];
 // Y triangle, then reflect the simplex corners.
 const y=[x0,x1+x0], z=[1-y[0],1-y[1]];
 assert.deepEqual([a,b],[z,y]);
}
console.log('16 exact first-descendant moments and 3 affine corner checks passed');
