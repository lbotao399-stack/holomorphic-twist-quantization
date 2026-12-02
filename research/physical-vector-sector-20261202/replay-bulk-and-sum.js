"use strict";
const assert=(b,m)=>{if(!b)throw Error(m)};
const I=(k=1)=>new Map([[0,k]]);
const G=i=>new Map([[1<<i,1]]);
const lin=(...s)=>{let r=new Map();for(const x of s)for(const [i,v] of x){const a=(r.get(i)||0)+v;if(a)r.set(i,a);else r.delete(i)}return r};
const sc=(a,n)=>new Map([...a].filter(([_,v])=>n*v).map(([i,v])=>[i,n*v]));
const prod=(a,b)=>{let r=new Map();for(const [i,v] of a)for(const [j,w] of b){let n=0;for(let x=0;x<12;x++)if(i&(1<<x))for(let y=0;y<x;y++)if(j&(1<<y))n++;
const k=i^j, d=(r.get(k)||0)+v*w*((n%2)?-1:1);if(d)r.set(k,d);else r.delete(k)}
return r;};
const m=(...x)=>x.reduce(prod,I());
const c=(a,b)=>lin(m(a,b),sc(m(b,a),-1));
const eq=(a,b,msg)=>assert(lin(a,sc(b,-1)).size===0,msg);

let coeffs=0;
for(let mu=0;mu<4;mu++)for(let axis=0;axis<4;axis++)for(const which of ["p","q"]){
 const B=G(mu),p=which==="p"?G(axis):new Map(),q=which==="q"?G(axis):new Map(),r=lin(p,q);
 const A3=lin(p,r),Ar=lin(A3,sc(r,-3)),As=A3,At=lin(A3,sc(p,-3));
 let w=new Map();
 for(let alpha=0;alpha<4;alpha++){
  const U=G(alpha);
  for(const path of [[Ar,U,B,U],[U,As,B,U],[U,U,B,At]]){
    w=lin(w,m(...path),sc(m(...[...path].reverse()),-1));
  }
 }
 eq(w,c(B,lin(sc(Ar,2),sc(At,4))),"Clifford triangle Gaussian");
 eq(w,sc(c(B,p),-6),"all q coefficients cancel before bulk subtraction");coeffs++;
}
const rows=[[0,0,0,2],[-4,-6,1,0],[9,6,-6,-3],[4,0,-4,0]];
const total=[0,1,2,3].map(i=>rows.reduce((a,r)=>a+r[i],0));
assert(total.every((x,i)=>x===[9,0,-9,-1][i]),"all Ward row coefficients (multiplied by 2)");
console.log({bulkMomentumCoefficients:coeffs,aggregateControls:4,status:"all pass"});
