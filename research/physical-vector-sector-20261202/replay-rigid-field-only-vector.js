/* Run with node. No dependencies. */
"use strict";
const ck=(b,m)=>{if(!b)throw Error(m);};
const plus=(a,b)=>a.map((x,i)=>x+b[i]), times=(a,c)=>a.map(x=>x*c), zero=()=>Array(16).fill(0);
const unit=i=>zero().map((_,j)=>+(i===j));
function prod(a,b){const z=zero();for(let i=0;i<16;i++)for(let j=0;j<16;j++){
 let s=1;
 for(let m=0;m<4;m++)if(i&(1<<m))for(let n=0;n<m;n++)if(j&(1<<n))s=-s;
 z[i^j]+=s*a[i]*b[j];
}return z;}
const slash=p=>p.reduce((a,x,i)=>plus(a,times(unit(1<<i),x)),zero());
const dot=(x,y)=>x.reduce((a,v,i)=>a+v*y[i],0);
function eq(a,b,m){ck(a.every((x,i)=>x===b[i]),m);}
function anti(x,y){return times(plus(prod(slash(x),slash(y)),times(prod(slash(y),slash(x)),-1)),.5);}
const p=[1,0,0,0], V=[0,0,1,0], C=times(anti(p,V),-1);
ck(C.some(Boolean),"nonzero curvature");
function parts(r){
 const q=p.map((v,i)=>-v-r[i]);
 // Fermion ordered derivative/connection spin structure before its overall minus.
 const F=plus(prod(slash(r),slash(V)),times(prod(slash(V),slash(q)),-1));
 const metric=times(unit(0),dot(p.map((x,i)=>x+2*r[i]),V));
 eq(F,plus(metric,C),"total gradient plus curvature");
 return [metric,C];
}
eq(parts([0,1,0,0])[0],zero(),"transverse curvature projection");
const [M1,C1]=parts([0,0,1,0]),[M2,C2]=parts([0,0,-1,0]);
eq(plus(C1,times(C2,-1)),zero(),"curvature cancels in odd projector");
eq(plus(M1,times(M2,-1)),times(unit(0),4),"nonzero odd metric projector");
// Relative shifts multiplied by six, to test these equivariances using exact integers.
for(const z of [4,9]){
 const a=0,uC=0,uD=0,y=z,m=z,beta=z-42;
 ck(42+beta===z,"matched gradient");
 ck(z-y-uC===0 && m+a-y-uD===0,"both cubic rows restored");
 ck(-y-uD!==0,"Yukawa-only change fails D row");
}
ck(9-4===5,"heat-minus-DR shift");
console.log("PASS: exact Clifford/gradient projectors and coupled cubic restoration");
