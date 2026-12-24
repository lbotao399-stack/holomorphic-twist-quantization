/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
const near=(x,y,m)=>A(Math.abs(x-y)<1e-11,m+": "+x+" vs "+y);
const Z=()=>Array(32).fill(0), s=(a,b)=>a.map(x=>x*b),add=(a,b)=>a.map((x,i)=>x+b[i]);
const c=x=>Object.assign(Z(),{0:x});
const b=v=>Object.assign(Z(),{1:v[0],2:v[1],4:v[2],8:v[3],16:v[4]||0});
const dot=(a,b)=>a.reduce((z,v,i)=>z+v*b[i],0);
function mul(a,b){const z=Z();
 for(let i=0;i<32;i++) for(let j=0;j<32;j++){
 let e=1;
 for(let m=0;m<5;m++)if(i&(1<<m))for(let n=0;n<m;n++)if(j&(1<<n))e=-e;
 z[i^j]+=e*a[i]*b[j];
 }return z;
}
const evenBar=a=>a.map((v,i)=>[0,3,5,6,9,10,12,15,16,19,21,22,25,26,28,31].includes(i)?v:0);
const eq=(a,b,m)=>a.forEach((v,i)=>near(v,b[i],m+" "+i));
for(const p of [[1,2,0,3],[2,0,0,0],[-4,1,2,5]])for(const q of [[0,4,1,2],[0,1,0,0],[1,0,5,2]]){
 const P=b(p),Q=b(q),PQ=mul(P,Q),QP=mul(Q,P),pp=dot(p,p),qq=dot(q,q),z=dot(p,q);
 for(const k of [[7,-2,9,4],[3,2,-8,1]])for(const hat of [1,4,9]){
  const av=add(k,p),bv=add(s(k,-1),q),a=b(av),bb=b(bv),K=b(k),x=dot(k,p),v=dot(k,k),t=hat*hat;
  const ap=add(a,b([0,0,0,0,hat])),bp=add(bb,b([0,0,0,0,-hat]));
  const S=(as,bs,ab)=>add(s(mul(P,bs),2*ab),s(mul(as,bs),-2*dot(p,bv)));
  const F=(as,bs,ab)=>add(c(-4*ab*dot(av,k)),mul(mul(mul(bs,as),K),a));
  eq(evenBar(add(S(ap,bp,dot(av,bv)-t),s(S(a,bb,dot(av,bv)),-1))),
      s(add(mul(P,bb),c(-dot(p,bv))),-2*t),"literal scalar chain");
  eq(evenBar(add(F(ap,bp,dot(av,bv)-t),s(F(a,bb,dot(av,bv)),-1))),
      s(add(c(3*v+4*x),s(mul(K,P),-1)),t),"literal fermion chain");
 }
 const radial=add(c(-3*pp/4-qq/4+z/4),s(PQ,-.5));
 const meanDelta=(pp+qq+z)/6, meanS2=(pp+qq-z)/6;
 const sm=s(add(s(p,-1),q),1/3),S=b(sm);
 const simplex=add(c(-3*meanDelta+.5*(3*meanS2+2*dot(sm,p)+2*z)),
                    s(add(add(s(mul(S,P),-1),s(mul(P,S),2)),s(PQ,-2)),.5));
 eq(radial,simplex,"independent simplex vs angular coefficient");
}
console.log("PASS: signed literal and barred Clifford chains, angular and simplex residue agreement");
