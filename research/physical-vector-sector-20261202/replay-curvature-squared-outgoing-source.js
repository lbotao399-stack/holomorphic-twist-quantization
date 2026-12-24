/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
const near=(x,y,t,m)=>A(Math.abs(x-y)<t,m+": "+x+" vs "+y);
const zs=()=>Array(16).fill(0);
const add=(a,b)=>a.map((x,i)=>x+b[i]),s=(a,x)=>a.map(y=>x*y);
const sc=x=>Object.assign(zs(),{0:x});
const sl=p=>Object.assign(zs(),{1:p[0],2:p[1],4:p[2],8:p[3]});
const dot=(a,b)=>a.reduce((z,x,i)=>z+x*b[i],0);
function mul(a,b){let z=zs();
 for(let i=0;i<16;i++)for(let j=0;j<16;j++){
 let sg=1;for(let m=0;m<4;m++)if(i&(1<<m))for(let n=0;n<m;n++)if(j&(1<<n))sg=-sg;
 z[i^j]+=sg*a[i]*b[j];}
 return z;
}
function eq(a,b,t,m){a.forEach((x,i)=>near(x,b[i],t,m+"["+i+"]"));}
for(const p of [[2,3,5,7],[1,0,0,0],[-1,3,0,2]])for(const q of [[4,5,6,8],[0,1,0,0],[1,-2,5,3]]){
 const P=sl(p),Q=sl(q),PQ=mul(P,Q),QP=mul(Q,P);
 const pp=dot(p,p),qq=dot(q,q),z=dot(p,q);
 const F1=add(sc(6*pp+3*qq-10*z),add(s(QP,3),s(PQ,-2)));
 const u=d=>add(add(s(add(sc(6*pp-12*z),s(add(QP,s(PQ,-1)),8)),1/d),s(F1,-12/(d*(d+2)))),
   sc(-72*(pp+qq)/(d*(d+2))+576*(pp+qq-z)/(d*(d+2)*(d+4))));
 eq(u(4),s(add(sc(pp+qq),PQ),-1.5),1e-11,"jet at d=4");
 const deriv=add(sc(pp+qq/2+13*z/12),s(PQ,-1/12));
 eq(s(add(u(4+1e-4),s(u(4-1e-4),-1)),1e4),deriv,1e-6,"independent d derivative");
 const heat=add(s(F1,-1/6),sc(-2*z+(pp+qq-2*z)/6));
 eq(add(deriv,heat),add(sc((pp+qq)/6-7*z/12),s(PQ,.75)),1e-11,"finite contact sum");
 // Discrete stencil with exact second moments in the physical directions;
 // at d=4 v=1 throughout, so only rank-two angular moments are needed.
 let UV=zs(), hd1=zs(),hd2=zs();
 for(let i=0;i<4;i++)for(const sg of [-1,1]){
  const k=Array.from({length:4},(_,j)=>j===i?sg:0),K=sl(k);
  const x=dot(k,p),y=dot(k,q);
  const N0=sc(3);
  const N1=add(sc(6*x-4*y),add(add(s(mul(K,P),-2),s(mul(P,K),2)),mul(Q,K)));
  const N2=add(sc(4*x*x-4*x*y-2*z+pp),
   add(add(s(mul(K,P),-2*x),s(mul(P,K),-2*y)),add(s(mul(K,Q),2*x),s(add(QP,s(PQ,-1)),2))));
  function raw(t){
   const av=add(k,s(p,t)),bv=add(s(k,-1),s(q,t)),AA=sl(av),BB=sl(bv),PT=s(P,t);
   return add(add(s(mul(PT,BB),2*dot(av,bv)),s(mul(AA,BB),-2*t*dot(p,bv))),
              add(sc(-4*dot(av,bv)*dot(av,k)),mul(mul(mul(BB,AA),K),AA)));
  }
  const rp=raw(1),rm=raw(-1),rp2=raw(2),rm2=raw(-2);
  const o1=s(add(rp,s(rm,-1)),.5),o2=s(add(rp2,s(rm2,-1)),.5);
  const e1=add(s(add(rp,rm),.5),s(N0,-1)),e2=add(s(add(rp2,rm2),.5),s(N0,-1));
  eq(raw(0),N0,1e-9,"literal zeroth numerator");
  eq(s(add(s(o1,8),s(o2,-1)),1/6),N1,1e-9,"literal first numerator");
  eq(s(add(s(e1,16),s(e2,-1)),1/12),N2,1e-9,"literal second numerator");
  const B1=add(N1,s(N0,-2*(x-y)));
  UV=add(UV,s(add(N2,add(s(N1,-2*(x-y)),s(N0,-pp-qq+4*(x*x+y*y-x*y)))),1/8));
  hd1=add(hd1,s(add(s(B1,-2*(x-y)),s(N0,-pp-qq)),1/8));
  hd2=add(hd2,s(N0,2*(x-y)*(x-y)/8));
 }
 eq(UV,u(4),1e-10,"direct angular Taylor");
 eq(add(s(hd1,1/3),s(hd2,1/9)),heat,1e-10,"direct heat profile derivative");
}
console.log("PASS: Clifford and angular jets, two independent heat profile moments and BMHV d derivative");
