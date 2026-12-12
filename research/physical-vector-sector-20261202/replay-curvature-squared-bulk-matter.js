/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);}, near=(x,y,m)=>A(Math.abs(x-y)<1e-11,m);
const z=()=>Array(32).fill(0);
const c=x=>Object.assign(z(),{0:x}), b=p=>Object.assign(z(),{1:p[0],2:p[1],4:p[2],8:p[3],16:p[4]||0});
const S=(a,n)=>a.map(x=>n*x), plus=(a,b)=>a.map((x,i)=>x+b[i]), dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function mul(a,b){let w=z();for(let i=0;i<32;i++)for(let j=0;j<32;j++){
 let s=1;
 for(let m=0;m<5;m++)if(i&(1<<m))for(let n=0;n<m;n++)if(j&(1<<n))s=-s;
 w[i^j]+=s*a[i]*b[j];
}return w;}
const eq=(a,b,m)=>a.forEach((x,i)=>near(x,b[i],m+"["+i+"]"));
for(const p of [[2,5,8,11],[1,0,0,0],[2,3,-1,5]])for(const q of [[3,4,2,1],[0,1,0,0],[-3,2,5,1]]){
 const P=b(p),Q=b(q),PQ=mul(P,Q),QP=mul(Q,P),pp=dot(p,p),qq=dot(q,q),zz=dot(p,q);
 for(const k of [[3,2,0,1],[8,5,3,2]])for(const h of [1,3,7]){
  const K=b(k),H=b([0,0,0,0,h]),t=h*h,v=dot(k,k),u=v+t,x=dot(k,p),y=dot(k,q);
  const aa=plus(k,p),bb=plus(q,S(k,-1)),B=b(bb),AA=b(aa),ab=dot(aa,bb)-t;
  const atY=c(-2*t*(zz-x)),atX=S(mul(K,AA),-t),sterile=S(plus(c(4*ab),S(mul(B,AA),-1)),t);
  eq(plus(plus(atY,atX),sterile),S(plus(c(-4*u+4*y-2*x),plus(S(mul(Q,K),-1),PQ)),t),"three sewn cubic contributions");
  eq(S(K,t),mul(mul(K,H),H),"quadratic sterile spectator");
 }
 const radial=S(plus(c(pp/2+7*qq/12+zz/3),S(PQ,1/6)),-2);
 const meanDelta=(pp+qq+zz)/6,meanS2=(pp+qq-zz)/6,ms=S(plus(q,S(p,-1)),1/3);
 const simp=plus(c(-6*meanDelta),S(plus(c(-4*meanS2+4*dot(ms,q)-2*dot(ms,p)),
                      plus(S(mul(Q,b(ms)),-1),PQ)),-.5));
 eq(radial,simp,"independent angular versus Feynman simplex");
}
console.log("PASS: quadratic sterile cancellation, signed bulk numerator, independent residues");
