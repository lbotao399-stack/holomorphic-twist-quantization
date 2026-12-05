"use strict";
const E=i=>Array.from({length:16},(_,k)=>+(i===k));
const I=E(0),P=E(1),Q=E(2).map((x,i)=>i===1?2:x);
const add=(...v)=>I.map((_,i)=>v.reduce((s,a)=>s+a[i],0));
const sc=(f,a)=>a.map(x=>f*x);
const d=[1,1,1,2];
function prod(a,b){const r=I.map(()=>0);
 for(let i=0;i<16;i++)for(let j=0;j<16;j++){
  let f=a[i]*b[j];if(!f)continue;
  for(let k=0;k<4;k++)if(i&(1<<k)){
   for(let l=0;l<k;l++)if(j&(1<<l))f=-f;
   if(j&(1<<k))f*=d[k];}
  r[i^j]+=f;
 }return r;}
function M(a,...b){return b.reduce(prod,a);}
const evenHat=x=>x.map((a,i)=>i&8?0:a);
const dot=(a,b)=>M(a,b)[0];
function check(a,b,label){if(a.some((v,i)=>v!==b[i]))throw Error(label+JSON.stringify(a)+" != "+JSON.stringify(b));}
const PQ=M(P,Q),z=dot(P,Q);
let n=0;
for(let i=-3;i<=3;i++)for(let j=-2;j<=2;j++)for(let m=-1;m<=1;m++)for(let w=-2;w<=2;w++){
 const K=add(sc(i,E(1)),sc(j,E(2)),sc(m,E(4))),H=sc(w,E(8)),L=add(K,H);
 const af=add(L,P),bf=add(Q,sc(-1,L)),A=add(K,P),B=add(Q,sc(-1,K));
 const t=dot(H,H),u=dot(L,L),v=dot(K,K),x=dot(K,P),y=dot(K,Q),c=dot(af,bf),pb=dot(P,bf);
 const E0=sc(4*(c*z-pb*dot(af,Q)),I);
 const antifield=add(sc(-2*c,PQ),sc(2*pb,M(A,Q)));
 const NS=evenHat(add(sc(2*c,M(P,bf)),sc(-2*pb,M(af,bf))));
 const NF=evenHat(add(sc(-4*c*dot(A,K),I),M(bf,af,K,A)));
 const psi=M(P,add(sc(2*c,K),M(B,K,A)));
 for(const h of [-2,0,1,5]){
  const all=add(E0,antifield,NS,NF,psi,sc((3+h)*u*c,I));
  const core=sc(u,add(sc(z-x-y,I),M(add(P,Q),K),sc(-1,PQ)));
  const cb=sc(t,add(sc(-3*u+4*y-2*x,I),PQ,sc(-1,M(Q,K))));
  check(all,add(core,cb,sc(h*u*c,I)),"literal hats");
  const mAtY=sc(-2*t*(z-x),I);
  const mAtX=sc(-t,M(K,A));
  const sterile=sc(t,add(sc(4*c,I),sc(-1,M(B,A))));
  // Direct hat trace of K, modeled by metric contraction and its one rank-one term.
  const quartic=sc(u*(h*c-dot(H,sc(-1,H))),I);
  check(all,add(core,mAtY,mAtX,sterile,quartic),"independent bulk sewing");
  n++;
 }
}
console.log("PASS: "+n+" exact literal Clifford and bulk-coefficient checks (nonorthogonal exterior momenta)");
