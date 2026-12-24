"use strict";
const n=16,E=i=>Array.from({length:n},(_,j)=>+(i===j)),J=E(0);
const s=(a,x)=>a.map(y=>x*y), plus=(...w)=>J.map((a,i)=>w.reduce((v,b)=>v+b[i],0));
function product(a,b){const out=J.map(()=>0);for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 let z=a[i]*b[j];if(!z)continue;
 for(let u=0;u<4;u++)if(i&(1<<u))for(let v=0;v<u;v++)if(j&(1<<v))z=-z;
 out[i^j]+=z;
}return out;}
const M=(a,...w)=>w.reduce(product,a);
const eq=(a,b,label)=>{if(a.some((x,i)=>x!==b[i]))throw Error(label);};
const dim=[E(1),E(2),E(4),E(8)];
let checked=0;
for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-1;z<=1;z++)for(let w=-1;w<=1;w++){
 const k=[x,y,z,w],V=k.reduce((u,v)=>u+v*v,0),K=plus(...dim.map((v,i)=>s(v,k[i])));
 for(const t of [0,1,2,7])for(let mu=0;mu<4;mu++){
  const u=V+t;
  const direct=plus(...dim.map((G,i)=>s(M(G,K,dim[mu],K,G),u)),s(M(K,K,dim[mu],K,K),-1));
  eq(direct,plus(s(dim[mu],2*u*V-V*V),s(K,-4*u*k[mu])),"centered box");
  const R=plus(dim[0],s(dim[1],-1)),L=plus(K,s(R,-1)),uL=M(L,L)[0]+t;
  eq(M(K,R,L),plus(s(L,u),s(K,-uL),s(R,t)),"longitudinal identity");
  checked++;
 }
}
console.log("PASS: "+checked+" exact centered and contracted Clifford box controls");
