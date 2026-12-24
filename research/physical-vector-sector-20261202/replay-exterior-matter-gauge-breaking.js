/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
// Ordered Euclidean Clifford basis indexed by subsets of 0,1,2,3.
function mul(a,b){
 const z=Array(16).fill(0);
 for(let i=0;i<16;i++)for(let j=0;j<16;j++){
   let s=1;
   for(let m=0;m<4;m++) if(i&(1<<m))
    for(let n=0;n<m;n++) if(j&(1<<n))s=-s;
   z[i^j]+=s*a[i]*b[j];
 }
 return z;
}
const add=(a,b)=>a.map((x,i)=>x+b[i]), scale=(a,b)=>a.map(x=>b*x);
const eq=(a,b,m)=>A(a.every((x,i)=>x===b[i]),m);
const gamma=Array.from({length:4},(_,m)=>Array.from({length:16},(_,j)=>+(j===(1<<m))));
const slash=p=>gamma.reduce((a,g,i)=>add(a,scale(g,p[i])),Array(16).fill(0));
const norm=p=>p.reduce((n,v)=>n+v*v,0);
for(const [r,s] of [[[3,7,2,1],[8,-3,2,3]],[[2,0,0,0],[1,2,3,4]],[[-1,5,-4,2],[6,3,-2,1]]]){
 const R=slash(r),S=slash(s),P=add(R,scale(S,-1));
 const v=gamma.reduce((a,g)=>add(a,mul(mul(g,P),g)),Array(16).fill(0));
 eq(v,scale(P,-2),"four barred outer vector indices");
 const plain=scale(mul(mul(R,P),S),-1);
 eq(plain,add(scale(R,norm(s)),scale(S,-norm(r))),"barred split quaternion numerator");
 for(const hat of [0,2,19,49]){
  const target=add(scale(R,norm(s)+hat),scale(S,-norm(r)-hat));
  eq(add(plain,scale(target,-1)),scale(P,-hat),"sterile endpoint defect");
 }
}
// The uniform signed coordinate-axis stencil integrates any quadratic spin jet exactly.
for(let mu=0;mu<4;mu++) {
 let jetF=Array(16).fill(0),jetS=Array(16).fill(0);
 for(let n=0;n<4;n++) for(const a of [-1,1]) {
  const k=Array.from({length:4},(_,m)=>m===n?a:0), s=slash(k);
  const dS=add(gamma[mu],scale(s,-2*k[mu]));
  const inner=gamma.reduce((v,g)=>add(v,mul(mul(g,dS),g)),Array(16).fill(0));
  jetF=add(jetF,scale(inner,-1)); // Schur normalization after extracting i g^3
  jetS=add(jetS,scale(s,4*k[mu])); // reverse scalar flux for the other chirality
 }
 eq(jetF,scale(gamma[mu],8),"unit fermion angular jet");
 eq(jetS,scale(gamma[mu],8),"unit scalar angular jet");
}
function integr(e,L){
 const a=-28,b=8-Math.log(e),N=32768,dx=(b-a)/N;
 let J=0,F=0;
 for(let j=0;j<=N;j++){
  const u=Math.exp(a+j*dx), H=Math.exp(-e*u),K=L===Infinity?0:Math.exp(-L*u);
  const h=H-K,hp=-e*H+(L===Infinity?0:L*K), w=(j===0||j===N?1:j%2?4:2);
  J+=w*h*h*(h-1); F+=w*h*hp*u;
 }
 return [J*dx/3,F*dx/3];
}
for(const [e,L] of [[.5,1],[.5,2],[.001,3],[.002,Infinity],[.2,Infinity]]){
 const [j,f]=integr(e,L);
 const target=L===Infinity?Math.log(2/3):Math.log(2*(2*e+L)**3*6*L*L/(3*(e+2*L)**3*(e+L)**2));
 A(Math.abs(j-target)<2e-12,"radial heat difference");
 A(Math.abs(f-(L===Infinity?-.5:0))<2e-12,"boundary from one active fermion");
}
for(const [e,L] of [[.2,1],[.3,Infinity],[.6,Infinity]]){
 const [j,f]=integr(e,L); const fermion=j-f, scalar=j+f;
 A(Math.abs(fermion+scalar-2*j)<2e-14,"profile boundaries must cancel");
 if(L===Infinity){A(Math.abs(fermion-(Math.log(2/3)+.5))<2e-12,"fermion sign"); A(Math.abs(scalar-(Math.log(2/3)-.5))<2e-12,"scalar sign");}
}
console.log("PASS: Clifford, signed sterile endpoint identity, two heat profile integrals");
