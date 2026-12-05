/* Run with node. No dependencies. */
"use strict";
const assert=(b,m)=>{if(!b) throw Error(m);};
const I=[[1,0],[0,1]], X=[[0,1],[1,0]], Z=[[1,0],[0,-1]], Y0=[[0,-1],[1,0]];
const kron=(a,b)=>a.flatMap(row=>b.flatMap(r=>row.flatMap(x=>r.map(y=>x*y))));
const gamma=[kron(X,I),kron(Y0,I),kron(Z,X),kron(Z,Y0)], phase=[0,1,0,1];
const eye=kron(I,I);
const mult=(a,b)=>Array.from({length:16},(_,l)=>{
  let s=0;
  for(let k=0;k<4;k++) s+=a[4*(l>>2)+k]*b[4*k+l%4];
  return s;
});
for(let a=0;a<4;a++)for(let b=0;b<4;b++){
  const ab=mult(gamma[a],gamma[b]), ba=mult(gamma[b],gamma[a]);
  for(let l=0;l<16;l++)assert(ab[l]+ba[l]===(a===b?2*(phase[a]?-1:1)*eye[l]:0),"Clifford");
}
for(const k of [[2,3,-5,1],[1,0,0,0],[-1,3,4,2],[8,1,-6,2]]){
  const u=k.reduce((s,x)=>s+x*x,0);
  for(let m=0;m<4;m++)for(let n=0;n<4;n++)for(let l=0;l<16;l++){
    const g=gamma[n][l], sn=k[n]*g, target=m===n?u*g:0;
    const dS=target-2*k[m]*sn, dG=-2*k[m];
    assert(dS-sn*dG===target,"unprofiled jet");
    for(const [h,hp] of [[2,3],[-9,4],[0,25],[1,-13],[7,0]]){
      const dh=2*k[m]*hp;
      const trial=h*(h*dS+dh*u*sn)-h*sn*(h*dG+dh*u);
      assert(h**3*(dS-sn*dG)-trial===(h**3-h**2)*target,"profile derivative or sign");
    }
  }
}
function integral(e,L){
  const a=-32,b=10-Math.log(e),n=32768,dt=(b-a)/n;
  let sum=0;
  for(let j=0;j<=n;j++){
    const u=Math.exp(a+j*dt), h=Math.exp(-e*u)*(isFinite(L)?-Math.expm1(-(L-e)*u):1);
    sum+=(j===0||j===n?1:j%2?4:2)*h*h*(h-1);
  }
  return sum*dt/3;
}
for(const [e,L] of [[.2,.21],[.2,1],[.001,2],[.4,9],[.13,Infinity],[.005,Infinity]]){
  const target=L===Infinity?Math.log(2/3):Math.log(2*(2*e+L)**3*(3*L)*(2*L)/(3*(e+2*L)**3*(e+L)**2));
  assert(Math.abs(integral(e,L)-target)<1e-11,"radial quadrature");
}
assert(Math.abs(integral(1e-10,1)+Math.log(2))<1e-9,"finite-scale order");
console.log("PASS: Clifford, jet/profile cancellation, radial integral and both limits");
