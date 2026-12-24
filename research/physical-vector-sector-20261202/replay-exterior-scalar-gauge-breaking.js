/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
const near=(a,b,t,m)=>A(Math.abs(a-b)<t,m+": "+a+" versus "+b);
const n=32768;
function integrate(f,a,b){let sum=0;for(let i=0;i<=n;i++)sum+=(i===0||i===n?1:i%2?4:2)*f(a+(b-a)*i/n);return sum*(b-a)/(3*n);}
for(const u of [1,4,9,16])for(const h of [0,.2,.7,1])for(const hp of [-3,-.4,0,2]){
 const M=(h*h-h)/u**2+hp/u, aa=h*h-h, B=h/u, Bp=hp/u-h/u**2;
 let axis=0;
 for(let j=0;j<4;j++)for(const s of [-1,1]){
  const k=Array.from({length:4},(_,i)=>i===j?s*Math.sqrt(u):0);
  const q=[1,0,0,0], kdq=k[0];
  const dG=-2*k[0]*M;
  const dS=k.map((x,i)=>aa*q[i]/u-2*x*k[0]*M);
  // Mixed Taylor from l=k+q, including the spectator derivative.
  const dM=4*kdq*dG-4*dS[0];
  const m0=-4*k.reduce((s,x,i)=>s+x*dS[i],0);
  axis+=(B*dM+2*kdq*Bp*m0)/8;
 }
 const poly=-6*(h**3-h*h)/u**2+(2*h*h-6*h)*hp/u+4*hp*hp;
 near(axis,poly,1e-12,"axis angular mean");
}
const J=integrate(x=>{const t=Math.exp(x),h=Math.exp(-t);return h*h*(h-1);},-29,8);
const one=integrate(x=>{const t=Math.exp(x),h=Math.exp(-t);return -(2*h*h-6*h)*h*t;},-29,8);
const two=integrate(x=>{const t=Math.exp(x),h=Math.exp(-t);return 4*t*t*h*h;},-29,8);
near(J,Math.log(2/3),1e-12,"Frullani");
near(one,7/3,3e-12,"profile boundary");
near(two,1,1e-12,"squared profile derivative");
near(-6*J+one+two,-6*Math.log(2/3)+10/3,4e-12,"heat Ward mixed coefficient");
near(2*integrate(x=>x*(1-x),0,1),1/3,1e-14,"normalized simplex mean");
near(2*integrate(x=>(1-x*x)/2,0,1),2/3,1e-14,"normalized complementary mean");
console.log("PASS: scalar-current angular, cutoff boundary, and sterile simplex checks");
