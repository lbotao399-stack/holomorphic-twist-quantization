'use strict';
// Units: external p^2=1, factor (4 pi)^-2 removed.
// Log-radial midpoint rule and normalized Gauss-Chebyshev of the second kind for S^3.
function hk(e,n=180,steps=3000){let sum=0;const lo=-10,hi=Math.log(8/Math.sqrt(e));const h=(hi-lo)/steps;for(let i=0;i<steps;i++){const r=Math.exp(lo+(i+.5)*h),rr=r*r;let t=0;for(let j=1;j<=n;j++){const th=Math.PI*j/(n+1),x=Math.cos(th),k=rr+1-2*r*x,s=Math.sin(th);t+=s*s*(-1+3*r*x-2*x*x)*Math.exp(-e*(2*rr+k))/k;}sum+=2*rr*h*t*2/(n+1);}return sum;}
const levels=[.005,.001,.00025,.00005,.00001].map(e=>({epsilon:e,value:hk(e)}));
console.table(levels);
require('node:assert/strict').ok(Math.abs(levels.at(-1).value+1)<.0003);
