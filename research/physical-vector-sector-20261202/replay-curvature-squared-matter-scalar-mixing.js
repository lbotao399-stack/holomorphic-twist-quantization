'use strict';
// p^2=1; strip (4 pi)^-2, g^2 and C_R. Seagull is subtracted independently.
function cubic(e,n=180,steps=2400){let sum=0;const lo=-10,hi=Math.log(8/Math.sqrt(e));const h=(hi-lo)/steps;for(let i=0;i<steps;i++){const r=Math.exp(lo+(i+.5)*h),rr=r*r;let t=0;for(let j=1;j<=n;j++){const th=Math.PI*j/(n+1),x=Math.cos(th),k=rr+1-2*r*x,s=Math.sin(th);t+=s*s*4*(1-x*x)*Math.exp(-e*(2*rr+k))/k;}sum+=2*rr*h*t*2/(n+1);}return sum;}
const rows=[.005,.001,.00025,.00005,.00001].map(e=>({e,subtracted:cubic(e)-3*Math.log(1/e)}));
console.table(rows);
const exact=4+.5-3*(1+.5772156649015329+Math.log(3));
require('node:assert/strict').ok(Math.abs(rows.at(-1).subtracted-exact)<.0007);
