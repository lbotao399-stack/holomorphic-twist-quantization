"use strict";
function sim(f,a,b,n=96){let s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+(b-a)*i/n);return s*(b-a)/(3*n);}
function check(a,b){if(Math.abs(a-b)>2e-6*Math.max(1,Math.abs(b)))throw Error(a+" != "+b);}
for(const r of [1/3,1/8,2/3]){
 const int2=f=>sim(x=>sim(y=>f(x,y),r,1),r,1);
 const int3=f=>sim(x=>int2((y,z)=>f(x,y,z)),r,1);
 const B=Math.log((1+2*r)/(2+r)),D=-Math.log(r)+3*B;
 const I=D/2;
 const H=(1/(3*r)-3/(1+2*r)+3/(2+r)-1/3)/6;
 const R=2/3-(4*r+2)/(1+2*r)+(2*r+4)/(2+r)-2/3
   +1/9-(r*r+2*r)/(1+2*r)**2+(1+2*r)/(2+r)**2-1/9;
 const K=(D+R)/24;
 const M=(Math.log((1+r)**2/(4*r))+1/2-2*r/(1+r)**2)/6;
 check(int2((x,y)=>x*y/(x+y)**4),M);
 check(int2((x,y)=>1/(x+y)**3),(1/(4*r)-1/(1+r)+1/4));
 check(int3((x,y,z)=>1/(x+y+z)**3),I);
 check(int3((x,y,z)=>1/(x+y+z)**4),H);
 check(int3((x,y,z)=>x*y/(x+y+z)**5),K);
}
console.log("PASS: 15 independent regulated proper-time moment checks");
