/* Run with node. No dependencies. */
"use strict";
const A=(b,m)=>{if(!b)throw Error(m);};
const N=x=>x.reduce((s,y)=>s+y*y,0), dot=(x,y)=>x.reduce((s,z,i)=>s+z*y[i],0);
for(const p of [[3,4,-7,1],[0,0,1,0],[-4,2,8,6]])for(const k of [[2,-1,4,1],[-1,2,5,6],p]){
 const s=k.map((v,i)=>v+p[i]), r=k.map((v,i)=>v-p[i]);
 const reflected=s.map(x=>-x);
 A(N(r)===2*N(k)+2*N(p)-N(s),"vector reduction");
 A(2*dot(k,s)===N(k)+N(s)-N(p),"Yukawa reduction");
 A(-N(r)+N(s)-4*dot(k,s)===-4*N(k),"combined scalar numerator");
 A(-dot(r,s)-dot(r,s.map(v=>-v))===0,"opposite VD pair");
 for(let mu=0;mu<4;mu++) {
  A(k[mu]+reflected[mu]===-p[mu],"bubble routing reflection");
  A((k[mu]-p[mu])-(k[mu]+p[mu])===-2*p[mu],"beta cancellation");
 }
}
const basis=i=>1<<i;
function sign(a,b){let s=1;for(let i=0;i<4;i++)if(a&(1<<i))for(let j=0;j<i;j++)if(b&(1<<j))s=-s;return s;}
for(let mu=0;mu<4;mu++){
 let sum=0;
 for(let n=0;n<4;n++){const a=basis(n), b=basis(mu);sum+=sign(a,b)*sign(a^b,a);}
 A(sum===-2,"four barred vector indices");
}
const n=8192;
function simpson(f){let s=0;for(let j=0;j<=n;j++)s+=(j===0||j===n?1:j%2?4:2)*f(j/n);return s/(3*n);}
A(Math.abs(simpson(x=>x*(1-x))-1/6)<1e-14,"simplex beta moment");
// x=e/(t+e), the tail t>=e becomes x in [0,1/2].
A(Math.abs(.5*simpson(x=>1-x/2)-3/8)<1e-14,"heat contact finite slope");
for(const x of [1e-2,1e-3,1e-4]){
 const slope=.5*simpson(y=>Math.expm1(-(1-y/2)*x)/x);
 A(Math.abs(slope+3/8)<x/4,"direct slope before limit");
}
console.log("PASS: signed scalar reduction, Majorana angular sum, contact slope and simplex residue");
