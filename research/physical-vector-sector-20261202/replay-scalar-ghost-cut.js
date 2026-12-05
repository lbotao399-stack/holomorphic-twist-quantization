"use strict";
function assert(ok,msg){if(!ok)throw Error(msg);}
const nns=[
 ["A",["L*","V","V"]],
 ["B",["D*","V","L"]],
];
const ordinary=[
 ["VLL",["V","L","L"]],["VVV",["V","V","V"]],
 ["VcV*",["V","c","V*"]],["cLL*",["c","L","L*"]],
 ["cDD*",["c","D","D*"]],["ccC*",["c","c","c*"]]
];
const props=[["L","L"],["V","V"],["V","D"],["V","B'"],["D","D"],["c","c'"],["c","V*"],["c","D*"],["B'","c'*"]];
const cut=[["L","L*"],["V","V*"],["c","c*"],["D","D*"],["c'","c'*"],["B'","B'*"]];
const has=(pairs,a,b)=>pairs.some(([u,v])=>u===a&&v===b||u===b&&v===a);
const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(b=>[x,...b]));
const spectra=new Map();
for(const [x,X] of nns)for(const [y,Y] of ordinary)for(const [s,t]of perms(["L","L"])) {
 // Source's first and second slots go to X and Y; leftover X,Y slots must be V and/or L.
 for(const [xo,xy,xe] of perms(X))for(const [yo,yx,ye] of perms(Y)){
  if([xe,ye].sort().join(",")!=="L,V")continue;
  const e=[[s,xo],[t,yo],[xy,yx]];
  for(let k=0;k<3;k++)if(e.every(([a,b],j)=>has(k===j?cut:props,a,b))){
   const key=x+":"+y+":"+k;spectra.set(key,(spectra.get(key)??0)+1);
  }
 }
}
assert([...spectra.keys()].sort().join(";")==="A:VLL:0;B:cLL*:1","exact abstract census");
// External spinor moves right across three odd variables, then nested Wick pairs have positive sign.
const labels=["c","E","x","z","D*"];const p=labels.indexOf("E"),mov=(-1)**(labels.length-1-p);assert(mov===-1,"external fermion move");
const closed=[0,3,1,2];let n=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)if(closed[i]>closed[j])n++;assert(n===2,"nested Wick sign");
const e=(a,b,c)=>a===b||a===c||b===c?0:(a-b)*(b-c)*(c-a)/2;
const T=a=>[0,1,2].map(i=>[0,1,2].map(j=>e(a,i,j)));
for(let d=0;d<3;d++)for(let v=0;v<3;v++){
 let s=0,trace=0;for(let a=0;a<3;a++)for(let b=0;b<3;b++){
  s+=T(b)[a][d]*T(v)[b][a];trace+=T(v)[a][b]*T(d)[b][a];
 } assert(s===-trace&&s===(v===d?2:0),"adjoint color");
}
// Rational parts of the two scalar integrals after elementary integrations.
const gcd=(a,b)=>b?gcd(b,a%b):a>0n?a:-a;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const d=gcd(a,b);return [a/d,b/d];};
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
const neg=x=>Q(-x[0],x[1]);const mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]);const eq=(x,y)=>x.toString()===y.toString();
const IL3=mul(Q(1,2),add(add(Q(1),neg(Q(2,2))),Q(1,3)));
assert(eq(IL3,Q(1,6)),"finite cube reciprocal cube");
const Icheck3=Q(1,2*3);assert(eq(IL3,Icheck3),"same r coefficient");
const IL2log=Q((1+1)**2,1*(1+2));const Icheck2log=Q(2+0,2+1);
assert(eq(IL2log,Q(4,3))&&eq(Icheck2log,Q(2,3)),"logarithm endpoints");
assert(eq(mul(IL2log,Q(3,2)),Q(2)),"difference between raw cut conventions");
console.log({census:[...spectra.keys()],colorChecks:9,IL3:IL3.toString(),IL2log:IL2log.toString(),Icheck2log:Icheck2log.toString()});
