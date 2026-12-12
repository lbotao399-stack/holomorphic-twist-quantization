"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const ix=[0,1,2], e=(a,b,c)=>a===b||a===c||b===c?0:(a-b)*(b-c)*(c-a)/2;
const T=(a,i,j)=>e(a,i,j);
for(const a of ix)for(const b of ix)for(const c of ix){
 let n=0,t=0;
 for(const u of ix)for(const v of ix)for(const m of ix){
  n+=e(a,u,v)*T(m,u,b)*T(m,v,c);
  t+=T(a,u,v)*T(b,v,m)*T(c,m,u);
 }
 assert(n===t&&t===e(a,b,c),"adjoint trace sign");
}
const S=[[1,0],[-1,0],[0,1],[0,-1]], c=new Map(), t=new Map();
function bump(M,x,y){const k=[x,y].toString();M.set(k,(M.get(k)||0)+1);}
for(let i=0;i<4;i++)for(let j=i;j<4;j++)for(let k=j;k<4;k++)
 bump(c,S[i][0]+S[j][0]+S[k][0],S[i][1]+S[j][1]+S[k][1]);
for(const [x,y] of [[3,0],[2,1],[1,2],[0,3]])
 for(let i=-x;i<=x;i+=2)for(let j=-y;j<=y;j+=2)bump(t,i,j);
assert(c.size===t.size&&[...c].every(([k,v])=>t.get(k)===v),"symmetric spin character");
assert([...c.values()].reduce((a,b)=>a+b,0)===20,"dimension");
console.log("27 signed SU(2) color checks and all symmetric-cube weights passed.");
