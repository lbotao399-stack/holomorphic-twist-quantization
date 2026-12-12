/* Run with node. No dependencies. */
"use strict";
const chk=(b,m)=>{if(!b)throw Error(m);};
const add=(a,b)=>a.map((x,i)=>x+b[i]), scale=(a,b)=>a.map(x=>x*b);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
let cases=0;
for(const p of [[2,3,4,5],[-5,7,11,-13],[0,0,0,0]])for(const q of [[3,4,6,7],[-2,3,8,19],[0,0,0,0]])for(const k of [[17,19,23,29],[-2,7,9,16],[0,0,0,0]]){
 const v=add(k,scale(p,-1)),w=add(v,scale(q,-2)),l=add(k,p);
 const n=[-dot(v,w),-dot(v,l),dot(w,l),dot(l,l)];
 chk(n.reduce((s,x)=>s+x,0)===4*dot(p,add(k,scale(q,-1))),"signed D scalar numerator");
 for(let mu=0;mu<4;mu++)chk(v[mu]-l[mu]===-2*p[mu],"signed chiral terminal");
 if(!dot(p,p)&&!dot(q,q)&&dot(k,k)){
  chk(n[0]+n[1]+n[2]!==0,"dropping DD changes UV log");
  chk(n[0]+n[1]+n[3]!==0,"dropping one VD changes UV log");
 }

 cases++;
}
console.log("PASS: signed auxiliary and Yukawa identities, "+cases+" exact routings");
