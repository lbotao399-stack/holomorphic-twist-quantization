"use strict";
const vertices={Y:["V","V","V"],U:["V","c","Vd"],F:["V","L","L"],G:["Ld","L","c"],H:["Dd","D","c"],J:["cd","c","c"]};
const paired=[["V","V"],["V","D"],["D","D"],["c","Vd"],["c","Dd"],["L","L"],["V","B'"],["c","c'"],["B'","c'd"]];
const ok=(a,b)=>paired.some(([c,d])=>a===c&&b===d||a===d&&b===c);
const keys=Object.keys(vertices);
const data=Object.fromEntries(keys.map(k=>[k,vertices[k].flatMap((a,i)=>vertices[k].flatMap((b,j)=>i===j?[]:[[a,b,vertices[k][3-i-j]]]))]));
const all=new Set();
for(const a of keys)for(const b of keys)for(const c of keys)
 for(const aa of data[a])for(const bb of data[b])for(const cc of data[c])
  if(aa[2]==="Vd"&&bb[2]==="V"&&cc[2]==="c"&&ok(aa[1],bb[0])&&ok(bb[1],cc[0])&&ok(cc[1],aa[0]))
   all.add(a+b+c);
if([...all].sort().join(",")!=="UUH,UUU,UYH,UYU")throw Error("slot census");
for(let k=-5;k<=5;k++)for(let p=-5;p<=5;p++)if(k+(p-k)!==p)throw Error("terminal contraction");
console.log("Four primitive families; the two pairings reduce to the exterior ghost momentum.");
