"use strict";
const V={
 A:["L*","V","V"],B:["D*","V","L"],
 F:["V","L","L"],Y:["V","V","V"],U:["V","c","V*"],
 G:["c","L","L*"],H:["c","D","D*"],J:["c","c","c*"],
 X:["V","V","V","V"],O:["L","L"]
};
const diagonal = [["L","L*"],["V","V*"],["c","c*"],["D","D*"],["c'","c'*"],["B'","B'*"]];
const propagator = [["L","L"],["V","V"],["V","D"],["V","B'"],["D","D"],["c","c'"],["c","V*"],["c","D*"],["B'","c'*"]];
const matches=(P,a,b)=>P.some(([l,r])=>l===a&&r===b||l===b&&r===a);
const pairs = slots => slots.flatMap((a,i)=>slots.flatMap((b,j)=>i===j?[]:[[a,b,slots.filter((_,k)=>k!==i&&k!==j).sort().join("+")]]));
const found=new Set();
function traverse(names){
 const N=names.length;
 function walk(history){
  if(history.length<N){
   for(const p of pairs(V[names[history.length]]))walk([...history,p]);
   return;
  }
  if(history.map(x=>x[2]).join("+").split("+").filter(Boolean).sort().join(",")!=="L,V,V")return;
  for(let cut=0;cut<N;cut++){
   if(!history.every((p,i)=>matches(cut===i?diagonal:propagator,p[1],history[(i+1)%N][0])))continue;
   const encode=(names,history,cut)=>names.map((n,i)=>n+"("+history[i].join("/")+")"+(i===cut?"*":"")).join("-");
   const rev=[0,...Array.from({length:N-1},(_,i)=>N-1-i)];
   const plain=encode(names,history,cut);
   const mirror=encode(rev.map(i=>names[i]),rev.map(i=>[history[i][1],history[i][0],history[i][2]]),N-1-cut);
   found.add([plain,mirror].sort()[0]);
  }
 }
 walk([]);
}
for(const rigid of ["A","B"]){
 for(const u of ["F","Y","U","G","H","J"])
  for(const v of ["F","Y","U","G","H","J"])
   for(const p of [[rigid,u,v],[u,rigid,v],[u,v,rigid]])traverse(["O",...p]);
 traverse(["O",rigid,"X"]);
 traverse(["O","X",rigid]);
}
const expected=[
"O(L/L/)*-A(L*/V/V)-F(V/L/L)-F(L/L/V)",
"O(L/L/)*-A(L*/V/V)-Y(V/V/V)-F(V/L/L)",
"O(L/L/)*-G(L*/c/L)-B(D*/L/V)-F(L/L/V)",
"O(L/L/)*-G(L*/c/L)-U(V*/c/V)-B(D*/L/V)",
"O(L/L/)-B(L/D*/V)-G(c/L*/L)*-F(L/L/V)",
"O(L/L/)-B(L/D*/V)-U(c/V*/V)*-F(V/L/L)",
"O(L/L/)-F(L/L/V)*-A(L*/V/V)-F(V/L/L)"
];
if([...found].sort().join(";")!==expected.join(";")) throw Error("slot mismatch");
function rank2(...word){
 let bits=0,sign=1;
 for(const i of word){
  for(let free=bits>>>(i+1);free;free&=free-1)sign=-sign;
  bits^=1<<i;
 }
 return bits===3?sign:0;
}
function jet(mu,nu){
 let v=0;
 for(let n=0;n<4;n++){
  for(let k=0;k<4;k++)
   v+=rank2(mu,n,nu,k,k,n)-rank2(n,mu,nu,k,k,n);
 }
 return v;
}
if(jet(0,1)-jet(1,0)!==-16)throw Error("non-adjacent Clifford check");
console.log("Seven primitive cut families; non-adjacent curvature jet = -1.");

