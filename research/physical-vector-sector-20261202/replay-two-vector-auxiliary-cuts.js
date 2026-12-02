"use strict";
const assert=(ok,why)=>{if(!ok)throw Error(why);};
const axes=[0,1,2,3];
function blade(word){
 let mask=0,sgn=1;
 for(const i of word){for(let x=mask>>>(i+1);x;x&=x-1)sgn=-sgn;mask^=1<<i;}
 return mask===3?sgn:0;
}
function jet(mu,nu){
 const S=[0,0,0,0];
 for(const k of axes){
  S[0]+=blade([mu,k,nu,k]);S[1]+=blade([mu,k,k,nu]);
  if(k===nu)S[2]-=blade([mu,k]);
  S[3]+=blade([mu,k,k,nu]);
 }
 return S;
}
const a=jet(0,1),b=jet(1,0);
assert(a.map((x,i)=>x-b[i]).join(",")==="-4,8,-2,8","angular numerators over 8");
function wick(order,ext,pairs){
 const a=[...order]; const e=a.indexOf(ext);let s=(-1)**(a.length-1-e);
 a.splice(e,1);
 for(const [u,v] of pairs){
  let i=a.indexOf(u),j=a.indexOf(v);
  assert(i>=0&&j>i,"unexpected pair orientation");
  s*=(-1)**(j-i-1);a.splice(j,1);a.splice(i,1);
 }
 return s;
}
assert(wick(["c","e","X","V*","h","Z","D*"],"e",[["c","V*"],["h","D*"],["X","Z"]])===-1,"adjacent U");
const internal=["h","f","e","Z","D*","X1","X2"];
assert(wick(internal,"e",[["h","D*"],["f","X1"],["Z","X2"]])===-1,"nonadjacent U direct");
assert(wick(internal,"e",[["h","D*"],["f","X2"],["Z","X1"]])===+1,"nonadjacent U swapped");
const inds=[0,1,2], T=(l,i,j)=>l===i||l===j||i===j?0:(l-i)*(i-j)*(j-l)/2;
for(const b of inds)for(const c of inds)for(const e of inds){
 let C=0, G=0, UA=0, UI=0;
 for(const i of inds)for(const j of inds)for(const k of inds){
  C+=T(b,i,j)*T(c,j,k)*T(e,k,i);
  G+=T(j,i,e)*T(b,j,k)*T(c,k,i);
  UA+=T(j,i,e)*T(c,j,k)*T(b,k,i);
  UI+=T(c,i,j)*T(b,j,k)*T(i,k,e);
 }
 assert(G===-C&&UA===C&&UI===C,"color sign");
}
assert(T(0,1,2)===1,"generator convention");
console.log("4 exact angular, 3 Grassmann, and 81 color checks passed.");
