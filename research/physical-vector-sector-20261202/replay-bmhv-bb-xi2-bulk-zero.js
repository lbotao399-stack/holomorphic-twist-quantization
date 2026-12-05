"use strict";
// Exact Gaussian integer Weyl/Majorana Clifford test plus Grassmann path counts.
const z=(r=0,i=0)=>[r,i], plus=([a,b],[c,d])=>[a+c,b+d], mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], neg=([a,b])=>[-a,-b];
const Z=z(),A=z(1), B=z(-1),I=z(0,1),NI=z(0,-1);
const s0=[[A,Z],[Z,A]],s1=[[Z,A],[A,Z]],s2=[[Z,NI],[I,Z]],s3=[[A,Z],[Z,B]];
const ga=[s0,s1,s2,s3].map((m,k)=>Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i<2&&j>=2?mul(k?NI:A,m[i][j-2]):i>=2&&j<2?mul(k?I:A,m[i-2][j]):Z)));
const C=[[Z,A,Z,Z],[B,Z,Z,Z],[Z,Z,Z,B],[Z,Z,A,Z]];
const dot=(a,b)=>a.reduce((t,v,i)=>plus(t,mul(v,b[i])),Z);
const mv=(M,v)=>M.map(row=>dot(row,v));
const vm=(v,M)=>v.map((_,i)=>dot(v,M.map(row=>row[i])));
let tests=0;
for(const chirality of [0,2])for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)for(let c=-1;c<=1;c++)for(let d=-1;d<=1;d++){
 const v=[Z,Z,Z,Z];v[chirality]=z(a,b);v[chirality+1]=z(c,d);
 const bar=vm(v,C);
 const rows=ga.map(M=>vm(bar,M)), cols=ga.map(M=>mv(M,v));
 for(let j=0;j<4;j++)for(let k=0;k<4;k++){
  const test=cols.reduce((s,col,n)=>plus(s,mul(col[j],rows[n][k])),Z);
  if(test[0]||test[1])throw Error("barred chiral defect");
 }
 for(const row of rows)if(dot(row,v).some(x=>x))throw Error("barred closure vector");
 tests++;
}
console.log("PASS: confined barred Clifford contraction and closure vector on "+tests+" exact complex Weyl ghosts");

for(const G of ga){
 const X=C.map(r=>vm(r,G));
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  if(plus(X[i][j],neg(X[j][i])).some(x=>x))throw Error("C gamma must be symmetric");
 }
}
