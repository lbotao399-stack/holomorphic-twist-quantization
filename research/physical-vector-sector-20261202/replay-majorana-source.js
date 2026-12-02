// Independent Clifford and exact degree-two (p,q) coefficient replay.
const assert=(x,m)=>{if(!x)throw Error(m)};
const tr=(...w)=>{let sign=1,mask=0;for(const i of w){for(let j=i+1;j<8;j++)if(mask&(1<<j))sign=-sign;mask^=1<<i;}return mask===0?4*sign:0;};
let boxes=0;
for(let m=0;m<4;m++)for(let n=0;n<4;n++)for(let r=0;r<4;r++)for(let s=0;s<4;s++){
 let v=[m,n,r,s],d=(i,j)=>+(i===j),A=d(m,n)*d(r,s),B=d(m,r)*d(n,s),C=d(m,s)*d(n,r);
 const g=a=>tr(m,a[0],n,a[1],r,a[2],s,a[3]);
 let bar=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)bar+=g([i,i,j,j])+g([i,j,i,j])+g([i,j,j,i]);
 assert(bar===4*(8*(A+C)-16*B),"bar box");
 let h2=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let z=0;z<4;z++)h2+=g(v.map((_,k)=>(k===i||k===j)?4:z));
 let h4=g([4,4,4,4]);assert(-h2-2*h4===12*(-2*(A+C))+40*B,"hat box");
 boxes++;
}
const P=Array.from({length:4},(_,i)=>Array.from({length:8},(__,j)=>+(j===i)));
const Q=Array.from({length:4},(_,i)=>Array.from({length:8},(__,j)=>+(j===i+4)));
const Z=Array(8).fill(0);
const add=(a,b)=>a.map((x,j)=>x+b[j]), sub=(a,b)=>a.map((x,j)=>x-b[j]);
const n=(a,r)=>a.map(x=>x*r);
const times=(a,b)=>{let t=Array(64).fill(0);for(let i=0;i<8;i++)for(let j=0;j<8;j++)t[8*Math.min(i,j)+Math.max(i,j)]+=a[i]*b[j];return t;};
const sum=xs=>xs.reduce((a,b)=>add(a,b));
const q=[P.map(()=>Z),P,P.map((v,i)=>add(v,Q[i]))],A=P.map((v,i)=>sum(q.map(row=>row[i])));
const B=(u,v)=>sum(q.map(row=>times(row[u],row[v])));
const M=(i,j,u,v)=>sum([n(times(q[i][u],q[j][v]),12),n(times(q[i][u],A[v]),-4),n(times(A[u],q[j][v]),-4),times(A[u],A[v]),B(u,v)]);
const D=(i,j)=>sum(P.map((v,u)=>M(i,j,u,u)));
const delta=sum(P.map((v,u)=>sub(n(B(u,u),3),times(A[u],A[u]))));
let triangleCoefficients=0;
for(let u=0;u<4;u++)for(let v=0;v<4;v++){
 const d=+(u===v);
 let S=sum([M(1,2,u,v),M(1,2,v,u),n(D(1,2),-d),M(0,2,u,v),n(M(0,2,v,u),-1),n(D(0,2),d),
   M(0,1,u,v),M(0,1,v,u),n(D(0,1),-d),n(delta,d)]);
 let expected=n(sub(n(sum(P.map((p,i)=>times(p,Q[i]))),d),times(Q[u],P[v])),-8);
 for(let i=0;i<8;i++)for(let j=i;j<8;j++){assert(S[8*i+j]===expected[8*i+j],"full symbolic triangle");triangleCoefficients++;}
}
// HK moments, as (constant, log(4/3)) with denominator 216.
const J0=[0,216],J1=[36,0],J2=[22,0],Ja=[18,108],Jab=[29,0],Ja2=[19,72];
const eq=(a,b)=>a.every((v,i)=>v===b[i]);
assert(eq(n(sub(Ja2,Ja),2),[2,-72]),"pp");
assert(eq(sub(n(Jab,2),J1),[22,0]),"pq");
assert(eq(n(J2,2),[44,0]),"qq");
assert(eq(sub(n(J1,3),n(Jab,4)),[-8,0]),"delta pq");
assert(eq(sub(J1,n(J2,2)),[-8,0]),"delta qq");
const receipt={boxes,triangleCoefficients,heatMomentCombinations:5};if(typeof console!=="undefined")console.log(receipt);
