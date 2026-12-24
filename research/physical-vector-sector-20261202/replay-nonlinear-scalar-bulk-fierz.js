"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const add=(out,m,c)=>{const z=(out.get(m)||0)+c;if(z)out.set(m,z);else out.delete(m);};
function mult(a,b){const out=new Map();for(const [i,u] of a)for(const [j,v] of b){
 let s=1;for(let q=j;q;q&=q-1){const k=q&-q;for(let t=i&~(2*k-1);t;t&=t-1)s=-s;}
 add(out,i^j,s*u*v);
}return out;}
const G=i=>new Map([[1<<i,1]]);
const I=new Map([[0,1]]);
function prod(w){return w.reduce(mult,I);}
function antisym(w){const a=prod(w);for(const [i,u] of prod([...w].reverse()))add(a,i,-u);return a;}
const B=G(0), E=G(1);
for(let d=4;d<=10;d++){
 const nums=[0,0,0];
 for(let a=0;a<d;a++){
  const A=G(a);
  for(const [j,w] of [[B,A,E,A],[A,B,E,A],[A,B,A,E]].entries())
   nums[j]+=antisym(w).get(3)||0;
 }
 assert(nums.toString()===[2*(2-d),2*(d-4),2*(2-d)].toString(),"angular at d="+d);
}
for(let s=1;s<=32;s++){
 const v=seed=>new Map([...Array(4)].map((_,i)=>[1<<i,(seed*i+i*i+2*seed)%13-6]));
 const k=v(s);k.set(1<<4,s%7-3);k.set(1<<5,s%5-2);
 const a=m=>{const z=new Map(k);for(const [i,n] of v(m))add(z,i,n);return z;};
 const words=[[a(0),a(1),B,a(2),E,a(4)],[a(0),B,a(1),a(2),E,a(4)],[a(0),B,a(1),E,a(2),a(4)]];
 for(const w of words){
  const X=antisym(w);
  for(const i of X.keys()){let p=0;for(let x=i;x;x&=x-1)p++;assert(p===2,"unphysical grade");}
 }
}
// Each of the four quadratic insertions uses adjacent ordered variables.
// Four skew blocks A_i live on sites, P joins the four successive sites.
const N=8, mat=()=>Array.from({length:N},()=>Array(N).fill(0));
const edges=[2,3,5,7], vertices=[11,13,17,19], P=mat(), As=vertices.map(()=>mat());
const set=(M,i,j,a)=>{M[i][j]=a;M[j][i]=-a;};
for(let i=0;i<4;i++){set(P,2*i+1,(2*i+2)%8,edges[i]);set(As[i],2*i,2*i+1,vertices[i]);}
function pf(vars){
 if(vars.length===0)return 1;let sum=0;
 for(let j=1;j<vars.length;j++)sum+=(-1)**(j+1)*P[vars[0]][vars[j]]*pf(vars.filter((_,i)=>i!==0&&i!==j));
 return sum;
}
const mm=(A,B)=>A.map(row=>Array.from({length:N},(_,j)=>row.reduce((s,v,k)=>s+v*B[k][j],0)));
const tr=order=>order.flatMap(i=>[P,As[i]]).reduce(mm).reduce((s,row,i)=>s+row[i],0);
const wick=pf([...Array(N).keys()])*vertices.reduce((x,y)=>x*y,1);
assert(wick!==0&&wick===-tr([0,1,2,3])&&wick===-tr([0,3,2,1]),"connected Majorana sign");
console.log("21 angular and 96 off-shell Clifford tests; 8-fermion Wick sign passes.");
