/* Run with node. No dependencies. */
"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const add=(a,b)=>a.map((x,i)=>x+b[i]), scale=(a,b)=>a.map(x=>x*b);
for(const p of [[2,1,0,0],[-4,8,-3,2],[1,0,0,0]])for(const q of [[1,1,0,0],[3,-4,5,-3],[1,2,3,4]])for(const k of [[3,5,7,11],[0,0,0,0],[-2,3,4,5]]){
 const first=add(k,scale(p,-1)), second=scale(add(k,p),-1);
 const upper=add(scale(k,2),scale(q,-1));
 const kq=add(k,scale(q,-1));
 assert(dot(q,upper)===dot(k,k)-dot(kq,kq),"finite Ward telescoping numerator");
 for(let mu=0;mu<4;mu++)for(let nu=0;nu<4;nu++)
   assert(first[mu]*upper[nu]+second[mu]*upper[nu]===-2*p[mu]*upper[nu],"exact VD cancellation");
}
function mul(a,b){
 let s=1;
 for(let i=0;i<4;i++)if(a&(1<<i))for(let j=0;j<i;j++)if(b&(1<<j))s=-s;
 return [a^b,s];
}
function word(a){let i=0,s=1;for(const b of a){const [j,v]=mul(i,b);s*=v;i=j;}return[i,s];}
for(let n=0;n<4;n++){
 let sum=0;
 for(let m=0;m<4;m++)for(let k=0;k<4;k++){
  const [i,s]=word([1<<m,1<<k,1<<n,1<<k,1<<m]);
  assert(i===(1<<n),"Clifford basis");
  sum+=s;
 }
 assert(sum===4,"two successive barred contractions");
}
for(const x of [.01,.001,.0001]){
 assert(Math.abs((4/(4-2*x)-1)/x-.5)<x,"evanescent finite half");
}
console.log("PASS: exact triangle routing and telescoping, and BMHV angular multiplier");
