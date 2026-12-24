'use strict';
// Gaussian components are integer in the exhaustive audit. The probe divides
// by a power of two after contraction. All intermediates fit well below 2^53.

const add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],sc=(k,[a,b])=>[k*a,k*b];
const sum=(a,b)=>a.map((x,i)=>x+b[i]);
const Z=()=>[0,0];
const sig=[[[0,-1],[0,0],[0,0],[1,0]],[[0,0],[1,0],[0,-1],[0,0]]];
const U=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]];
const H=[1,0,0,-1];
const transpose=(a)=>[a[0],a[2],a[1],a[3]];
const mm=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
function trace(w){const z=w.reduce(mm);return z[0]+z[3];}
function* perms(a){if(!a.length)yield [];else for(let i=0;i<a.length;i++)for(const b of perms(a.filter((_,j)=>i!==j)))yield[a[i],...b];}
const perm=[...perms([0,1,2,3])];
const rperm=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const pair=[...Array(4).keys()];
function src(colors,axes){
 let z=Z();
 for(const p of perm){
   const [a,b,c,d]=p.map(x=>colors[x]);
   const weight=trace([a,b,c,d])-trace([b,a,c,d])-trace([a,b,d,c])+trace([b,a,d,c]);
   const vs=p.map((x,i)=>sig[i%2][axes[x]]);
   z=add(z,sc(-weight,vs.reduce(mul)));
 }
 return z; // four times the degree-four source coefficient
}
function bulk(colors,axes){
 let z=0;
 for(const p of perm){
   const i=p.map(x=>axes[x]),w=p.map(x=>colors[x]);
   z+=trace(w)*((i[0]===i[1]&&i[2]===i[3]?1:0)-(i[0]===i[2]&&i[1]===i[3]?1:0));
 }
 return z; // twice the quartic Yang-Mills vertex coefficient
}
function calc(C,F){
 return rperm.map(S=>{
  const B=pair.filter(x=>!S.includes(x));
  let z=Z();
  for(const A of U)for(const D of U)for(const u of pair)for(const v of pair){
    const x=src([A,D,...S.map(x=>C[x])],[u,v,...S.map(x=>F[x])]);if(x.every(y=>y===0))continue;
    const y=bulk([transpose(A),transpose(D),...B.map(x=>C[x])],[u,v,...B.map(x=>F[x])]);z=add(z,sc(-y,x));
  }
  return z.map(y=>y/16); // includes -1/2 bubble graph weight
 });
}
function exhaustive(){
 const tail=(i)=>[i&3,(i>>2)&3,(i>>4)&3,(i>>6)&3];
 const cache=new Map();
 const get=(a,b,u,v)=>{
  const key=[a,b,u,v].join(',');if(cache.has(key))return cache.get(key);
  const ss=[],tt=[];
  for(const A of U)for(const D of U)for(let x=0;x<4;x++)for(let y=0;y<4;y++){
    ss.push(src([A,D,U[a],U[b]],[x,y,u,v]));
    tt.push(bulk([transpose(A),transpose(D),U[a],U[b]],[x,y,u,v]));
  }
  const o={ss,tt};cache.set(key,o);return o;
 };
 const accumulate=(src,bulk)=>{
  let re=0,im=0;for(let j=0;j<src.ss.length;j++){const c=bulk.tt[j];re-=c*src.ss[j][0];im-=c*src.ss[j][1];}
  return [re,im];
 };
 let nonzero=0,checked=0;
 for(let i=0;i<256;i++){
  const c=tail(i);
  for(let j=0;j<256;j++){
   const f=tail(j);let z=Z();
   for(const [a,b] of rperm){
    const [d,e]=pair.filter(x=>x!==a&&x!==b);
    z=add(z,accumulate(get(c[a],c[b],f[a],f[b]),get(c[d],c[e],f[d],f[e])));
   }
   const tr=src(c.map(a=>U[a]),f);
   if(z.some(Boolean))nonzero++;
   if(add(z,sc(64,tr)).some(Boolean))throw Error(JSON.stringify({c,f,z,tr}));
   checked++;
  }
 }
 return {checked,nonzero};
}

const cartan=calc([H,H,H,H],[0,0,1,1]);
const noncommuting=calc([U[1],U[1],U[2],U[2]],[0,0,1,1]);
const audit=exhaustive();
if(String(cartan)!=='-32,0,16,0,16,0,16,0,16,0,-32,0')throw Error('Cartan control');
if(String(noncommuting)!=='-4,0,-6,0,-6,0,-6,0,-6,0,-4,0')throw Error('Noncommuting control');
if(audit.checked!==65536||audit.nonzero!==5184)throw Error('Unexpected tensor sizes');
console.log(JSON.stringify({cartan,noncommuting,...audit}));
