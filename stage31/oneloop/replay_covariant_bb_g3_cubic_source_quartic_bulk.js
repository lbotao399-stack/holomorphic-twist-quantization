'use strict';
// Each Gaussian component is a bounded integer or a dyadic rational; all
// Number operations here are exact. Quartic trace reduction is independent
// of the BV engine: tr([X,Y]^2) = 2 tr(XYXY-XXYY).

const sig1=[[0,-1],[0,0],[0,0],[1,0]],sig2=[[0,0],[1,0],[0,-1],[0,0]];
const add=([a,b],[c,d])=>[a+c,b+d], m=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const neg=([a,b])=>[-a,-b];
const sc=(n,[a,b])=>[n*a,n*b];
const T=w=>Number(w.every((a,j)=>a[1]===w[(j+1)%w.length][0]));
const reverse=([a,b])=>[b,a];
function* perms(w){if(!w.length)yield[];else for(let i=0;i<w.length;i++)for(const p of perms(w.filter((_,j)=>i!==j)))yield [w[i],...p];}
const p4=[...perms([0,1,2,3])], colors=[[0,1],[1,0],[0,0]],units=[[0,0],[0,1],[1,0],[1,1]];
function probe(s,j,k){
 const pair=colors.filter((_,i)=>i!==s),C=colors[s];let out=[0,0];
 for(const A of units)for(const B of units)for(let u=0;u<4;u++)for(let v=0;v<4;v++){
  const f=T([A,B,C])-T([B,A,C]);if(!f)continue;
  const pol=m([0,1],add(m(sig1[u],sig2[v]),neg(m(sig2[u],sig1[v]))));
  if(pol.every(x=>x===0))continue;
  const b=[reverse(A),reverse(B),...pair],axes=[u,v,j,k];
  let cf=0;
  for(const p of p4){
    const i=p.map(idx=>axes[idx]),w=p.map(idx=>b[idx]), t=T(w);
    cf+=t*((i[0]===i[1]&&i[2]===i[3]?1:0)-(i[0]===i[2]&&i[1]===i[3]?1:0));
  }
  out=add(out,sc(-f*cf/4,pol));
 }
 return out;
}
const data=Array.from({length:3},(_,s)=>Array.from({length:4},(_,j)=>Array.from({length:4},(_,k)=>probe(s,j,k))));

const fs=require('node:fs'), path=require('node:path');
const file=JSON.parse(fs.readFileSync(path.join(__dirname,'out','covariant_bb_g3_cubic_source_quartic_bulk.json'),'utf8'));
let n=0;
for(let s=0;s<3;s++){
 const rows=file.per_source_spectator['p'+(s+1)].ordinary_log;
 const found=new Map(rows.filter(r=>r.fields.includes('lambda_-^ddagger(p'+(s+1)+')'))
                        .map(r=>[r.fields.toSorted((a,b)=>a.at(-2).localeCompare(b.at(-2))).join(' '),r.coefficient]));
 for(let j=0;j<4;j++)for(let k=0;k<4;k++){
  const pair=[0,1,2].filter(i=>i!==s);
  const fields=[0,1,2].map(i=>i===s?'lambda_-^ddagger(p'+(i+1)+')':
                       'V'+(i===pair[0]?j:k)+'(p'+(i+1)+')');
  const [r,i]=data[s][j][k];
  if(r&&i)throw Error('Unexpected mixed coefficient');
  const a=r||i;
  const want=a ? ((a===1?'':a===-1?'-':String(a)+'*')+(i?'I*':'')+'g**3') : undefined;
  const key=fields.join(' ');
  if(found.get(key)!==want)throw Error(JSON.stringify({key,want,got:found.get(key)}));
  found.delete(key);n++;
 }
 if(found.size)throw Error('Unaccounted antifield terms');
}
console.log('Verified '+n+' antifield coefficients by independent matrix traces and Euclidean vector pairings.');

