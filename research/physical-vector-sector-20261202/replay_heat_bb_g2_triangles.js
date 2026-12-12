'use strict';

// Exact rational and logarithmic coefficients of the scaled proper-time cut.
const abs=x=>x<0n?-x:x;
function gcd(a,b) { return b===0n?abs(a):gcd(b,a%b); }
function frac(a,b=1n) { const d=gcd(a,b);return [a/d,b/d]; }
function add([a,b],[c,d]) { return frac(a*d+c*b,b*d); }
function mul([a,b],[c,d]) { return frac(a*c,b*d); }
const fact=k=>k<=1?1n:BigInt(k)*fact(k-1);
function polynomial(alpha) {
  let p=[1n];
  for(const a of alpha) {
    const q=Array(p.length+a).fill(0n);
    for(let i=0;i<p.length;i++) for(let j=0;j<=a;j++)
      q[i+j]+=p[i]*fact(a)/fact(j);
    p=q;
  }
  return p;
}
// The answer is rational + logCoefficient * log((m+1)/m).
// Time of the cut edge is 1 in the first term and 0 in the second.
function cut(alpha,N,beta=0) {
  if(!alpha.length || ![...alpha,N,beta].every(x=>Number.isInteger(x)&&x>=0))
    throw Error('Nonnegative integer powers and at least one ordinary edge are required');
  const m=alpha.length,total=m+alpha.reduce((a,b)=>a+b,0);
  if(N<total || (N===total&&beta>0)) throw Error('Nonconvergent cut weight');
  let r=[0n,1n],l=[0n,1n];
  polynomial(alpha).forEach((c,j)=>{
    const v=N-total+j;
    if(v===0) { l=frac(-c,fact(N-1)); return; }
    const p=BigInt(m+1)**BigInt(v), q=BigInt(m)**BigInt(v);
    const radial=beta>0?frac(1n,p):frac(q-p,p*q);
    r=add(r,mul(frac(c*fact(v-1),fact(N-1)),radial));
  });
  return [r,l];
}
const show=r=>r.map(([n,d])=>d===1n?String(n):n+'/'+d);
const equal=(actual,expected)=>{if(JSON.stringify(show(actual))!==JSON.stringify(expected))
  throw Error(JSON.stringify({actual:show(actual),expected}));};
// Reintegrate frozen Stage 31 Wick numerators without its integrator.
const z=()=>[0n,1n];
const C0=()=>[z(),z()];
const join=(a,b)=>a.map((x,i)=>add(x,b[i]));
const half=(n,r)=>frac(fact(n),fact(n-2*r)*fact(r)*4n**BigInt(r));
const clean=p=>new Map([...p].filter(([_,c])=>c!==0n));
function times(a,b) {
  const p=new Map();
  for (const [ka,va] of a) for(const [kb,vb] of b) {
    const k=ka.split(',').map((x,i)=>Number(x)+Number(kb.split(',')[i])).join(',');
    p.set(k,(p.get(k)??0n)+va*vb);
  }
  return clean(p);
}
const one=new Map([['0,0,0',1n]]);
function power(p,n) { let out=one;while(n--)out=times(out,p);return out; }
function termList(s) {
  return s.replaceAll(' - ',' + -').split(' + ').map(t=>{
    let sign=1n, im=false, p=[];
    const denom=/\/(\d+)$/.exec(t);
    if(denom){p.push(['number','1/'+denom[1]]);t=t.slice(0,denom.index);}
    if(t.startsWith('-')){sign=-1n;t=t.slice(1);}
    for(const k of t.split(/(?<!\*)\*(?!\*)/)) {
      if(k==='I')im=true;
      else if (/^[0-9]+(?:\/[0-9]+)?$/.test(k)) p.push(['number',k]);
      else {
        const m=/^([bcq][0-3]|g|log3_2)(?:\*\*([0-9]+))?$/.exec(k);
        if(!m)throw Error(k);
        p.push([m[1],Number(m[2]??1)]);
      }
    }
    return [sign,im,p];
  });
}
function external(terms,b,c) {
  return terms.map(([sign,im,items])=>{
    let scalar=frac(sign), q=[0,0,0,0],log=0;
    for(const [s,n] of items) {
      if(s==='number') scalar=mul(scalar,frac(...n.split('/').map(BigInt)));
      else if(s==='log3_2') log=n;
      else if(s[0]==='q')q[Number(s[1])]+=n;
      else if(s!=='g') scalar=mul(scalar,frac((s[0]==='b'?b:c)[Number(s[1])]**BigInt(n)));
    }
    return [scalar,Number(im),q,log];
  });
}
function momentFactory(b,c,mark) {
  const shifts=[b.map(()=>0n),b,b.map((x,i)=>x+c[i])];
  const means=b.map((_,i)=>clean(new Map([['0,1,0',shifts[1][i]],['0,0,1',shifts[2][i]]])));
  const squared=(a,b)=>a.reduce((s,x,i)=>s+(x-b[i])**2n,0n);
  const variance=clean(new Map([
    ['1,1,0',squared(shifts[0],shifts[1])],
    ['1,0,1',squared(shifts[0],shifts[2])],
    ['0,1,1',squared(shifts[1],shifts[2])]
  ]));
  const cache=new Map();
  return function moment(q) {
    const key=q.join(',');
    if(cache.has(key))return cache.get(key);
    let out=[z(),z(),z(),z()]; // finite rational, log, independent contact, power
    function enumerate(i,p,r,w,h) {
      if(i!==4) {
        for(let k=0;k<=Math.floor(q[i]/2);k++) {
          const f=q[i]-2*k;
          enumerate(i+1,times(p,power(means[i],f)),r+k,mul(w,half(q[i],k)),h+f);
        }
        return;
      }
      for(const order of [r,r-1]) {
        if(order<0)continue;
        const N=2+r+h+order;
        const term=mul(w,frac((-1n)**BigInt(order),fact(order)));
        for(const [key,c] of times(p,power(variance,order))) {
          const powers=key.split(',').map(Number), beta=powers.splice(mark,1)[0];
          const w=mul(term,frac(c)), [rat,log]=cut(powers,N,beta);
          if(order===r) {
            out[0]=add(out[0],mul(w,rat));out[1]=add(out[1],mul(w,log));
            if(beta===0) {
              const simplex=frac(fact(powers[0])*fact(powers[1]),fact(N-1));
              out[2]=add(out[2],mul(w,simplex));
            }
          } else {
            if(log[0]!==0n)throw Error('Power divergence with log');
            out[3]=add(out[3],mul(w,rat));
          }
        }
      }
    }
    enumerate(0,one,0,frac(1n),0);
    if(q.reduce((a,b)=>a+b,0)>4)throw Error('Unexpected higher power-divergence possibility');
    if(add(out[1],out[2])[0]!==0n)throw Error('Contact simplex/log mismatch');
    cache.set(key,out);return out;
  };
}
function audit(data,b,c) {
  const sum=new Map(), results=[];
  for(let cutIndex=1;cutIndex<=3;cutIndex++) {
    const calc=momentFactory(b,c,cutIndex-1), graph=new Map();
    for(const row of data.numerators['T_cut'+cutIndex]) {
      const vals=[C0(),C0(),C0(),C0()];
      for(const [s,i,q] of external(termList(row.coefficient),b,c)) {
        const m=calc(q);
        for(let j=0;j<4;j++)vals[j][i]=add(vals[j][i],mul(s,m[j]));
      }
      const key=row.fields.join(' ');
      graph.set(key,vals);
      const prev=sum.get(key)??[C0(),C0(),C0(),C0()];
      sum.set(key,prev.map((v,i)=>join(v,vals[i])));
    }
    results.push(graph);
  }
  const expected=new Map(data.cut_finite_triangles.map(row=>{
    const v=[C0(),C0()];
    for(const [s,i,_,log] of external(termList(row.coefficient),b,c))v[log][i]=add(v[log][i],s);
    return [row.fields.join(' '),v];
  }));
  const keys=new Set([...sum.keys(),...expected.keys()]);
  for(const name of keys) {
    const vals=sum.get(name)??[C0(),C0(),C0(),C0()], ref=expected.get(name)??[C0(),C0()];
    if(JSON.stringify(vals.slice(0,2).map(show))!==JSON.stringify(ref.map(show))
       || vals[3].some(v=>v[0]!==0n))throw Error(JSON.stringify({name,ours:vals.map(show),expected:ref.map(show)}));
  }
  const witness='bar_lambda_dot-(p1) V1(p2)';
  return {fields:keys.size,witness,cuts:results.map(r=>r.get(witness).map(show)),
          total:sum.get(witness).map(show)};
}
const fs=require('node:fs'), path=require('node:path');
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'../../stage31/oneloop/out/op_b_b_pure.json'),'utf8'));
for(const [b,c] of [
  [[1n,2n,3n,4n],[2n,-1n,5n,1n]],
  [[0n,1n,-2n,3n],[-2n,4n,1n,-3n]],
  [[2n,-1n,0n,3n],[1n,3n,4n,-1n]]
]) console.log(JSON.stringify(audit(data,b,c)));

function* grid(dim,degree,prefix=[]) {
  if(dim===0) { yield prefix;return; }
  for(let j=0;j<=degree;j++)yield* grid(dim-1,degree-j,[...prefix,BigInt(j)]);
}
function degreeCheck(row,unintegrated) {
  for(const [_,i,p] of termList(row.coefficient)) {
    const loop=p.reduce((s,[x,k])=>s+(x.startsWith('q')?k:0),0);
    const ext=p.reduce((s,[x,k])=>s+(/^[bc][0-3]$/.test(x)?k:0),0);
    if(ext+(unintegrated?loop:0)>3)throw Error('Degree bound for interpolation');
  }
}
for(const family of ['T_cut1','T_cut2','T_cut3'])
  for(const row of data.numerators[family]) degreeCheck(row,true);
for(const row of data.cut_finite_triangles)degreeCheck(row,false);
// Integer simplex nodes are unisolvent in the multivariate binomial basis.
let nodes=0;
for(const p of grid(8,3)){audit(data,p.slice(0,4),p.slice(4));nodes++;}
if(nodes!==165)throw Error('Simplex node count');
console.log(JSON.stringify({unisolventNodes:nodes}));
