'use strict';

// Exact rational and logarithmic coefficients of the scaled proper-time cut.
const abs=x=>x<0n?-x:x;
function gcd(a,b) { return b===0n?abs(a):gcd(b,a%b); }
function frac(a,b=1n) { const d=gcd(a,b);return [a/d,b/d]; }
function add([a,b],[c,d]) { return frac(a*d+c*b,b*d); }
function mul([a,b],[c,d]) { return frac(a*c,b*d); }
const fact=k=>k<=1?1n:BigInt(k)*fact(k-1);
const show=r=>r.map(([n,d])=>d===1n?String(n):n+'/'+d);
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

const zero=[0n,1n], i= [zero,frac(1n)];
const cn=(a,b=1n)=>[frac(a,b),zero];
const plus=(a,b)=>a.map((x,i)=>add(x,b[i]));
const neg=x=>x.map(([n,d])=>[-n,d]);
const times=(a,b)=>[
 add(mul(a[0],b[0]),mul(mul(a[1],b[1]),frac(-1n))),
 add(mul(a[0],b[1]),mul(a[1],b[0]))
];
const cz=()=>[zero,zero];
const key=(a,b)=>a+' '+b;
const put=(o,k,v)=>{
 const s=plus(o.get(k)??cz(),v);
 if(s.every(([n])=>n===0n))o.delete(k);else o.set(k,s);
};
function scale(o,c){const z=new Map();for(const [k,v] of o)put(z,k,times(v,c));return z;}
function addMap(o,p){const z=new Map(o);for(const [k,v] of p)put(z,k,v);return z;}
const minus=(o,p)=>addMap(o,scale(p,cn(-1n)));
function mulPackets(a,b){const o=new Map();for(const [x,v] of a)for(const [y,w] of b)put(o,key(x,y),times(v,w));return o;}
const L='lambda_-^ddagger', bp='bar_lambda_dot+', bm='bar_lambda_dot-';
const field=a=>new Map([[a,cn(1n)]]);
const D=p=>[[frac(p[0]),frac(p[3])],[frac(p[2]),frac(p[1])]];
const VP=[new Map([['V0',neg(i)],['V3',cn(1n)]]),new Map([['V1',cn(1n)],['V2',neg(i)]])];
const eps=(x,y)=>x===y?0n:x===0?1n:-1n;
const bil=(left,right,f)=>{
 let o=new Map();
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(a!==b)
   o=addMap(o,scale(f(left[a],right[b]),cn(eps(a,b))));
 return o;
};
function fLinear(p){
 const d=D(p);
 return minus(scale(VP[1],d[0]),scale(VP[0],d[1]));
}
const bH=p=>addMap(field(L),scale(fLinear(p),[zero,frac(1n,2n)]));
const deriv=(x,p)=>D(p).map(d=>scale(x,d));
const product=(x,y)=>addMap(mulPackets(x[0],y[1]),mulPackets(y[0],x[1]));
const pairedDot=(x,y)=>addMap(bil(x[0],y[1],mulPackets),bil(x[1],y[0],(a,b)=>mulPackets(b,a)));
const vCurvPrimitive=(b,c)=>{
 const fs=[b,c].map(fLinear), bs=[b,c].map(bH), ls=[field(L),field(L)];
 const x=scale(pairedDot([deriv(bs[0],b),deriv(bs[1],c)],[VP,VP]),[zero,frac(-4n)]);
 const y=scale(product(fs,ls),[zero,frac(4n,3n)]);
 const z=scale(pairedDot([VP,VP],[deriv(ls[0],b),deriv(ls[1],c)]),[zero,frac(-2n,3n)]);
 return addMap(addMap(x,y),z);
};
function mGen(x,p){
 let a=new Map();
 if(/^V[0-3]$/.test(x)){
  const j=Number(x[1]);
  put(a,'c',[zero,frac(p[j])]);
  put(a,[bp,bm,bm,bp][j],j%2===0?neg(i):cn(-1n));
 } else if(x===L) {
  const d=D(p);
  put(a,bm,times(i,d[0])); put(a,bp,neg(times(i,d[1])));
 } else if(!['c',bp,bm].includes(x))throw Error('Unknown field: '+x);
 return a;
}
const odd=x=>['c',bp,bm].includes(x);
function diff(f,b,c){
 const out=new Map();
 for(const [k,w] of f){
  const [a,d]=k.split(' ');
  for(const [j,x] of mGen(a,b))put(out,key(j,d),times(w,x));
  for(const [j,x] of mGen(d,c))put(out,key(a,j),times(w,odd(a)?neg(x):x));
 }
 return out;
}
function expectedClass(b,c){
 const a=D(b),d=D(c);
 const det=times(neg(i),plus(times(a[0],d[1]),neg(times(a[1],d[0]))));
 const z=minus(mulPackets(field('c'),bH(c)),mulPackets(bH(b),field('c')));
 return scale(z,times(cn(4n),det));
}
function readRows(rows,b,c){
 const z=new Map();
 for(const row of rows){
  const k=row.fields.map((x,i)=>x.replace(new RegExp('\\(p'+(i+1)+'\\)$'),'')).join(' ');
  for(const [s,i,q,log] of external(termList(row.coefficient),b,c)){
   if(q.some(Boolean)||log)throw Error('Unexpected loop or log symbol');
   const v=cz();v[i]=s;put(z,k,v);
  }
 }
 return z;
}
function ensureZero(p,desc){if(p.size)throw Error(desc+': '+JSON.stringify([...p].map(([k,v])=>[k,show(v)])));}
function audit(data,b,c){
 const hc=readRows(data.rat.free_class,b,c), hr=readRows(data.rat.row,b,c);
 const hp=readRows(data.rat.free_primitive,b,c);
 const hl=readRows(data.log3_2.row,b,c),lp=readRows(data.log3_2.free_primitive,b,c);
 const C=expectedClass(b,c);
 ensureZero(minus(hc,C),'class determinant');
 ensureZero(minus(minus(hr,C),diff(hp,b,c)),'HK rational primitive');
 ensureZero(minus(hl,diff(lp,b,c)),'HK log primitive');
 // Direct raw BMHV class term for O_H=4bb, in Stage 31 fields.
 const rawClass=scale(pairedDot([deriv(bH(b),b),deriv(bH(c),c)],[[field(bp),field(bm)],[field(bp),field(bm)]]),[zero,frac(8n)]);
 const wood=addMap(scale(product([b,c].map(fLinear),[field(L),field(L)]),[zero,frac(4n,3n)]),
   scale(pairedDot([VP,VP],[deriv(field(L),b),deriv(field(L),c)]),[zero,frac(-2n,3n)]));
 const B=addMap(rawClass,diff(wood,b,c));
 const Pb=vCurvPrimitive(b,c);
 ensureZero(minus(minus(B,C),diff(Pb,b,c)),'BMHV projection and exact primitive');
 ensureZero(minus(minus(hr,B),diff(minus(hp,Pb),b,c)),'rational finite matching');
 return {classProbe:show(C.get(key('c',L))??cz()),
         rawHeat:show(hr.get(key('c',L))??cz()),
         rawHeatLog:show(hl.get(key('c',L))??cz()),
         rawBMHV:show(B.get(key('c',L))??cz())};
}
function* grid(dim,degree,prefix=[]) {
 if(dim===0){yield prefix;return;}
 for(let j=0;j<=degree;j++)yield* grid(dim-1,degree-j,[...prefix,BigInt(j)]);
}

const vslots=['V0','V1','V2','V3'];
const eye=n=>Array.from({length:4},(_,i)=>i===n?1n:0n);
const z4=[0n,0n,0n,0n];
const vpCoeff=(a,v)=>VP[a].get(v)??cz();
const compound=(p,q)=>p.map((v,j)=>v+q[j]);
const curv=(p,v)=>times(i,fLinear(p).get(v)??cz());
const nonlin=(v,a)=>a===1?times(i,vpCoeff(0,v)):times(neg(i),vpCoeff(1,v));
function traceComm(A,B,C){
 const mm=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
 const BC=mm(B,C),CB=mm(C,B),Z=mm(A,BC.map((n,j)=>n-CB[j]));
 return Z[0]+Z[3];
}
function liftPhysical(data,ps,vs,a,colors){
 const T=traceComm(...colors);
 let r=cz(),l=cz(),rd=cz(),ld=cz();
 for (const [x,y,k] of [[0,1,T],[1,0,-T]]){
  const p=ps[x],q=compound(ps[y],ps[2]),v=vs[x];
  const H=readRows(data.rat.free_primitive,p,q),J=readRows(data.log3_2.free_primitive,p,q),B=vCurvPrimitive(p,q);
  const pref=times(cn(k),nonlin(vs[y],a)),id=key(v,L);
  r=plus(r,times(pref,minus(B,H).get(id)??cz()));
  l=plus(l,times(pref,neg(J.get(id)??cz())));
  rd=plus(rd,times(pref,plus(times(cn(3n),curv(p,v)),times(cn(-2n),curv(q,v)))));
  ld=plus(ld,times(pref,plus(times(cn(-2n),curv(p,v)),times(cn(-4n),curv(q,v)))));
 }
 for(const [s,t] of [[r,rd],[l,ld]])if(!plus(s,neg(t)).every(([n])=>n===0n))throw Error('Physical nonlinear transport mismatch');
 return [show(r),show(l)];
}
function auditNonlinearPhysical(data){
 const colors=[[0n,1n,0n,0n],[0n,0n,1n,0n],[1n,0n,0n,-1n]];
 const momenta=[[z4,z4,z4]];
 for(let s=0;s<3;s++)for(let j=0;j<4;j++){const ps=[z4,z4,z4];ps[s]=eye(j);momenta.push(ps);}
 let checked=0;
 for(const ps of momenta)for(const v of vslots)for(const w of vslots)for(let a=0;a<2;a++){
   liftPhysical(data,ps,[v,w],a,colors);checked++;
 }
 const probe=liftPhysical(data,[eye(0),eye(1),eye(2)],['V1','V0'],1,colors);
 if(JSON.stringify(probe)!==JSON.stringify([['0','6'],['0','-4']]))throw Error('Unexpected nonlinear test packet');
 return {nonlinearPhysicalChecks:checked,nonlinearProbeRational:probe[0],nonlinearProbeLog:probe[1]};
}

const fs=require('node:fs'),path=require('node:path');
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'../../stage31/oneloop/out/covariant_bb_g2_free_ward.json'),'utf8'));
if(data.log2.free_class.length||data.log3_2.free_class.length)throw Error('Nonzero log class');
for(const k of ['rat','log3_2'])for(const rows of Object.values(data[k]))for(const row of rows)
 for(const [_,i,parts] of termList(row.coefficient))
  if(parts.reduce((s,[x,n])=>s+(/^[bc][0-3]$/.test(x)?n:0),0)>3)throw Error('External degree bound');
for(const a of grid(8,3))audit(data,a.slice(0,4),a.slice(4));
console.log(JSON.stringify({gridNodes:165,...auditNonlinearPhysical(data),...audit(data,[1n,0n,0n,0n],[0n,1n,0n,0n])}));
