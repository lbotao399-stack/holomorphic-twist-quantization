// Independent exact recontraction of pinned Stage 36 diagram records.
const ext=["C","D","E","G"], SCALE=384;
function plus(M,k,a,b){let v=M.get(k)||[0,0],x=v[0]+a,y=v[1]+b;if(!Number.isSafeInteger(x)||!Number.isSafeInteger(y))throw Error("unsafe integer");if(x||y)M.set(k,[x,y]);else M.delete(k);}
function mult([a,b],[c,d]){return [a*c+3*b*d,a*d+b*c];}
const per=[[0,1,2,1],[0,2,1,-1],[1,0,2,-1],[1,2,0,1],[2,0,1,1],[2,1,0,-1]];
function tensor(size){
 const f=size===2?[[1,2,3,2,0]]:[[1,2,3,2,0],[1,4,7,1,0],[1,5,6,-1,0],[2,4,6,1,0],[2,5,7,1,0],[3,4,5,1,0],[3,6,7,-1,0],[4,5,8,0,1],[6,7,8,0,1]];
 return f.flatMap(([x,y,z,a,b])=>per.map(([i,j,k,sgn])=>{const q=[x,y,z];return [[q[i],q[j],q[k]],[sgn*a,sgn*b]];}));
}
function evaluator(size,external=ext){
 const U=tensor(size), dim=size*size-1, cache=new Map();
 return function color(fs,ds){
  const key=JSON.stringify([fs,ds]);if(cache.has(key))return cache.get(key);
  const parents={};function r(x){return parents[x]===undefined?x:r(parents[x]);}
  const opDelta=fs.flat().concat(ds.flat()).some(x=>x==="A"||x==="B")?[["A","B"]]:[];
  for(const [x,y] of [...opDelta,...ds])if(r(x)!==r(y))parents[r(y)]=r(x);
  const f=fs.map(row=>row.map(r)),ex=external.map(r);
  if(f.some(v=>new Set(v).size!==3)){const e=[];cache.set(key,e);return e;}
  const out=new Map(),assigned={};
  const missing=[...new Set(ex.filter(x=>!f.flat().includes(x)))];
  function finish(i,[a,b]){
   if(i===missing.length){plus(out,ex.map(x=>assigned[x]).join(""),a,b);return;}
   for(let j=1;j<=dim;j++){assigned[missing[i]]=j;finish(i+1,[a,b]);}
   delete assigned[missing[i]];
  }
  function step(i,w){
   if(i===f.length){finish(0,w);return;}
   const names=f[i];
   for(const [vals,v] of U){
    if(names.some((x,j)=>assigned[x]!==undefined&&assigned[x]!==vals[j]))continue;
    const fresh=names.filter(x=>assigned[x]===undefined);
    names.forEach((x,j)=>assigned[x]=vals[j]);step(i+1,mult(w,v));
    for(const x of fresh)delete assigned[x];
   }
  }
  const involved=new Set([...f.flat(),...ex]);
  const closed=[...new Set([...opDelta.flat(),...ds.flat()].map(r))].filter(x=>!involved.has(x)).length;
  step(0,[dim**closed,0]);const arr=[...out];cache.set(key,arr);return arr;
 };
}
function pol(s){
 if(s==="0")return [];
 const out=[];
 for(const term of s.replace(/^/,"+").replace(/^\+-/,"-").match(/[+-]\s*[^+-]+/g)){
  let t=term.slice(1).trim();
  const pref=/^(\d+)\*/.exec(t),suf=/\/(\d+)$/.exec(t);
  let n=pref?+pref[1]:1;
  if(pref)t=t.slice(pref[0].length);
  const den=suf?+suf[1]:1;
  if(suf)t=t.slice(0,-suf[0].length);
  const factors=t.replace(/(\w+)\*\*(\d+)/g,(_,a,b)=>Array(+b).fill(a).join("*")).split("*");
  const nf=factors.filter(z=>z!=="I");
  if(SCALE%den||nf.some(z=>!/^\w+$/.test(z))||factors.length-nf.length>1)throw Error("noncanonical input "+term);
  out.push([nf.sort().join("*"),(term[0]==="-"?-1:1)*n*(SCALE/den),factors.length-nf.length]);
 }
 return out;
}
function same(a,b){
 if(a.size!==b.size)return false;
 return [...a].every(([k,[x,y]])=>b.get(k)?.[0]===x&&b.get(k)?.[1]===y);
}
function scaled(M,n){return new Map([...M].map(([k,[x,y]])=>[k,[x*n,y*n]]).filter(([k,[x,y]])=>x||y));}

const perm=x=>x.length===0?[[]]:x.flatMap((a,i)=>perm(x.filter((_,j)=>i!==j)).map(p=>[a,...p]));
function vertices(order, size, color) {
 let id=0;
 const leaf=(kind,a)=>c=>{const k="_"+id++;return [[1,[[c,k]],[{c:k,kind,a,der:[]}]]];};
 const V=a=>leaf("Vp",a),Y=a=>leaf("Lb",a);
 const add=(...f)=>x=>f.flatMap(v=>v(x));
 const sc=(s,f)=>x=>f(x).map(([c,g,w])=>[s*c,g,w]);
 const D=(a,f)=>x=>f(x).flatMap(([c,g,w])=>w.map((_,i)=>[c,g,w.map((v,j)=>i===j?{...v,der:[...v.der,a]}:v)]));
 const br=(f,h)=>x=>{const a="_"+id++,b="_"+id++;return f(a).flatMap(([c,g,w])=>h(b).map(([d,i,v])=>[c*d,[[x,a,b],...g,...i],[...w,...v]]));};
 const nab=(a,f)=>add(D(a,f),br(V(a),f));
 const F=add(D(0,V(1)),sc(-1,D(1,V(0))),br(V(0),V(1)));
 const E=add(nab(0,Y(1)),sc(-1,nab(1,Y(0))));
 const ct=(f,h)=>x=>f(x).flatMap(([c,g,w])=>h(x).map(([d,i,v])=>[c*d,[...g,...i],[...w,...v]]));
 const T1=add(ct(nab(0,F),Y(1)),sc(-1,ct(nab(1,F),Y(0))));
 const T2=ct(F,E);
 const T3=add(ct(V(0),nab(1,E)),sc(-1,ct(V(1),nab(0,E))));
 const T4=sc(2,ct(br(V(0),V(1)),E));
 return [T1,T2,T3,T4].map(op=>{
 const out=new Map();
 for(const [n,fs,legs] of op("xroot")){
  if(legs.length!==order)continue;
  if(fs.filter(x=>x.length===3).length!==order-2)throw Error("candidate degree");
  const li=legs.filter(x=>x.kind==="Lb"),vs=legs.filter(x=>x.kind==="Vp");
  if(li.length!==1)throw Error("spinor count");
  for(const seq of perm(vs)){
    const vals=[li[0],...seq],col=Object.fromEntries(vals.map((a,i)=>[a.c,ext[i]]));
    if(Object.keys(col).length!==vals.length)throw Error("missing leaf aliases");
    const mon=vals.flatMap((l,i)=>[l.kind+i+"_"+l.a,...l.der.map(a=>"pp"+i+"_"+a)]).sort().join("*");
    const m=vals.reduce((q,l)=>q+l.der.length,0);
    if(m!==4-order)throw Error("bad ext grade");
    for(const [c,[x,y]] of color(fs.filter(a=>a.length===3).map(a=>a.map(b=>col[b]??b)),fs.filter(a=>a.length===2).map(a=>a.map(b=>col[b]??b))))
      plus(out,c+"|"+mon,n*SCALE*x*(m===2?-1:1),n*SCALE*y*(m===2?-1:1));
  }
 }
 return out;
 });
}
function auditAll(raw2,raw4,size){
 let report=[];
 for(const order of [2,3,4]){
  const color=evaluator(size,ext.slice(0,order)), out=new Map(), pole=new Map(), splits=[new Map(),new Map(),new Map()];
  const raw=order===2?raw2.g2_LV:order===3?raw2.g3_LVV:raw4.g4_LVVV;
  const count={2:14,3:110,4:588}[order];
  if(Object.keys(raw).length!==count)throw Error("source cardinality");
  if(order===3&&Object.keys(raw2.g3_LVV_D0).length ||order===4&&Object.keys(raw4.g4_LVVV_D0).length)throw Error("unexpected double insertion");
  for(const [name,v] of Object.entries(raw)){
   const ins=name.split(" :: ")[1].split(",")[0];
   const type=(ins.match(/_nl/g)||[]).length;
   for(const [sig,p] of Object.entries(v)){
    const [f,d]=JSON.parse(sig);if(f.length!==order)throw Error("degree");
    const col=color(f,d);
    for(const [m,n,i] of pol(p.fin)){
     if(i!==order%2)throw Error("expected common Fourier phase");
     for(const [c,[x,y]] of col){plus(out,c+"|"+m,n*x,n*y);plus(splits[type],c+"|"+m,n*x,n*y);}
    }
    for(const [m,n,i] of pol(p.pole))for(const [c,[x,y]] of col)plus(pole,c+"|"+m,n*x,n*y);
   }
  }
  const [t1,t2,t3,t4]=vertices(order,size,color), targets={2:[12,4,-2,0],3:[9,-2,1,0],4:[12,4,-2,1.5]}[order];
  const target=new Map();
  [t1,t2,t3,t4].forEach((t,i)=>{for(const [k,[x,y]] of t)plus(target,k,-2*size*targets[i]*x,-2*size*targets[i]*y);});
  if(pole.size||!same(scaled(out,6),target)){
   const v=scaled(out,6); let diff=[...new Set([...v.keys(),...target.keys()])].filter(k=>JSON.stringify(v.get(k))!==JSON.stringify(target.get(k)));
   throw Error(JSON.stringify({size,order,out:out.size,target:target.size,diff:diff.slice(0,4).map(k=>[k,v.get(k),target.get(k)])}));
  }
  if(order===4){
   for(let i=0;i<3;i++)if(!same(scaled(splits[i],6),scaled(t1,-size*[7,-19,30][i])))throw Error("split");
  }
  report.push([size,order,count,out.size,pole.size]);
 }
 return report;
}

if (typeof require !== "undefined" && require.main === module) {
 const fs = require("node:fs"), crypto = require("node:crypto");
 const paths=process.argv.slice(2);
 if(paths.length!==2)throw Error("Usage: node replay-bmhv-bb-stage36-exact.js ff_offshell.json ff4_offshell.json");
 const pins=["8dd94462a835d4e06a483058c1ad3eb2dd62e9b8","ef0d1b49eb436adc8143c488539bbcf66d309397"];
 const data=paths.map((p,i)=>{
   const raw=fs.readFileSync(p), id=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
   if(id!==pins[i])throw Error("Wrong pinned input "+p+": "+id);
   return JSON.parse(raw.toString("utf8"));
 });
 console.log(JSON.stringify({columns:["N","g degree","diagram records","nonzero color/kinematic monomials","nonzero pole terms"],results:[...auditAll(...data,2),...auditAll(...data,3)]},null,2));
}
