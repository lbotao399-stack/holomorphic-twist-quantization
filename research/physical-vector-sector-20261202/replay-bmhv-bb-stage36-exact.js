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
  const [t1,t2,t3,t4]=vertices(order,size,color), targets={2:[12,4,-2,0],3:[12,4,-2,1.5],4:[12,4,-2,1.5]}[order];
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


// Check that every stored color polynomial lies in the universal cyclic trace space.
function checkColorSpace(raw2,raw4,ct) {
 const ext=["C","D","E","G"], counts={};
 for(const [raw,key,N] of [[raw2,"g2_LV",2],[raw2,"g3_LVV",3],[raw4,"g4_LVVV",4],...(ct?[[ct,"g2_VV",2],[ct,"g3_VVV",3]]:[])]){
  let n=0;
  for(const rows of Object.values(raw[key]))for(const sig of Object.keys(rows)){
   const [f,d]=JSON.parse(sig),p={};const q=x=>p[x]===undefined?x:q(p[x]);
   if(f.flat().concat(d.flat()).some(x=>x==="A"||x==="B"))p.B="A";
   for(const [a,b] of d)if(q(a)!==q(b))p[q(b)]=q(a);
   const es=ext.slice(0,N).map(q),inc=new Map();
   for(const [i,row] of f.entries())for(const x of row.map(q)){const a=inc.get(x)||[];a.push(i);inc.set(x,a);}
   const visit=new Set([0]);
   for(let j=0;j<f.length;j++)for(const a of inc.values())if(a.some(i=>visit.has(i)))for(const i of a)visit.add(i);
   if(f.length!==N||d.flat().some(x=>!inc.has(q(x)))||new Set(es).size!==N||
      es.some(x=>inc.get(x)?.length!==1)||[...inc].some(([x,a])=>a.length!==(es.includes(x)?1:2))||
      visit.size!==N)throw Error("non-unicyclic color graph "+sig);
   n++;
  }
  counts[key]=n;
 }
 // tr(ad_a ad_b ad_c ad_d) for SU(2), with epsilon structure constants.
 const tr=(a,b,c,d)=>+(a===b&&c===d)+ +(a===d&&b===c);
 const X=[[0,0,1,1],[0,1,0,1],[0,1,1,0]].map(([a,b,c,d])=>[
   tr(a,b,c,d),tr(a,b,d,c),tr(a,c,b,d)
 ]);
 const det=X[0][0]*(X[1][1]*X[2][2]-X[1][2]*X[2][1])-
           X[0][1]*(X[1][0]*X[2][2]-X[1][2]*X[2][0])+
           X[0][2]*(X[1][0]*X[2][1]-X[1][1]*X[2][0]);
 if(Math.abs(det)!==2)throw Error("trace independence");
 return {counts,traceTestMatrix:X,determinant:det};
}


function inputAudit(raw,N) {
 const out=[];
 for(const n of [2,3]){
  const labs=["C","D","E"].slice(0,n);
  const color=evaluator(N,labs), obs=new Map(), want=new Map();
  const channel=raw[n===2?"g2_VV":"g3_VVV"];
  for(const record of Object.values(channel))for(const [sig,v] of Object.entries(record)){
   const [f,d]=JSON.parse(sig), cc=color(f,d);
   for(const [m,k,i] of pol(v.pole)){
    if(i!==n%2)throw Error("phase");
    for(const [c,[x,y]] of cc)plus(obs,c+"|"+m,k*x,k*y);
   }
  }
  const make=(color,parts,n)=>{for(const [c,[x,y]] of color)plus(want,c+"|"+parts.sort().join("*"),n*SCALE*x,n*SCALE*y);};
  if(n===2)for(const a of [0,1])for(const b of [0,1])
   make(color([],[[labs[0],labs[1]]]),["Vp0_"+(1-a),"pp0_"+a,"Vp1_"+(1-b),"pp1_"+b],-8*N*(-1)**(a+b));
  if(n===3)for(const [a,b,d] of perm([0,1,2]))for(const j of [0,1])
   make(color([[labs[a],labs[b],labs[d]]],[]),["Vp"+a+"_"+(1-j),"pp"+a+"_"+j,"Vp"+b+"_0","Vp"+d+"_1"],6*N*(-1)**j);
  if(!same(obs,want)){
    const diff=[...new Set([...obs.keys(),...want.keys()])].filter(k=>JSON.stringify(obs.get(k))!==JSON.stringify(want.get(k)));
    throw Error(JSON.stringify({n,N,obs:obs.size,want:want.size,sample:diff.slice(0,4).map(k=>[k,obs.get(k),want.get(k)])}));
  }
  out.push([n,Object.keys(channel).length,obs.size]);
 }
 return out;
}

if (typeof require !== "undefined" && require.main === module) {
 const fs = require("node:fs"), crypto = require("node:crypto");
 const paths=process.argv.slice(2);
 if(paths.length!==2&&paths.length!==3)throw Error("Usage: node replay-bmhv-bb-stage36-exact.js ff_offshell.json ff4_offshell.json [ct_offshell.json]");
 const pins=["8dd94462a835d4e06a483058c1ad3eb2dd62e9b8","ef0d1b49eb436adc8143c488539bbcf66d309397","054fbf74d308d088e7677a35dc891a16c94a846f"];
 const data=paths.map((p,i)=>{
   const raw=fs.readFileSync(p), id=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
   if(id!==pins[i])throw Error("Wrong pinned input "+p+": "+id);
   return JSON.parse(raw.toString("utf8"));
 });
 console.log(JSON.stringify({columns:["N","g degree","diagram records","nonzero color/kinematic monomials","nonzero pole terms"],colorSpace:checkColorSpace(...data),results:[...auditAll(data[0],data[1],2),...auditAll(data[0],data[1],3)],incomingPoleCheck:data[2]?[inputAudit(data[2],2),inputAudit(data[2],3)]:null},null,2));
}
