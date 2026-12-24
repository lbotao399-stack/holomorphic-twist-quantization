// Exact Gaussian-rational color and momentum-free polynomial audit.
const fs=require("node:fs"),vm=require("node:vm");
const {evaluator,pol,plus,same,scaled,SCALE:legacyScale}=vm.runInNewContext(
  fs.readFileSync(process.argv[3]||"stage36-color.js","utf8")+
  "\n;({evaluator,pol,plus,same,scaled,SCALE})");
const raw=JSON.parse(fs.readFileSync(process.argv[2]||"out/bb-ordinary-quartic-source-pole.json"));
const packed=Object.values(Object.values(raw)[0])[0] instanceof Array;
const SCALE=packed?393216:legacyScale;
function terms(value){
  if(!packed)return pol(value);
  return value.map(([id,coef])=>[Array.from({length:4},(_,i)=>{
    const x=(id>>(2*(3-i)))&3;
    return "V"+(x<2?"p":"m")+i+"_"+(x%2);
  }).sort().join("*"),coef,0]);
}
const labels=["C","D","E","G"];
function perms(v){return v.length?v.flatMap((a,j)=>perms(v.filter((_,i)=>i!==j)).map(w=>[a,...w])):[[]];}
const signatures=new Set(Object.values(raw).flatMap(Object.keys));
if(Object.keys(raw).length!==174 || signatures.size!==32304) throw Error("incomplete ring census");
for(const signature of signatures){
  const [f,d]=JSON.parse(signature), parent={};
  const root=x=>parent[x]===undefined?x:root(parent[x]);
  for(const [a,b] of [["A","B"],...d])if(root(a)!==root(b))parent[root(b)]=root(a);
  const F=f.map(row=>row.map(root)), counts={};
  if(F.length!==4 || F.some(t=>new Set(t).size!==3)) throw Error("bad trivalent vertices");
  for(const x of F.flat())counts[x]=(counts[x]||0)+1;
  const outer=new Set(labels.map(root)), reached=new Set(F[0]);
  for(let j=0;j<4;j++) for(const t of F) if(t.some(x=>reached.has(x))) t.forEach(x=>reached.add(x));
  if(outer.size!==4 || labels.some(x=>counts[root(x)]!==1) ||
     Object.entries(counts).some(([x,k])=>!reached.has(x)||k!==(outer.has(x)?1:2))) throw Error("not a four-leaf one-cycle graph");
}
const N0=Number(process.argv[4]||2);
if(N0!==2 && N0!==3)throw Error("select SU(2) or SU(3)");
for(const N of [N0]){
  const color=evaluator(N,labels), residue=new Map(), tree=new Map(), families=new Map();
  for(const [graph,record] of Object.entries(raw)){
    const key=graph.split(" :: ")[0].split("|").sort().join("|");
    if(!families.has(key))families.set(key,new Map());
    for(const [signature,value] of Object.entries(record)){
      const [f,d]=JSON.parse(signature);
      for(const [mon,k,i] of terms(value)){
        if(i)throw Error("Unexpected imaginary phase: "+graph);
        for(const [c,[a,b]] of color(f,d)){
          plus(residue,c+"|"+mon,k*a,k*b);
          plus(families.get(key),c+"|"+mon,k*a,k*b);
        }
      }
    }
  }
  for(const [a,b,c,d] of perms([0,1,2,3])){
    const mon=["Vp"+a+"_0","Vp"+b+"_1","Vp"+c+"_0","Vp"+d+"_1"].sort().join("*");
    for(const [ids,[x,y]] of color([["A",labels[a],labels[b]],["B",labels[c],labels[d]]],[]))
      plus(tree,ids+"|"+mon,-SCALE*x/4,-SCALE*y/4);
  }
  const ratio=-8*N;
  if(!same(residue,scaled(tree,ratio))){
    const w=scaled(tree,ratio);
    for(const [k,v] of new Map([...residue,...w])) if(JSON.stringify(residue.get(k))!==JSON.stringify(w.get(k))){
      console.error(N,k,residue.get(k),w.get(k));break;
    }
    throw Error("quartic residue does not match independently expanded tree");
  }
  const key="1212|Vp0_0*Vp1_1*Vp2_0*Vp3_1";
  console.log(JSON.stringify({N,records:Object.keys(raw).length,terms:residue.size,ratio,
    treeWitness:tree.get(key),residueWitness:residue.get(key),
    familyWitness:[...families].map(([f,m])=>[f,m.get(key)||[0,0],m.size]),integerScale:SCALE}));
}
