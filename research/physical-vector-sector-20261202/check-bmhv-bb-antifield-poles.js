// Exact color/polarization check against the tree source, not a fitted projection.
const fs=require("node:fs"),vm=require("node:vm");
const {evaluator,pol,plus,same,scaled,SCALE}=vm.runInNewContext(
 fs.readFileSync(process.argv[2]||"stage36-color.js","utf8")+"\n;({evaluator,pol,plus,same,scaled,SCALE})");
const index=process.argv[3]||"out";
const read=f=>JSON.parse(fs.readFileSync(index+"/"+f+".json"));
const S=read("bb-antifield-ordinary-pole"),B=read("bb-antifield-ordinary-bulk-pole"),
 F=read("bb-two-antifield-ordinary-pole");
function gather(color,data,weight,phase){
 const out=new Map();
 for(const v of Object.values(data)){
  for(const [word,s] of Object.entries(v)){
    for(const [m,k,i] of pol(s)){
     if(i!==phase)throw Error("Unexpected Fourier phase");
     for(const [c,[x,y]] of color(...JSON.parse(word)))plus(out,c+"|"+m,k*x*weight,k*y*weight);
    }
  }
 }
 return out;
}
function merge(m,n){const p=new Map(m);for(const [k,[a,b]] of n)plus(p,k,a,b);return p;}
function inspect(N,lab,s,b,nlegs,phase,treeRows,expected){
 const color=evaluator(N,["C","D","E"].slice(0,nlegs));
 const first=gather(color,s,2,phase),second=gather(color,b,1,phase), total=merge(first,second),tree=new Map();
 for(const [f,d,mon,sign] of treeRows)
   for(const [colors,[a,b]] of color(f,d))plus(tree,colors+"|"+mon,sign*SCALE*a,sign*SCALE*b);
 const witness=tree.keys().next().value, denom=tree.get(witness)[0];
 if(!denom)throw Error("empty witness");
 const reports={N,lab,phase,tree:tree.size,first:first.size,second:second.size,sum:total.size,
  firstRatio:(first.get(witness)?.[0]||0)/denom,secondRatio:(second.get(witness)?.[0]||0)/denom,
  sumRatio:(total.get(witness)?.[0]||0)/denom,matches: same(total,scaled(tree,expected*4*N)),
  independentAntifieldMomentum:[...total.keys()].filter(k=>k.includes("pp0_")||k.includes("pm0_")).length};
 console.log(JSON.stringify(reports));
 if(!reports.matches) {
   const t=scaled(tree,expected*4*N);
   const keys=[...new Set([...total.keys(),...t.keys()])].filter(k=>JSON.stringify(total.get(k))!==JSON.stringify(t.get(k)));
   console.log(JSON.stringify(keys.slice(0,3).map(k=>[k,total.get(k),t.get(k)])));
   process.exitCode=1;
 }
}
for(const N of [2,3]){
 inspect(N,"g2, one antifield",S.g2,B.g2,2,0,[
   [[],[["C","D"]],"D0*Vp1_1*pp1_0",-1],
   [[],[["C","D"]],"D0*Vp1_0*pp1_1",1]],-4);
 inspect(N,"g3, one antifield",S.g3,B.g3,3,1,[
   [[["C","D","E"]],[],"D0*Vp1_0*Vp2_1",1],
   [[["C","D","E"]],[],"D0*Vp1_1*Vp2_0",-1]],-3);
 inspect(N,"g2, two antifields",F.source_and_bulk,F.two_bulk,2,0,[
   [[],[["C","D"]],"D0*D1",2]],-4);
}
