const assert=require("node:assert/strict");
const fs=require("node:fs"),vm=require("node:vm");
const [helper,input]=process.argv.slice(2);
const {evaluator,pol,plus,same,scaled,SCALE}=vm.runInNewContext(
  fs.readFileSync(helper,"utf8")+"\n;({evaluator,pol,plus,same,scaled,SCALE})");
const data=JSON.parse(fs.readFileSync(input,"utf8"));
assert.equal(Object.keys(data.source_antifield).length,2);
assert.equal(Object.keys(data.bulk_antifield).length,0);
assert.equal(data.box_null_angular_tensor,true);
assert.deepEqual(Object.values(data.hatted_attachments_before_contraction).sort((a,b)=>a-b),[4,8,8]);
for(const N of [2,3]){
 const color=evaluator(N,["C","D","E"]),obs=new Map(),tree=new Map();
 for(const rows of Object.values(data.source_antifield))for(const [sig,p] of Object.entries(rows)){
   for(const [m,k,ph] of pol(p)){
     assert.equal(ph,1);
     for(const [c,[a,b]] of color(...JSON.parse(sig)))plus(obs,c+"|"+m,2*k*a,2*k*b);
   }
 }
 for(const [c,[a,b]] of color([["C","D","E"]],[])){
   plus(tree,c+"|D0*Vp1_0*Vp2_1",SCALE*a,SCALE*b);
   plus(tree,c+"|D0*Vp1_1*Vp2_0",-SCALE*a,-SCALE*b);
 }
 assert.ok(same(obs,scaled(tree,-N)));
 console.log(JSON.stringify({N,colour_polarization_coefficients:obs.size,hat_triangle_over_tree_and_Cadj:-1/4,hat_box_over_tree_and_Cadj:0}));
}
