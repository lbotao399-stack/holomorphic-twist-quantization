// Exact spin/pole checks and numerical scalar-integral controls for two exterior minus antifields.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const vm = require("node:vm");
const [colourScript,rawFile] = process.argv.slice(2);
const sum = (a,b) => [a[0]+b[0],a[1]+b[1]];
const times = (a,b) => [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const scale = (a,n) => a.map(x=>n*x||0);
const minus=(a,b)=>sum(a,scale(b,-1)).map(x=>x||0);
const dot=(a,b)=>a.map((v,i)=>times(v,b[i])).reduce(sum,[0,0]).map(x=>x||0);
const mat=(m,n,i,j)=>dot(m[i],n.map(r=>r[j]));
const Z=[0,0], E=[1,0], I=[0,1], N=scale(E,-1), J=scale(I,-1);
const sig=[[[J,Z],[Z,J]],[[Z,E],[E,Z]],[[Z,J],[I,Z]],[[E,Z],[Z,N]]];
const sb=sig.map((a,m)=>a.map(r=>r.map(v=>scale(v,m===0?1:-1))));
const plus=Array.from({length:2},(_,i)=>sig.map(s=>s[0][i]));
const down=Array.from({length:2},(_,i)=>sig.map(s=>s[1][i]));
const M=plus.map(p=>down.map(q=>dot(p,q)));
assert.deepEqual(down.map(p=>down.map(q=>dot(p,q))),[[Z,Z],[Z,Z]]);
assert.deepEqual(plus.map(p=>plus.map(q=>dot(p,q))),[[Z,Z],[Z,Z]]);
assert.deepEqual(M,[[Z,[-2,0]],[[2,0],Z]]);
for(let m=0;m<4;m++)for(let n=0;n<4;n++){
  // Sum of the two antisymmetric Lorentz orientations in -i(Sigma xi)_- F.
  const bulk=times(I,scale(minus(mat(sig[m],sb[n],1,0),mat(sig[n],sb[m],1,0)),1/2));
  const fld=times(I,minus(times(down[0][m],down[1][n]),times(down[0][n],down[1][m])));
  assert.deepEqual(bulk.map(x=>x||0),fld.map(x=>x||0));
}
const {evaluator,pol,SCALE}=vm.runInNewContext(fs.readFileSync(colourScript,"utf8")+
  "\n;({evaluator,pol,SCALE})");
const packet=JSON.parse(fs.readFileSync(rawFile,"utf8"));
assert.equal(Object.keys(packet.two_bulk).length,0);
assert.equal(Object.keys(packet.source_and_bulk).length,2);
for(const N of [2,3]){
  const color=evaluator(N,["C","D"]);
  for(const [label,rows] of Object.entries(packet.source_and_bulk)){
    assert.match(label,/rigid_minus_antifield/);
    assert.equal(Object.keys(rows).length,1);
    for(const [key,value] of Object.entries(rows)){
      const out=color(...JSON.parse(key));
      assert.equal(out.length,N*N-1);
      const term=pol(value);
      assert.equal(JSON.stringify(term),JSON.stringify([["D0*D1",-2*SCALE,0]]));
      for(const [ab,[coef,sqrt3]] of out)
        assert.ok(ab[0]===ab[1] && coef===4*N && sqrt3===0);
    }
  }
}
// Integrate the finite scalar bubble by x=u²/2 after using x↔1−x.
function finite(a){
  const n=20000;
  let v=0;
  for(let k=1;k<=n;k++){
    const u=k/n, x=u*u/2;
    v+=2*u*(-Math.log(a*x*(1-x)))*(k===n?1:k%2?4:2);
  }
  return v/(3*n);
}
const tests=[[1,4],[2,9]].map(([a,b])=>{
  const actual=(finite(a)+finite(b))/2;
  const expected=2-(Math.log(a)+Math.log(b))/2;
  assert.ok(Math.abs(actual-expected)<1e-7);
  return {p_squared_over_mu_squared:a,q_squared_over_mu_squared:b,average_scalar_finite:actual,error:actual-expected};
});
console.log(JSON.stringify({ordinary_pole_per_assignment_relative_to_tree_over_Cadj:-2,
  barred_minus_metric_zero:true,spin_vertex_equal:true,tests},null,2));
