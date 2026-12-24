// Exact Majorana-matrix test of the two tree sewings at rigid degree two.
const assert=require("node:assert/strict");
const z=[0,0],o=[1,0],i=[0,1],j=[0,-1],n=[-1,0];
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const cprod=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const scale=(a,r)=>a.map(x=>r*x||0);
const id=Array.from({length:4},(_,a)=>Array.from({length:4},(_,b)=>a===b?o:z));
const add=(a,b)=>a.map((x,u)=>x.map((v,w)=>plus(v,b[u][w])));
const mul=(a,b)=>a.map(x=>x.map((_,j)=>x.map((v,k)=>cprod(v,b[k][j])).reduce(plus,z)));
const ms=(a,r)=>a.map(row=>row.map(v=>scale(v,r)));
const cm=(a,r)=>a.map(row=>row.map(v=>cprod(v,r).map(x=>x||0)));
const sigma=[[[j,z],[z,j]],[[z,o],[o,z]],[[z,j],[i,z]],[[o,z],[z,n]]];
const gamma=sigma.map((m,k)=>m.map(row=>[z,z,...row])
  .concat(m.map(row=>[...row.map(v=>scale(v,k===0?1:-1)),z,z])));
for(let a=0;a<4;a++)for(let b=0;b<4;b++)
  assert.deepEqual(add(mul(gamma[a],gamma[b]),mul(gamma[b],gamma[a])),ms(id,a===b?-2:0));
// An antisymmetric charge matrix. Inserting C on the left and its inverse
// on the right implements the Majorana covariance; cancellation is basis-independent.
const C=[[z,o,z,z],[n,z,z,z],[z,z,z,o],[z,z,n,z]];
const Ci=ms(C,-1);
assert.deepEqual(mul(C,Ci),id);
const matrix=v=>v.map((x,k)=>ms(gamma[k],x)).reduce(add);
const vectors=[[1,2,3,4],[2,0,1,0],[-2,3,2,-1],[0,0,2,2]];
let checks=0;
for(const p of vectors)for(const V of vectors){
  const Pnum=mul(cm(matrix(p),i),Ci);
  const D0=mul(C,cm(matrix(p),i));
  const norm=p.reduce((a,x)=>a+x*x,0);
  const M=mul(C,matrix(V));
  assert.deepEqual(mul(D0,Pnum),ms(id,norm));
  const [A,B]=[2,5]; // deliberately unequal
  const indirect=ms(mul(mul(D0,Pnum),M),-A);
  const direct=ms(M,B*norm);
  assert.deepEqual(add(direct,indirect),ms(M,(B-A)*norm));
  assert.deepEqual(add(ms(M,A*norm),indirect),ms(id,0));
  checks++;
}
console.log(JSON.stringify({clifford_checks:16,nonexceptional_tree_sewing_checks:checks,amputated_residual:"(B-A) M"},null,2));
