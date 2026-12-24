'use strict';
// Replay ordered Wick slots, cycle incidence, Euclidean colour and simplex weights.
// The dimensional pole and Clifford derivation are in the companion note.
const assert = require('node:assert/strict');
const allowed = (x,y) => x===y ? 'LV'.includes(x) : [x,y].sort().join('')==='ab';
const odd = x => 'Lab'.includes(x);
const graphs = (vertices, ext) => {
  const s = vertices.flatMap((v,i) => [...v].map(x=>({x,i})));
  const slots=s.map((_,j)=>j).filter(j=>!ext.includes(j));
  assert.ok(vertices.every((_,i)=>slots.filter(j=>s[j].i===i).length===2));
  const result=[];
  function rec(left,edges,sign) {
    if(!left.length) {
      const reached=new Set([0]);
      for(let n=0;n<vertices.length;n++) for(const [j,k] of edges) {
        if(reached.has(s[j].i)||reached.has(s[k].i)) {reached.add(s[j].i);reached.add(s[k].i);}
      }
      if(reached.size===vertices.length) result.push({edges,sign});
      return;
    }
    const [j,...rest]=left;
    rest.forEach((k,r)=>{
     if(allowed(s[j].x,s[k].x)) {
       const crossings=odd(s[j].x)?rest.slice(0,r).filter(m=>odd(s[m].x)).length:0;
       rec(rest.filter((_,i)=>i!==r),edges.concat([[j,k]]),sign*(-1)**crossings);
     }
    });
  }
  rec(slots,[],1); return result;
};
// mark L,V; BRST c, L, antifield; mixing c',L; current L,V,L.
// Linearize the current with exterior gaugino in last slot; the
// transposed orientation gives the same rule, canceling the action 1/2.
const g=graphs(['LV','aLT','bL','LVL'],[4,9]);
assert.deepEqual(g,[
 {edges:[[0,3],[1,8],[2,5],[6,7]],sign:-1},
 {edges:[[0,6],[1,8],[2,5],[3,7]],sign:1}
]);
// Faddeev--Popov vertex: exterior gaugino has to be at BRST or at mark/mixing.
// BRST rate leaves one internal end; mixing leaves one; mark would
// leave one and has a vanishing physical-momentum hat derivative.
const signs = [1,-1,-1,1,-1,1]; // eps(012), eps(021), eps(102), eps(120), eps(210), eps(201)
const perms = ['012','021','102','120','210','201'];
const C=(a,b,c)=>signs[perms.indexOf(''+a+b+c)]??0;
for(let D=0;D<3;D++) for(let F=0;F<3;F++){
  let k=0;for(let B=0;B<3;B++) for(let A=0;A<3;A++) k+= C(D,B,A)*C(B,A,F);
  assert.equal(k, D===F?2:0);
}
const euclid = (a,b)=>b?euclid(b,a%b):Math.abs(a);
const frac=(a,b)=>{const q=euclid(a,b);return [a/q,b/q]};
const mul=([a,b],[c,d])=>frac(a*c,b*d);
const add=([a,b],[c,d])=>frac(a*d+b*c,b*d);
// Real scalar in front of i: action/Wick/fermion phases cancel overall.
// Mark derivative 2; pole -1/2; centered simplex weights (p+2q)/3;
// two markings /16; physical Q f = -2 E.
// For either chirality, C_{-,+}=-chi on the physical block.
// C^{-1}_{+,-}=1/C_{-,+}=-chi; multiplying chi gives -1.
for(const chi of [1,-1]) assert.equal(chi/(-chi),-1);
const coeff=[[2,1],[-1,2],[1,3],[2,16],[-2,1],[-1,1]].reduce(mul);
assert.deepEqual(coeff,[-1,12]);
assert.deepEqual(add(mul([2,1],coeff),[-1,2]),[-2,3]);
console.log('BMHV mixing replay: 2 cycles, ordered Wick signs, SU(2) colour and -1/12, -2/3 checked.');
