'use strict';
// Exact integer arithmetic in the matrix-unit basis of sl(3).
const n = 3;
const zero = () => Array(n*n).fill(0);
const unit = (i,j) => { const m=zero(); m[n*i+j]=1; return m; };
const add = (a,b) => a.map((x,i)=>x+b[i]);
const sub = (a,b) => a.map((x,i)=>x-b[i]);
const mul = (a,b) => a.map((_,ij)=>{
  const i=Math.floor(ij/n), j=ij%n;
  let x=0; for(let k=0;k<n;k++) x+=a[n*i+k]*b[n*k+j]; return x;
});
const br = (a,b) => sub(mul(a,b),mul(b,a));
const pair = (a,b) => a.reduce((s,x,ij)=>s+x*b[n*(ij%n)+Math.floor(ij/n)],0);
const color = (a,b,x,y,z) => -pair(add(br(z,br(y,br(x,a))),br(x,br(y,br(z,a)))),b);
const requireEqual = (a,b) => {
  if (JSON.stringify(a)!==JSON.stringify(b)) throw Error(JSON.stringify({a,b}));
};
const h1=sub(unit(0,0),unit(1,1)), h2=sub(unit(1,1),unit(2,2));
const basis=[h1,h2];
for(let i=0;i<n;i++) for(let j=0;j<n;j++) if(i!==j) basis.push(unit(i,j));
let count=0;
for(const a of basis) for(const b of basis) {
  const ab=br(a,b);
  for(const c of basis) for(const d of basis) for(const e of basis) {
    const sc=color(a,b,d,c,e), sd=color(a,b,c,d,e), se=color(a,b,c,e,d);
    requireEqual(sc-sd,-pair(br(e,br(c,d)),ab));
    requireEqual(sc-se,-pair(br(br(e,c),d),ab));
    // Coefficients in the order a^2, ab, b^2, with denominator 6.
    const original=[-sc-sd+2*se,10*sc+7*sd+7*se,-sc+2*sd-se];
    const sum=sc+sd+se;
    requireEqual(original,[3*se-sum,7*sum+3*sc,3*sd-sum]);
    count++;
  }
}
const c=unit(0,1), d=unit(1,2), e=unit(2,0);
// Read the two unchanged marked-ring exports. Contract the two repeated
// indices using the actual trace metric, not an orthonormal assumption.
const fs = require('node:fs');
const path = require('node:path');
const datasets = ['partial','connection'].map(mode => JSON.parse(fs.readFileSync(
  path.join(__dirname, 'out', 'probe-' + mode + '-powers.json'), 'utf8')));
const dualScaled = basis.map((v,i) => {
  if (i===0) return add(add(h1,h1),h2);
  if (i===1) return add(h1,add(h2,h2));
  const transpose = v.map((_,k) => v[n*(k%n)+Math.floor(k/n)]);
  return transpose.map(x => 3*x);
});
for (let i=0;i<8;i++) for(let j=0;j<8;j++)
  requireEqual(pair(basis[i],dualScaled[j]),3*Number(i===j));
const f = ([x,y,z], values) => pair(br(values[x],values[y]),values[z]);
function contractionScaled(triples, values) {
  let sum=0;
  for(let i=0;i<8;i++) for(let j=0;j<8;j++) {
    const vertices = {...values,x0:basis[i],x1:basis[j]};
    const loop = {...values,x0:dualScaled[i],x1:dualScaled[j]};
    sum += f(triples[0],vertices)*f(triples[1],vertices)*f(triples[2],loop);
  }
  return sum; // Nine times the contraction (two inverse metrics).
}
function project(dataset, values) {
  const swap={...values,A:values.B,B:values.A};
  const ans = [0,0,0];
  for (const [powers, terms] of dataset) {
    for(const [key, coeff] of Object.entries(terms)) {
      const [triples,deltas]=JSON.parse(key);
      const [num,den]=coeff.split('/').map(Number);
      if(deltas.length || (6%den!==0) || triples.map(t=>t.join('').replace(/[ABCDE]/g,'X')).join('|')!=='XXx0|XXx1|Xx0x1')
        throw Error('Unexpected export format');
      ans[2-powers[0]] += (6/den)*num*(contractionScaled(triples,values)-contractionScaled(triples,swap));
    }
  }
  return ans; // 54 times the relative coefficient.
}
const projected=datasets.map(ds => project(ds,{A:h1,B:h2,C:c,D:d,E:e}));
requireEqual(projected,[[162,324,162],[-162,324,-162]]);
requireEqual(br(h1,h2),zero());
const sc=color(h1,h2,d,c,e), sd=color(h1,h2,c,d,e), se=color(h1,h2,c,e,d);
requireEqual([sc,sd,se],[3,3,3]);
const sum=sc+sd+se;
// Each row is [a^2, ab, b^2], in curvature-source units.
const ordinary=[sum/3,2*sum/3,sum/3], connection=[-(sc+sd)/2,sc+(sd+se)/2,-(sc+se)/2];
requireEqual(ordinary,[3,6,3]);
requireEqual(connection,[-3,6,-3]);
requireEqual(add(ordinary,connection),[0,12,0]);
requireEqual(add(ordinary,connection).map(x=>-x/4),[0,-3,0]);
console.log(JSON.stringify({count, ordinary, connection, literal:[0,-3,0]}));
