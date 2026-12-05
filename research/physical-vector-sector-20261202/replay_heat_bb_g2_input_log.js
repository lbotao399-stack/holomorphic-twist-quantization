'use strict';
// Each loop polynomial is evaluated with denominator 3 cleared.
const add = ([a,b],[x,y]) => [a+x,b+y];
const mul = ([a,b],[x,y]) => [a*x-b*y,a*y+b*x];
const sc = (n,[a,b]) => [n*a,n*b];
const zero = [0n,0n], ii=[0n,1n], one=[1n,0n];
const names = ['V0','V1','V2','V3','lambda_-^ddagger'];
function ordinary(expression,p,q) {
  const table = {I:ii,g:one};
  p.forEach((v,i)=>table['b'+i]=[v,0n]);
  q.forEach((v,i)=>table['c'+i]=[v,0n]);
  return expression.replace(/ - /g,' + -').split(' + ').reduce((sum,word)=>{
    const sign = word.startsWith('-') ? -1n : 1n;
    word=word.replace(/^-/,'');
    const [num,den='1']=word.split('/');
    if (3n%BigInt(den)) throw Error('unexpected denominator: '+den);
    let t=[sign*(3n/BigInt(den)),0n];
    for (const a of num.split(/(?<!\*)\*(?!\*)/)) {
      if (/^[0-9]+$/.test(a)) {t=sc(BigInt(a),t);continue;}
      const [x,n='1']=a.split('**');
      if (!table[x]) throw Error('unexpected variable: '+x);
      for (let k=0;k<Number(n);k++) t=mul(t,table[x]);
    }
    return add(sum,t);
  },zero);
}
// Twice the linear historical source letter. The first four
// components are i*f_lin; the gaugino antifield component is 2.
function twiceSource([p0,p1,p2,p3]) {
  return [[-p2,-p1],[-p3,p0],[p0,p3],[p1,-p2],[2n,0n]];
}
function replay(triangle,bubble) {
  const fieldMap = rows => new Map(rows.map(row=>[row.fields.join('|'),row.coefficient]));
  const a=fieldMap(triangle['unmarked_log(L/eps)_A_O']), b=fieldMap(bubble.source_log);
  const expected=new Set(names.flatMap(x=>names.map(y=>x+'(p1)|'+y+'(p2)')));
  const support=new Set([...a.keys(),...b.keys()]);
  if(support.size!==25 || [...support].some(k=>!expected.has(k))) throw Error('unexpected field support');
  let checks=0;
  const points=[Array(8).fill(0n)];
  for(let j=0;j<8;j++) {
    const e=Array.from({length:8},(_,k)=>k===j?1n:0n);
    points.push(e,e.map(x=>2n*x));
    for(let k=j+1;k<8;k++) points.push(e.map((x,l)=>l===k?1n:x));
  }
  // Each graph is a homogeneous one-loop g^2 coefficient and has
  // at most two powers of the eight independent momentum components.
  for(const p of points) {
    const b0=p.slice(0,4), c0=p.slice(4);
    const A=twiceSource(b0), B=twiceSource(c0);
    for(let i=0;i<5;i++) for(let j=0;j<5;j++) {
      const k=names[i]+'(p1)|'+names[j]+'(p2)';
      const got=add(ordinary(a.get(k)||'0',b0,c0),ordinary(b.get(k)||'0',b0,c0));
      // Two Wick assignments times (-16), times cleared denominator
      // 3, times the two factors of 1/2 of the source rows.
      const want=sc(-24n,mul(A[i],B[j]));
      if(got[0]!==want[0]||got[1]!==want[1]) throw Error('mismatch '+k+' on '+p);
      checks++;
    }
  }
  return checks;
}
if(typeof require!=='undefined' && require.main===module) {
  const fs=require('node:fs');
  const [ta,bu]=process.argv.slice(2);
  const asJSON=f=>JSON.parse(fs.readFileSync(f,'utf8'));
  console.log('Exact two-field log evaluations:',replay(asJSON(ta),asJSON(bu)));
}
