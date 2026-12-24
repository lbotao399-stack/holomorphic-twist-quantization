'use strict';
// Check the finite pair exchange before identifying the input colors.
function audit(f,metric,edges,den,targets,Cadj) {
  const n=metric.length;
  const F=(a,b,c)=>f[a][b][c];
  const tree=(a,b,c,d,e)=>F(a,c,d)*metric[b][e]-F(b,c,d)*metric[a][e];
  const first=Array.from({length:n},(_,a)=>Array.from({length:n},(_,c)=>
    Array.from({length:n},(_,d)=>{
      let k=0;
      for(const [i,ip,x] of edges) for(const [j,jp,y] of edges) for(const [u,up,z] of edges)
        k+=x*y*z*F(a,i,j)*F(ip,c,u)*F(jp,d,up);
      if(2*k!==Cadj*den**3*F(a,c,d)) throw Error('First exchange');
      return k;
    })));
  const test=(a,b,c,d,e)=>{
    const treeSym=tree(a,b,c,d,e)+tree(a,b,c,e,d);
    const firstSym=first[a][c][d]*metric[b][e]-first[b][c][d]*metric[a][e]
                  +first[a][c][e]*metric[b][d]-first[b][c][e]*metric[a][d];
    if(2*firstSym!==Cadj*den**3*treeSym) throw Error('Symmetrized first exchange');
    const word=(aa,bb,cc,dd,ee)=>{
      let k=0;
      for(const [i,ip,x] of edges) for(const [u,up,y] of edges)
        k+=x*y*F(aa,i,dd)*F(ip,cc,u)*F(bb,ee,up);
      return k; // denominator den^2
    };
    const row=(cc,dd,ee)=>word(a,b,cc,dd,ee)+word(a,b,cc,ee,dd);
    const sc=row(c,d,e), sd=row(d,c,e), se=row(e,c,d);
    const second= sc-word(b,a,c,d,e)-word(b,a,c,e,d);
    if(second!==2*sc) throw Error('Symmetrized second exchange');
    const shifted=[-sc-sd+2*se,10*sc+7*sd+7*se-24*sc,-sc+2*sd-se];
    const x=sc-sd,y=sc-se;
    if(shifted.some((v,i)=>v!==[x-2*y,-7*(x+y),-2*x+y][i]))
       throw Error('Reduced polynomial');
    return [sc,sd,se];
  };
  let count=0;
  for(let a=0;a<n;a++) for(let b=0;b<n;b++) for(let c=0;c<n;c++)
    for(let d=0;d<n;d++) for(let e=0;e<n;e++) { test(a,b,c,d,e); count++; }
  for(const [terms,target] of targets) {
    const rows=[0,0,0];
    for(const [args,weight] of terms)
      test(...args).forEach((v,i)=>rows[i]+=weight*v);
    if(rows.some(v=>v!==target*den**2)) throw Error('SU(3) regression row');
  }
  return count;
}
const array=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
const cubic=(n,fn)=>array(n,a=>array(n,b=>array(n,c=>fn(a,b,c))));
const delta=(a,b)=>Number(a===b);
const epsilon=(a,b,c)=>new Set([a,b,c]).size===3 ?
  (-1)**(Number(a>b)+Number(a>c)+Number(b>c)) : 0;
const su2=audit(cubic(3,epsilon),array(3,a=>array(3,b=>delta(a,b))),
                array(3,i=>[i,i,1]),1,[],2);
const unit=(i,j)=>array(9,k=>delta(k,3*i+j));
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const mul=(a,b)=>array(9,k=>{const i=Math.floor(k/3),j=k%3;
  return a[3*i]*b[j]+a[3*i+1]*b[3+j]+a[3*i+2]*b[6+j];});
const br=(a,b)=>sub(mul(a,b),mul(b,a));
const pair=(a,b)=>a.reduce((s,x,k)=>s+x*b[3*(k%3)+Math.floor(k/3)],0);
const basis=[sub(unit(0,0),unit(1,1)),sub(unit(1,1),unit(2,2)),
             unit(0,1),unit(1,0),unit(1,2),unit(2,1),unit(0,2),unit(2,0)];
const g=array(8,a=>array(8,b=>pair(basis[a],basis[b])));
const inv3=[[0,0,2],[0,1,1],[1,0,1],[1,1,2],
 ...(array(6,i=>[2+i,2+(i^1),3]))];
for(let a=0;a<8;a++) for(let b=0;b<8;b++)
  if(inv3.reduce((s,[i,j,w])=>s+g[a][i]*delta(j,b)*w,0)!==3*delta(a,b))
    throw Error('Metric inverse');
const neutral=[];
for(const [a,b,sign] of [[2,3,1],[4,5,1],[6,7,-1]])
  for(const c of [0,1]) for(const d of [0,1]) for(const e of [0,1])
    neutral.push([[a,b,c,d,e],sign]);
const su3=audit(cubic(8,(a,b,c)=>pair(br(basis[a],basis[b]),basis[c])),
                g,inv3,3,[[[[[0,1,2,4,7],1]],3],[neutral,12]],-6);
console.log(JSON.stringify({su2,su3,regressionProbes:2}));
