'use strict';
(function run(assert, console){
const vecs=[[2,-3,5,7],[-6,11,1,-8],[9,2,-4,3]];
const at=(a,i)=>a[i]||0;
function w(...v){let b=0,s=1;for(const i of v){let u=b>>(i+1);while(u){if(u&1)s=-s;u>>=1;}b^=1<<i;}return [b,s];}
for(let d=4;d<=8;d++)for(let mu=0;mu<4;mu++){
const blank=()=>Array(1<<d).fill(0);
const [p,r,q]=vecs;
const gt={curvR:blank(),curvQ:blank(),dFermR:blank(),dFermQ:blank(),dVecP:blank(),dVecR:blank()};
const add=(lane,c,...inds)=>{const [b,s]=w(...inds);gt[lane][b]+=s*c;};
const delta=(a,b)=>Number(a===b);
for(let l=0;l<d;l++){
  for(let n=0;n<d;n++){
    for(const [v,lane,side] of [[r,'curvR',0],[q,'curvQ',1]]){
      const a=2*at(v,l);
      add(lane,a,l,n,l,mu,l,n); add(lane,-a,n,l,l,mu,l,n);
      for(let j=0;j<d;j++){
        const i1=side?l:j, i2=side?j:l;
        add(lane,-at(v,j),l,n,i1,mu,i2,n);
        add(lane,at(v,j),n,l,i1,mu,i2,n);
      }
    }
    for(let m=0;m<d;m++){
      const W0=-2*delta(n,m)*delta(l,mu)+delta(m,mu)*delta(l,n)+delta(n,mu)*delta(l,m);
      const Wp=delta(n,m)*p[mu]-2*delta(m,mu)*at(p,n)+delta(n,mu)*at(p,m);
      if(l!==n)continue;
      add('dVecP',-Wp-2*at(p,l)*W0,l,m);
      add('dVecR',-2*at(r,l)*W0,l,m);
      for(let j=0;j<d;j++)add('dVecR',at(r,j)*W0,j,m);
    }
  }
  add('dFermR',2*at(r,l),l,mu,l,l); add('dFermQ',2*at(q,l),l,mu,l,l);
  for(let j=0;j<d;j++){add('dFermR',-at(r,j),j,mu,l,l);add('dFermQ',-at(q,j),l,mu,j,l);}
}
function check(lane,a,b,v){
  const exp=blank();exp[0]=a*v[mu];
  for(let j=0;j<d;j++){const [i,s]=w(mu,j);exp[i]+=s*b*at(v,j);}
  assert.deepEqual(gt[lane],exp);
}
check('curvR',4*d*d-20*d+24,-2*d*d+14*d-20,r);
check('curvQ',8*d-16,2*d*d-14*d+20,q);
check('dVecP',-d+2,-1,p);check('dVecR',2*d-4,-d+3,r);
check('dFermR',-2*d+4,d-2,r);check('dFermQ',0,-d+2,q);
}
const f=(a,b,c)=>((b-a)*(c-a)*(c-b))/2;
const T=(b,a,d)=>-f(a,b,d);
for(let b=0;b<3;b++)for(let d=0;d<3;d++){
  let tr=0, chain=0;
  for(let a=0;a<3;a++)for(let h=0;h<3;h++){
    tr+=T(b,a,h)*T(d,h,a);
    chain+=T(b,a,h)*T(a,h,d);
  }
  assert.equal(chain,-tr);
}
console.log('PASS: both curvature-fermion momenta, both mixed auxiliary graphs, color check.');
})(require('node:assert/strict'),console);
