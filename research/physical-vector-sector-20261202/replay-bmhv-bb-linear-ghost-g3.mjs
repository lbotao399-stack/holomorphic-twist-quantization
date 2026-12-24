// Exact finite replay of the first-derivative vector dressing.
import assert from 'node:assert/strict';
const B=BigInt;
const zero=()=>[0n,0n,0n,0n,0n];
const add=(...xs)=>xs[0].map((_,i)=>xs.reduce((s,x)=>s+x[i],0n));
const mul=(a,x)=>x.map(v=>a*v);
const sub=(a,b)=>add(a,mul(-1n,b));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const basis=i=>zero().map((_,j)=>i===j?1n:0n);
const antis=(a,b,c)=>a===b||b===c||a===c?0n:B((a-b)*(b-c)*(c-a)/2);

// Overall type-independent color coefficient is f_HFD C_adj/2.
// Its relative signs follow from reversing generators in the adjoint trace.
for(let H=0;H<3;H++)for(let F=0;F<3;F++)for(let D=0;D<3;D++){
  const A=antis, T=antis(H,F,D);
  let J=0n,G=0n,U=0n,Hc=0n,Y=0n;
  for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let j=0;j<3;j++){
    J+=A(a,D,b)*A(H,j,b)*A(j,a,F);
    G+=A(H,j,a)*A(j,D,b)*A(b,a,F);
    U+=A(a,D,b)*A(H,j,a)*A(j,b,F);
    Hc+=A(D,b,a)*A(H,j,a)*A(j,b,F);
    Y+=A(a,b,D)*A(H,j,a)*A(j,b,F);
  }
  assert.deepEqual([J,G,U,Hc,Y],[T,-T,-T,-T,T]);
}
const Lv=(v,i,j)=>v.map((_,k)=>k===i?v[j]:k===j?-v[i]:0n);

// Scaling by four keeps the shifted momenta integral. The last
// coordinate represents the rotationally traced hat radius.
// The angular substitutions in units -1/12 are (1,1,1,1,2).
let checks=0;
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let d=0;d<4;d++)for(let x=0;x<4;x++){
  const L=v=>Lv(v,i,j);
  const p=basis(a), q=basis(b), l=basis(d), v=basis(x);
  const rho=add(p,q,l), sigma=add(p,q), shift=add(p,rho,sigma);
  const numerator=(u,w)=>{
    const k=add(u,mul(w,shift));
    const r=sub(mul(4n*w,rho),k);
    const aa=mul(-1n,r), bb=sub(mul(4n*w,sigma),k), rr=sub(mul(4n*w,p),k);
    const ll=mul(4n*w,l);
    return dot(L(r),v)*dot(sub(aa,ll),rr)
      + dot(L(r),rr)*dot(sub(bb,aa),v)
      + dot(rr,v)*dot(L(r),sub(ll,bb));
  };
  const first=u=>(8n*(numerator(u,1n)-numerator(u,-1n))-
                  (numerator(u,2n)-numerator(u,-2n)))/12n;
  const integrate=[1n,1n,1n,1n,2n].reduce((s,w,k)=>{
    const e=basis(k);
    return s-w*(first(e)+first(mul(-1n,e))-2n*first(zero()))/2n;
  },0n);
  // One power of exterior momentum was scaled by four.
  assert.equal(integrate,4n*dot(L(add(mul(2n,p),q,mul(6n,l))),v));
  // Sum all five entries in units g^3 C_adj f_HFD / [96 (4 pi)^2].
  const entries=[-2n*dot(L(q),v),dot(L(q),v),-2n*dot(L(sub(p,q)),v),
                -6n*dot(L(l),v),integrate/4n];
  assert.equal(entries.reduce((s,y)=>s+y,0n),2n*dot(L(q),v));
  checks++;
}
console.log('27 exact SU(2) color checks; '+checks+' exact angular and sum checks');
