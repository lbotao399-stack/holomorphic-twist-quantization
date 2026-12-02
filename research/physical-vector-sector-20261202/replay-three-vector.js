// Exact Clifford check of the E_quad three-vector triangle and its shifted pole tangent.
const assert=(b,m)=>{if(!b)throw Error(m)};
const D=256,zero=()=>Array(D).fill(0),S=x=>{let z=zero();z[0]=x;return z;};
const gam=i=>{let z=zero();z[1<<i]=1;return z;};
const add=(...xs)=>{let y=zero();for(let x of xs)for(let i=0;i<D;i++)y[i]+=x[i];return y;};
const mul=(x,y)=>{let z=zero();for(let a=0;a<D;a++)if(x[a])for(let b=0;b<D;b++)if(y[b]){
 let v=1;for(let i=0;i<8;i++)if(b&(1<<i))for(let j=i+1;j<8;j++)if(a&(1<<j))v=-v;
 z[a^b]+=v*x[a]*y[b];
}return z;};
const m=(...xs)=>xs.reduce(mul);
const sc=(a,c)=>a.map(x=>x*c);
const sl=x=>add(...x.map((v,i)=>sc(gam(i),v)));
const vs=(a,b)=>a.map((x,i)=>x-b[i]),va=(a,b)=>a.map((x,i)=>x+b[i]);
const eq=(a,b)=>a.every((x,i)=>x===b[i]);
const d=(i,j)=>+(i===j);
function full(k,p,q,mu){
 const r=va(p,q), l=vs(r,k), P=sl(p), K=sl(k), L=sl(l), Hd=sl(k.map((v,i)=>i<4?0:v));
 const es=k.map((v,a)=>a<4?m(Hd,gam(a)):add(m(K,gam(a)),S(-v)));
 let z=zero();
 for(let A=0;A<k.length;A++)for(let B=0;B<k.length;B++){
  const W=d(A,B)*(p[mu]-2*k[mu])+d(B,mu)*(k[A]-2*p[A])+d(mu,A)*(p[B]+k[B]);
  z=add(z,sc(m(es[A],L,gam(B)),W));
 }
 return z;
}
function reduced(k,p,q,mu){
 const n=k.length-4,K=sl(k.map((v,i)=>i<4?v:0)),P=sl(p),R=sl(va(p,q)),L=add(R,sc(K,-1)),G=gam(mu);
 const h=k.slice(4).reduce((z,v)=>z+v*v,0),v=p[mu]-2*k[mu];
 return add(sc(m(K,L),-n*v),sc(add(S((n+3)*v),sc(m(P,G),-2),m(G,add(R,P))),h));
}
let parity=0,tangents=0,integrated=0;
for(let n=1;n<=4;n++){
 const v=(x)=>Array.from({length:4+n},(_,i)=>i>=4?0:x(i));
 const p=v(i=>i%3-1),q=v(i=>2-i);
 for(let z=0;z<8;z++)for(let mu=0;mu<4;mu++){
  const k=Array.from({length:4+n},(_,j)=>(z*(j+1)+j*j)%7-3);
  const kh=k.map((x,j)=>j<4?x:-x);
  assert(eq(add(full(k,p,q,mu),full(kh,p,q,mu)),sc(reduced(k,p,q,mu),2)),"hat parity reduction");
  parity++;
 }
 for(let f=0;f<3;f++)for(let mu=0;mu<4;mu++){
  const a=v(i=>(i*f+i+f)%5-2),b=vs(va(p,q),a),R=sl(va(p,q)),P=sl(p),A=sl(a),B=sl(b),U=gam(mu);
  let z=zero();
  for(let mask=0;mask<16;mask++){
   // Unit component second moment: T=1/2; all hat squares also one.
   const k=a.map((x,i)=>i<4?x+((mask&(1<<i))?1:-1):1);
   z=add(z,reduced(k,p,q,mu));
  }
  const ex=add(S(n*(3*p[mu]-18*a[mu]+n*(p[mu]-2*a[mu]))),
       sc(m(U,add(R,P)),3*n),sc(m(A,B),-n*(p[mu]-2*a[mu])));
  assert(eq(z,sc(ex,16)),"exact shift tangent and finite Gaussian term");
  tangents++;
 }
 for(let mu=0;mu<4;mu++){
  const P=sl(p),R=sl(va(p,q)),U=gam(mu);
  // 4× simplex integral of tangent: V=1/2, mean a=(p+r)/3.
  const fourMean=add(S(3*p[mu]-6*(p[mu]+p[mu]+q[mu])),sc(m(U,add(R,P)),3));
  const twoFinite=add(S(9*p[mu]+6*q[mu]),sc(m(U,add(R,P)),-3));
  assert(eq(sc(fourMean,-1),twoFinite),"local finite tensor after n Γ(e)");
  integrated++;
 }
}
const perm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const sign=(u,v,w)=>((u-v)*(v-w)*(w-u)>0?1:-1);
let gaugeVertex=0;
for(let A=0;A<5;A++)for(let B=0;B<5;B++)for(let mu=0;mu<4;mu++){
 const I=[A,B,mu],p=[2,1,-1,3,0],k=[0,3,-2,1,-4];
 const mom=[k.map(v=>-v),k.map((v,i)=>v-p[i]),p];
 let cubic=0;
 for(let [a,b,c] of perm)cubic-=sign(a,b,c)*mom[a][I[b]]*d(I[a],I[c]);
 const W=d(A,B)*(p[mu]-2*k[mu])+d(B,mu)*(k[A]-2*p[A])+d(A,mu)*(p[B]+k[B]);
 assert(cubic===W,"6 placements from signed F squared cubic");gaugeVertex++;
}
const receipt={parity,tangents,integrated,gaugeVertex};if(typeof console!=="undefined")console.log(receipt);
