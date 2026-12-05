// Exact Gauss-integer check of finite input effects on the marked two-b source.
import assert from "node:assert/strict";
const I=[0n,1n], R=n=>[BigInt(n),0n];
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const times=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const info=z=>z.split(":");
const odd=z=>["c","l0","l1"].includes(info(z)[0]);
const zero=()=>new Map();
const add1=(a,k,v)=>{const x=plus(a.get(k)||R(0),v);if(x[0]||x[1])a.set(k,x);else a.delete(k);};
const P=(x,m)=>new Map([[x,m]]);
const A=(...ps)=>{let o=zero();for(const p of ps)for(const [k,v] of p)add1(o,k,v);return o;};
const C=(n,p)=>new Map([...p].map(([k,v])=>[k,times(n,v)]).filter(([_,x])=>x[0]||x[1]));
const S=(n,p)=>C(R(n),p);
const M=(a,b)=>{
 const out=zero();
 for(const [ka,va] of a)for(const [kb,vb] of b){
   const aa=ka?ka.split("|"):[],bb=kb?kb.split("|"):[];
   if(aa.some(x=>odd(x)&&bb.includes(x)))continue;
   let sign=1;for(const x of aa)for(const y of bb)if(x>y&&odd(x)&&odd(y))sign=-sign;
   add1(out,[...aa,...bb].sort().join("|"),times(times(va,vb),R(sign)));
 }
 return out;
};
const gg=P("g",R(1)), tt=P("t",R(1));
const leaf=(x,a,j=0,k=0)=>P(x+":"+a+":"+j+":"+k,R(1));
const act=(p,fn,superSign=false)=>{
 const o=zero();
 for(const [k,v] of p){
  const w=k?k.split("|"):[];let minus=false;
  for(let j=0;j<w.length;j++){
   const left=P(w.slice(0,j).join("|"),R(minus?-1:1)), right=P(w.slice(j+1).join("|"),v);
   for(const [K,V] of M(M(left,fn(w[j])),right))add1(o,K,V);
   if(superSign&&odd(w[j]))minus=!minus;
  }
 }
 return o;
};
const der=(j,p)=>act(p,z=>{
 if(z==="g"||z==="t")return zero();
 const [x,a,m,n]=info(z);
 return leaf(x,+a,+m+(j===0),+n+(j===1));
});
const idx=[0,1,2], V=[idx.map(a=>leaf("v0",a)),idx.map(a=>leaf("v1",a))];
const l=[idx.map(a=>leaf("l0",a)),idx.map(a=>leaf("l1",a))];
const c=idx.map(a=>leaf("c",a)), anti=idx.map(a=>leaf("a",a));
const vec=(f)=>idx.map(f), dv=(j,f)=>vec(a=>der(j,f[a]));
const va=(f,h)=>vec(a=>A(f[a],h[a])), vs=(n,f)=>vec(a=>S(n,f[a]));
const br=(f,h)=>vec(a=>{const b=(a+1)%3,d=(a+2)%3;return A(M(f[b],h[d]),S(-1,M(f[d],h[b])));});
const gc=f=>vec(a=>M(gg,f[a]));
const cov=(j,f)=>va(dv(j,f),gc(br(V[j],f)));
const pair=(f,h)=>A(...idx.map(a=>M(f[a],h[a])));
const rot=(V,f)=>A(pair(V[0],f[1]),S(-1,pair(V[1],f[0])));
const dotD=(j,f,h)=>pair(cov(j,f),h);
const curv=va(va(dv(0,V[1]),vs(-1,dv(1,V[0]))),gc(br(V[0],V[1])));
const e=va(cov(0,l[1]),vs(-1,cov(1,l[0])));
const hat=va(curv,vec(a=>C([0n,2n],M(tt,anti[a]))));
const sBase={
 c:vec(a=>M(gg, M(c[(a+1)%3],c[(a+2)%3]))),
 v0:vec(a=>A(S(-1,cov(0,c)[a]),S(-2,M(tt,l[0][a])))),
 v1:vec(a=>A(S(-1,cov(1,c)[a]),S(-2,M(tt,l[1][a])))),
 l0:gc(br(c,l[0])), l1:gc(br(c,l[1])),
 a:vec(a=>A(gc(br(c,anti))[a],C([0n,-1n],e[a]))),
};
const s=p=>act(p,z=>{
 if(z==="g"||z==="t")return zero();
 const [x,a,j,k]=info(z);let out=sBase[x][+a];
 for(let r=0;r<+j;r++)out=der(0,out);for(let r=0;r<+k;r++)out=der(1,out);
 return out;
},true);
const cDer=[dv(0,c),dv(1,c)],thDer=[dv(0,anti),dv(1,anti)];
const ghost0=rot(cDer,thDer);
const ghost1=pair(anti,va(br(cDer[0],V[1]),vs(-1,br(cDer[1],V[0]))));
const fA=rot(thDer,l), fB=pair(anti,va(dv(0,l[1]),vs(-1,dv(1,l[0]))));
const fG=pair(anti,va(br(V[0],l[1]),vs(-1,br(V[1],l[0]))));

const eq=(p,q)=>assert.equal(A(p,S(-1,q)).size,0);
const timesT=p=>M(tt,p);
const timesIT=p=>C(I,timesT(p));
const timesIT2=p=>timesIT(timesT(p));
const bg=gc(br(V[0],V[1]));
const lin=va(curv,vs(-1,bg));
const ghostAndRigid=(h0,h1,a,b,c)=>A(
  timesIT(A(S(h0,ghost0),S(h1,M(gg,ghost1)))),
  timesIT2(A(S(a,fA),S(b,fB),S(c,M(gg,fG)))));
const u=[timesIT(pair(lin,anti)),timesIT(rot(V,thDer)),timesIT(pair(bg,anti)),
         M(tt,M(tt,pair(anti,anti)))].map(s);
const fieldOutputs=[timesT(pair(lin,e)),timesT(rot(V,[dv(0,e),dv(1,e)])),timesT(pair(bg,e)),zero()];
const expected=[
  ghostAndRigid(0,1,0,-2,0),
  ghostAndRigid(-1,1,2,0,0),
  ghostAndRigid(0,-1,0,0,-2),
  ghostAndRigid(0,0,0,-2,-2),
];
for(let j=0;j<u.length;j++){
  eq(u[j],A(expected[j],fieldOutputs[j]));
  const [h0,h1,a,b,c]=[[0,1,0,-2,0],[-1,1,2,0,0],[0,-1,0,0,-2],[0,0,0,-2,-2]][j];
  assert.equal(a+2*h0,0);
  assert.equal(c-b-2*(h0+h1),0);
}
// Independent pointwise two-factor covariant formula, with the literal
// denominator 16 left out of this integer calculation.
const y=vec(a=>timesIT(S(2,anti[a])));
for(const [a,b,c] of [[1,0,0],[0,1,0],[0,0,1],[1,1,1]]) {
  const op=A(S(a,pair(curv,curv)),S(2*b,pair(curv,y)),S(c,pair(y,y)));
  const fromClosedForm=S(4,timesT(pair(va(vs(b-a,curv),vs(c-b,y)),e)));
  eq(s(op),fromClosedForm);
}
eq(s(pair(hat,hat)),zero());
// Coefficients of the already recorded projected candidate in units of
// 1/48, multiplying i g^2 C_adj/(4pi)^2 and the indicated explicit g.
const [h0,h1,a,b,conn]=[2,-1,20,-8,-30];
assert.equal(a+2*h0,24);
assert.equal(conn-b-2*(h0+h1),-24);
console.log(JSON.stringify({generatorChecks:u.map(p=>p.size),
 covariantChecks:4, finite_input_invariants:["1/2","-1/2"]},null,2));
