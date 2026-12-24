// Exact local source-pole mismatch regression (Gaussian-integer coefficients).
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

// The denominator 16 and the scalar g^2 C_adj/(4 pi)^2 are omitted throughout.
const q2=gc(br(V[0],V[1])); // Nonlinear curvature.
const weightOne=va(hat,vs(-1,q2));
const bb16=pair(hat,hat);
const r16=A(S(4,pair(weightOne,weightOne)),S(6,pair(weightOne,q2)),S(2,pair(q2,q2)));
const eq=(p,q)=>assert.deepEqual(A(p,S(-1,q)),zero());
eq(s(bb16),zero());
eq(r16,A(S(4,bb16),S(-2,pair(hat,q2))));

// Pole bulk change from coupling derivative and the canonical Euler action
// on source factors. The omitted Euler actions on other letters do not
// enter because s0(bb) vanishes as a polynomial.
const bulkEuler=p=>act(p,z=>z==="g"?S(-3,gg):
   ["v0","v1","a"].includes(info(z)[0])?P(z,R(1)):zero());
eq(M(P("",R(2)),A(r16,S(-3,bb16))),bulkEuler(bb16));
const half=p=>new Map([...p].map(([k,v])=>{
 assert(v.every(a=>a%2n===0n));return [k,v.map(a=>a/2n)];}));
const bulk16=S(-1,s(half(bulkEuler(bb16))));
const directSource16=s(r16);
const viaBrackets16=S(2,M(gg,pair(hat,Avec(
 br(dv(0,c),V[1]),br(V[0],dv(1,c)),
 vm(S(2,tt),br(l[0],V[1])),vm(S(2,tt),br(V[0],l[1]))))));
function Avec(...xs) {return vec(a=>A(...xs.map(x=>x[a])));}
function vm(p,x) {return vec(a=>M(p,x[a]));}
eq(directSource16,viaBrackets16);
eq(A(bulk16,directSource16),zero());
const alphaSource=P("alpha_source",R(1)), alphaBulk=P("alpha_bulk",R(1));
const mismatch16=S(-2,A(M(alphaSource,directSource16),M(alphaBulk,bulk16)));
eq(mismatch16,S(-2,M(A(alphaSource,S(-1,alphaBulk)),viaBrackets16)));
eq(S(-2,A(M(alphaSource,directSource16),M(alphaSource,bulk16))),zero());
const count={},countWithAnti={};
for (const [k] of directSource16) {
 const f=k.split("|"), n=f.filter(x=>x==="g").length+2;
 assert(n===3||n===4);
 const kind=f.some(x=>x.startsWith("c:"))?"ordinary_ghost":"rigid";
 const key="g"+n+"_"+kind;
 count[key]=(count[key]??0)+1;
 if(f.some(x=>x.startsWith("a:")))countWithAnti[key]=(countWithAnti[key]??0)+1;
}
assert.equal(Object.keys(count).length,4);

// Independent 2x2 Cartesian matrix check of the g^3 field packet at
// prescribed colors. E00 may be replaced by E00 minus I/2 because it
// only occurs inside the commutator in this packet. Keep p0 and p3 separate.
const mm=(a,b)=>[0,1].map(i=>[0,1].map(j=>
  plus(times(a[i][0],b[0][j]),times(a[i][1],b[1][j]))));
const sub=(a,b)=>a.map((rr,i)=>rr.map((v,j)=>plus(v,times(R(-1),b[i][j]))));
const scale=(c,a)=>a.map(rr=>rr.map(v=>times(c,v)));
const E=(i,j)=>[0,1].map(k=>[0,1].map(h=>R(+(i===k&&j===h))));
const tr=a=>plus(a[0][0],a[1][1]);
const v0=scale([0n,-1n],E(0,0)), l2=E(1,0);
const vWithL=sub(mm(v0,l2),mm(l2,v0));
const pairCartesian = pCoeff => times(R(-1),tr(mm(scale(pCoeff,E(0,1)),vWithL)));
assert.deepEqual(times(R(4),pairCartesian(R(1))),[0n,-4n]);  // s0R*16 at p0: -4i
assert.deepEqual(times(R(4),pairCartesian(I)),R(4));         // s0R*16 at p3: +4
console.log(JSON.stringify({source_variation_monomials:count,
  including_exterior_minus_antifield:countWithAnti,
  coherent_shift_exact_zero:true,isolated_source_shift_g3_field:"(i*p0-p3)/2"},null,2));
