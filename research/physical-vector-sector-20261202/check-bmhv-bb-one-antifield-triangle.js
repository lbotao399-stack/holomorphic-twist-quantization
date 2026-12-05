// Independent barred triangle numerator and its Feynman-parameter moments.

const A=(a,b)=>[a[0]+b[0],a[1]+b[1]], M=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]], S=(a,t)=>[a[0]*t,a[1]*t], D=(a,b)=>A(a,S(b,-1)), Z=[0,0], E=[1,0], I=[0,1], J=[0,-1];
const vadd=(a,b)=>a.map((x,i)=>x+b[i]), vs=(a,t)=>a.map(x=>x*t), vv=(a,b)=>vadd(a,vs(b,-1)), e=i=>Array.from({length:4},(_,j)=>+(i===j));
const dp=(a,b)=>a.map((x,i)=>M(x,b[i])).reduce(A,Z), c=a=>a.map(x=>[x,0]), dk=(a,b)=>dp(a,c(b));
const up=[[J,Z,Z,E],[Z,E,J,Z]],dn=[[Z,E,I,Z],[J,Z,Z,[-1,0]]];
const X=u=>up[1].map((x,i)=>D(M(dk(up[0],u),x),M(dk(up[1],u),up[0][i])));
const R=dn[0].map((x,i)=>dn[1].map((y,j)=>D(M(x,y),M(dn[1][i],dn[0][j]))));
function N(k,p,q,V){
 const r=vadd(p,q), a=vadd(k,q),b=vs(vadd(k,r),-1),w=X(vadd(k,r)),u=X(vs(k,-1));
 const aw=dp(u,R.map(row=>dp(row,w))), bv=dp(u,R.map(row=>dk(row,V)));
 return [S(aw, vv(a,b).reduce((x,y,i)=>x+y*V[i],0)),
   M(bv,dk(w,vv(b,p))), M(dp(u,R.map(row=>dk(row,vv(p,a)))),dk(w,V))].reduce(A,Z);
}
function trace(k,p,q,V){const n=N(k,p,q,V);return [0,1,2,3].map(i=>S(D(A(N(vadd(k,e(i)),p,q,V),N(vv(k,e(i)),p,q,V)),S(n,2)),.5)).reduce(A,Z);}

let checks=0;
for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let at=0;at<2;at++){
  const p=at?e(i):[0,0,0,0],q=at?[0,0,0,0]:e(i),V=e(j),r=vadd(p,q);
  const tri=[[0,0,0,0],vs(q,-1),vs(r,-1)].map(k=>trace(k,p,q,V)).reduce(A,Z);
  const expected=S(A(dk(X(p),V),S(dk(X(q),V),2)),12).map(x=>x||0);
  if(JSON.stringify(tri.map(x=>x||0))!==JSON.stringify(expected))throw Error("triangle pole mismatch");
  checks++;
}
function simplex(p,q,V,n){
  const r=vadd(p,q);
  const norm=v=>v.reduce((a,b)=>a+b*b,0);
  let out=[Z,Z];
  for(let j=0;j<n;j++)for(let k=0;k<n;k++){
    const y=(j+.5)/n,z=(1-y)*(k+.5)/n,x=1-y-z;
    const h=vadd(vs(q,y),vs(r,z)), u=vs(h,-1);
    const delta=x*y*norm(q)+x*z*norm(r)+y*z*norm(p);
    const jac=(1-y)/(n*n);
    out[0]=A(out[0],S(N(u,p,q,V),-.5*jac/delta));
    out[1]=A(out[1],S(trace(u,p,q,V),.25*jac*Math.log(delta)));
  }
  return out;
}
let controls=[];
for(const [p,q,V] of [[[1,0,0,0],[0,2,0,0],[0,0,0,1]],[[0,1,0,0],[0,0,1,0],[1,0,0,0]]]){
 const coarse=simplex(p,q,V,50),fine=simplex(p,q,V,160);
 const err=Math.max(...fine.flatMap((o,j)=>D(o,coarse[j]).map(Math.abs)));
 if(err>3e-3)throw Error("quadrature control did not converge");
 controls.push({p,q,V,rank_zero:fine[0],rank_two:fine[1],sum:A(...fine),refinement_delta:err});
}
const data={exact_linear_polynomial_pole_coefficients_checked:checks,finite_numerical_controls_mu_squared_one:controls};
console.log(JSON.stringify(data,null,2));
