// Node.js: exact Clifford/angular spot checks, with exterior Lorentz axes 0,1.
function blade(...word) {
  let bits=0, s=1;
  for(const i of word){
    let q=bits >>> (i+1);
    while(q){s=-s; q &= q-1;}
    bits ^= 1<<i;
  }
  return bits===3?s:0;
}
function ordered(x,mu,nu) {
  const I=x.map((_,i)=>i), u=x.reduce((s,v)=>s+v*v,0);
  const W=(r,n,m)=>-2*x[r]*+(n===m)+x[n]*+(m===r)+x[m]*+(n===r);
  let gg=0,vg=0,vv=0,qt=0,cf=0,cm=0;
  for(const n of I) {
    const J=[];
    if(n>=4){
      for(const a of I) if(x[n]*x[a]) J.push([x[n]*x[a],[a]]);
      J.push([-u,[n]]);
      // Cubic missing mark: [gamma_mu,gamma_n]/2 = gamma_mu gamma_n.
      for(const a of I) if (x[a]){
        for(const b of I) if(x[b]) cf+=x[a]*x[b]*blade(mu,n,a,nu,b,n);
        for(const m of I) cm+=x[a]*W(nu,n,m)*blade(mu,n,a,m);
      }
    } else {
      for(const a of I.slice(4)) if(x[a])
        for(const b of I) if(x[b]) J.push([-x[a]*x[b],[n,a,b]]);
    }
    for(const [z,w] of J){
      for(const a of I) if(x[a]){
        for(const b of I) if(x[b]) gg-=z*x[a]*x[b]*blade(...w,mu,a,nu,b,n);
        for(const m of I) vg+=z*x[a]*W(mu,n,m)*blade(...w,nu,a,m);
      }
      for(const m of I) for(const j of I)
        vv+=z*W(mu,n,j)*W(nu,j,m)*blade(...w,m);
      // Exchange generates the second term of the quartic contraction.
      if(n===mu) qt-=3*z*blade(...w,nu);
    }
  }
  return [gg,vg,vv,u*qt,u*cf,u*cm];
}
function exchanged(x){
  const a=ordered(x,0,1), b=ordered(x,1,0);
  return a.map((v,i)=>v-b[i]);
}
for(let d=4;d<=10;d++){
  const x=Array(d).fill(0), sum=Array(6).fill(0);
  const add=w=>exchanged(x).forEach((v,i)=>sum[i]+=w*v);
  for(let i=0;i<d;i++){
    x[i]=1;add(2*(4-d));
    for(let j=i+1;j<d;j++){
      x[j]=1;add(1);x[j]=-1;add(1);x[j]=0;
    }
    x[i]=0;
  }
  const h=d-4, want=[h*(3-d),-3*h,-h,3*h,h*(d-2),3*h];
  sum.forEach((v,i)=>{
    // Factor 2 for integer angular weights, factor 2 for [gamma_0,gamma_1].
    if(v!==4*(d+2)*want[i]) throw Error(JSON.stringify({d,i,v,want}));
  });
}
console.log("42 exact angular checks passed (d=4 through 10).");
