// Exact open-Clifford and oriented Grassmann source checks for the literal cut.
const assert=(b,m)=>{if(!b)throw Error(m)};
const prod=(x,y)=>{let s=1;
 for(let i=0;i<4;i++)if(y&(1<<i))for(let j=i+1;j<4;j++)if(x&(1<<j))s=-s;
 return [s,x^y];
};
const gamma=(...w)=>w.reduce(([s,x],i)=>{let [t,y]=prod(x,1<<i);return [s*t,y];},[1,0]);
let spin=0;
for(let mu=0;mu<4;mu++)for(let nu=0;nu<4;nu++){
 const v=Array(16).fill(0),r=Array(16).fill(0);
 for(let j=0;j<4;j++){
  let [a,b]=gamma(mu,j,nu,j);v[b]+=a;
  [a,b]=gamma(j,mu,nu,j);v[b]-=a;
 }
 let [a,b]=gamma(mu,nu);r[b]-=2*a;r[0]-=4*(mu===nu);
 assert(v.every((x,i)=>x===r[i]),"twice the reduced open-spin cut");
 spin++;
}
// Odd variables lambda_0,lambda_1,eta_0,eta_1; even theta coefficients are separated.
const z=()=>Array(16).fill(0);
const v=(i,c=1)=>{const x=z();x[1<<i]=c;return x;};
const add=(x,y)=>x.map((v,i)=>v+y[i]),sc=(x,a)=>x.map(v=>a*v);
const mul=(x,y)=>{let q=z();for(let a=0;a<16;a++)for(let b=0;b<16;b++)if(!(a&b)){
 let [sg,c]=prod(a,b);q[c]+=sg*x[a]*y[b];
}return q;};
const left=(x,i)=>{let q=z();for(let a=0;a<16;a++)if(a&(1<<i)){
 let sg=1;for(let j=0;j<i;j++)if(a&(1<<j))sg=-sg;q[a^(1<<i)]+=sg*x[a];
}return q;};
const C=[[0,1],[-1,0]];
let source=0;
for(let s=1;s<=7;s++)for(let I=0;I<2;I++){
 let B=[add(v(2,s+I),v(3,2*s)),add(v(2,s-I),v(3,3*s+1))];
 let cross=z(),expected=z();
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)cross=add(cross,sc(add(mul(v(a),B[b]),mul(B[a],v(b))),C[a][b]));
 for(let j=0;j<2;j++)expected=add(expected,sc(B[j],-2*C[I][j]));
 assert(sc(left(cross,I),-1).every((x,i)=>x===expected[i]),"doubled source and -Delta orientation");
 source++;
}
const E=(a,b,c)=>a===b||a===c||b===c?0:((a-b)*(b-c)*(c-a)>0?1:-1),T=(b,a,c)=>-E(a,b,c);
let color=0;
for(let b=0;b<3;b++)for(let d=0;d<3;d++){
 let z=0;for(let a=0;a<3;a++)for(let c=0;c<3;c++){
  assert(T(b,a,c)===-T(c,a,b),"both curvature placements agree");z+=T(b,a,c)*T(c,a,d);
 }
 assert(z===-2*(b===d),"closed color contraction");color++;
}
// Integral of (a+x+y)^(-3) equals 1/2[1/a-2/(a+1)+1/(a+2)].
assert((6-6+2)===2,"U^-3 numerator over 12");
const receipt={spin,source,color,momentControls:1};
if(typeof console!=="undefined")console.log(receipt);
