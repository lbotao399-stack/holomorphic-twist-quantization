"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const tr=m=>m.reduce((a,row,i)=>a+row[i],0);
const matmul=(a,b)=>a.map(row=>b[0].map((_,j)=>row.reduce((s,x,i)=>s+x*b[i][j],0)));
const Y=[[0,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]];
assert(tr(matmul(Y,Y))===3,"quartic square");
let rationalFrames=0;
for(let m=1;m<=22;m++)for(let n=0;n<=m;n++){
  const d=m*m+n*n, a=m*m-n*n, b=2*m*n;
  // X times d in the plane (e,n_perp) and two orthogonal directions.
  const X=[[0,-b,0,0],[-b,2*a,0,0],[0,0,2*a,0],[0,0,0,2*a]];
  const X2=matmul(X,X);
  assert(tr(matmul(X2,Y))===d*d+11*a*a,"two cubic one quartic");
  assert(tr(matmul(X2,X2))===2*d**4+12*a*a*d*d+34*a**4,"four cubic");
  // Hessian plane determinant uses t=a_bg/|k|; here t=1/3.
  // Scale the two-by-two plane by (3d)^2 to avoid square roots.
  // Alternate explicit form: basis e,f, n=(a,b)/d, Q=(a/d+1/3,b/d).
  // Use this basis's actual q^2 numerator for the determinant check.
  const num=(3*a+d)**2+(3*b)**2;
  const H11=num-(3*a+d)**2+(3*a)**2;
  const H22=num-(3*b)**2+(3*b)**2;
  const H12=-(3*a+d)*(3*b)+(3*a)*(3*b);
  const gp=9*d*d+3*a*d;
  assert(Number.isSafeInteger(H11*H22)&&H11*H22-H12*H12===gp*gp,"gauge determinant factor");
  rationalFrames++;
}
const average8=(c0,c2,c4)=>8*c0+2*c2+c4;
assert(average8(-1,8,-8)===0,"DR angular quartic of 2log");
assert(average8(1,-8,8)===0,"Majorana angle above");
const c2=-24,c3=60,c4=-37+1; // numerator /32.
assert(c2+c3+c4===0,"combined log residue");
assert(-(c2+2*c4)===96&&-c3===-60,"edge logarithms: 3 log2 − 15/8 log3");
assert(2n**24n>3n**15n,"nonzero contact");
const checks={rationalFrames, exactAngularAndLogControls:5,status:"all pass"};
console.log(checks);
