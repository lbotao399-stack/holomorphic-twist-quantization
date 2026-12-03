"use strict";
const close = (a,b,tag) => { if (Math.abs(a-b)>2e-9) throw Error(tag+": "+a+" != "+b); };
function simpson(f,n=256){let s=f(0)+f(1);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(i/n);return s/(3*n);}
function jet(x,y,s){
 const U=s+x+y, j=U**4;
 return [6/U**3,-9*x*(s+y)/j,-9*y*(s+x)/j,(-2*s*U-18*x*y)/j,-s/U**3];
}
const finite=Array.from({length:5},(_,i)=>simpson(x=>simpson(y=>jet(x,y,1)[i])));
function directIntegrand(t,i){
 // x=1+v,y=1+w. For R=v+w, integrate over v in [0,R].
 // Set R=t/(1-t); cancel the difference of inverse fourth powers exactly.
 const h=1-t,A=2*h+t,B=A+h;
 const X=t*h+t*t/2, XY=t*h*h+t*t*h+t*t*t/6;
 const D3=(A-B)*(A*A+A*B+B*B)/(A**3*B**3);
 const D4=-(A+B)*(A*A+B*B)/(A**4*B**4);
 return [6*t*D3,-9*(X/B**4+XY*D4),-9*(X/B**4+XY*D4),
         -2*t/B**3-18*XY*D4,-t/B**3][i];
}
const direct=Array.from({length:5},(_,i)=>simpson(t=>directIntegrand(t,i),2048));
for(const [row,power,c,z] of [[finite,1,1/24-1.5*Math.log(4/3),1/4],
                                [direct,-1/2,1/24-1.5*Math.log(2/3),1]]){
 [power,c,c,2*c+z,-1/6].forEach((v,i)=>close(row[i],v,i));
}
console.log("PASS: 10 independent proper-time quadrature checks");
