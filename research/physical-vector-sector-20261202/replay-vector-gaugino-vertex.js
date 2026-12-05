"use strict";
const ass=(b,m)=>{if(!b)throw Error(m);};
function g(word){
 let mask=0,s=1;
 for(const i of word){for(let u=mask>>>(i+1);u;u&=u-1)s=-s;mask^=1<<i;}
 return mask===1?s:0;
}
for(let d=4;d<=10;d++){
 let F=0,Y=0;
 for(let k=0;k<d;k++)for(let m=0;m<d;m++){
  F+=g([m,k,0,k,m]);
  for(let n=0;n<d;n++){
   const w=2*(k===0)*(m===n)-(k===m)*(n===0)-(k===n)*(m===0);
   Y+=w*g([m,k,n]);
  }
 }
 ass(F===(2-d)**2&&Y===4-4*d,"angular d="+d);
 ass(F-Y===d*d,"sum of angular and color factors");
}
const I=[0,1,2], eps=(a,b,c)=>a===b||a===c||b===c?0:(a-b)*(b-c)*(c-a)/2;
const T=(a,i,j)=>eps(a,i,j);
for(const b of I)for(const i of I)for(const j of I){
 let F=0,Y=0;
 for(const a of I)for(const c of I)for(const l of I){
  Y+=eps(a,c,b)*T(a,i,l)*T(c,l,j);
  for(const m of I)if(c===0)F+=T(a,i,l)*T(b,l,m)*T(a,m,j);
 }
 ass(F===-T(b,i,j)&&Y===-T(b,i,j),"SU(2) signed adjoint color");
}
console.log("Two angular polynomials in seven dimensions; 54 signed adjoint color checks.");
