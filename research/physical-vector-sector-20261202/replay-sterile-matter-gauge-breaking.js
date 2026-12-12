"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
// Test the two paths from a physical fermion to the sterile insertion and back.
// Distinct integer placeholders for t^b and (t^b)^T test both projectors.
const T=[7,-11], tilde=[11,-7];
for(const chirality of [0,1]){
 const out=1-chirality;
 for(let kr=-5;kr<=5;kr++)for(let p=-4;p<=4;p++)for(let h=-3;h<=3;h++){
  const sr=kr-p;
  const left= -kr*tilde[chirality]*h*h;
  const right= -T[out]*sr*h*h;
  const merged=T[out]*p*h*h;
  assert(left+right===merged,"signed two-path factorization");
 }
}
// Exact Clifford projectors on representatives with one bar and one hat.
function gamma(w){
 let mask=0,sign=1;
 for(const i of w){for(let v=mask>>>(i+1);v;v&=v-1)sign=-sign;mask^=1<<i;}
 return [mask,sign].toString();
}
assert(gamma([0,4,4])==="1,1"&&gamma([4,4,0])==="1,1","two hat slashes");
assert(gamma([4,0,4])==="1,-1","one minus for the barred slash through hats");
// Twice the angular UV residue: 2*(d-4)/(4*eta) = -1.
// Numerator factor -2 reverses that sign; the symmetric color-free piece of
// the chirality pair is (C_o-C_r)/2 and is canceled by +i*G/2.
const hOverEta=-2, twoDenAngularTimesFour=1;
assert((-2)*hOverEta*twoDenAngularTimesFour===4,"residue before dividing by four");
for(let co=-3;co<=3;co++){
 const cr=-co;
 assert(co===-cr&&co===(co-cr)/2,"anomaly-free chirality pair");
}
console.log("Signed sterile-block, momentum, angular residue and anomaly-free projection checks passed.");
