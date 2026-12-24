"use strict";
// Coefficients in units of 1/24, with columns for 1,H2,log(3/2).
// Tensor rows are p^2, q^2, p.q, PQ in that order.
const add=(...arrays)=>arrays[0].map((a,i)=>a.map((_,j)=>arrays.reduce((s,b)=>s+b[i][j],0)));
const neg=a=>a.map(r=>r.map(v=>-v));
const seagull=[[51,-36,0],[51,-36,0],[102,-72,0],[0,0,0]];
const exchange=[[0,0,0],[0,0,0],[-12,72,72],[0,0,0]];
const antifield=[[0,0,0],[0,0,0],[0,0,0],[6,-36,-36]];
const fermion=[[8,0,0],[0,0,0],[0,0,0],[-8,0,0]];
const barred=[[-4,-36,-36],[-4,-36,-36],[14,0,0],[-18,-36,-36]];
const evanescent=[[-18,0,0],[-6,0,0],[6,0,0],[-12,0,0]];
const literal=add(barred,neg(evanescent));
const source=add(seagull,exchange,antifield,fermion,neg(literal));
const directHeat=[[1,0,36],[1,0,36],[26,0,72],[-4,0,0]];
const directDR=[[-44,0,0],[-48,0,0],[-56,0,0],[-8,0,0]];
const direct=add(directHeat,neg(directDR));
if(JSON.stringify(direct)!==JSON.stringify(source))throw Error("Unmatched finite tensor");
const [p,q,z,pq]=source;
if(p[0]+q[0]!==94 || p[0]-q[0]!==-4 || z[0]-p[0]-q[0]!==-12 || pq[0]!==4)
 throw Error("Basis conversion");
console.log("PASS: all independent finite tensor coefficients and cancellation of H2");
