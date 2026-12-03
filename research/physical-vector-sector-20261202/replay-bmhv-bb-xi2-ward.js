'use strict';
// Exact exterior-jet replay for the two-gaugino projection of the Ward check.
// At a single point set bar-lambda^(dot 1) = u, d_1² bar-lambda^(dot 1)=v;
// all other necessary fermion jets are zero. Use canonical u*v order.
const assert = require('node:assert/strict');
const add=(x,y)=>x.map((a,i)=>a+y[i]);
const mul=(x,y)=>[x[0]*y[0], x[0]*y[1]+x[1]*y[0], x[0]*y[2]+x[2]*y[0],
 x[0]*y[3]+x[3]*y[0]+x[1]*y[2]-x[2]*y[1]];
const scale=(n,x)=>x.map(v=>(n*v)||0);
const zero=[0,0,0,0], u=[0,1,0,0], v=[0,0,1,0];
const psi=[u,zero], dE=[v,zero], E=zero;
const upper=[[0,1],[-1,0]], lower=[[0,-1],[1,0]];
const dot=(x,y)=>x.reduce((p,a,i)=>add(p,mul(a,y[i])),zero);
const raise=(e,x)=>e.map(row=>row.reduce((p,a,i)=>add(p,scale(a,x[i])),zero));
const D=dot(dE,psi);
assert.deepEqual(D,[0,0,0,-1]);
// s_Q V_down = -2 psi_down, s_Q f = -2 E.
const sT1=scale(-2,D), sT2=scale(-2,mul(E,E));
const sT3=scale(-2,dot(raise(lower,psi),raise(upper,dE)));
assert.deepEqual(sT3,sT1);
// Common unit g² C_adj / (4pi)² / 12.
// 12*(4 T1 + 4/3 T2 - 2/3 T3)/16 = 3 T1 + T2 - (1/2) T3.
// Form twice the numerator so all coefficients are integers.
const field2=add(add(scale(6,sT1),scale(2,sT2)),scale(-1,sT3));
assert.deepEqual(field2,scale(-10,D));
const bare2=add(scale(-2,D),scale(-16,mul(E,E))); // i s_BV(theta) = E
assert.deepEqual(add(field2,bare2),scale(-12,D));
const needed2=add(scale(10,D),scale(-4,mul(E,E)));
assert.deepEqual(add(field2,needed2),zero);
console.log('Exact jet witness: projected residual equals −1/2 (d_a E) bar-lambda^a; nonzero.');
