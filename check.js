// node check.js -- all coefficients scaled by 3 (one variable) or 9 (two).
const assert = require('node:assert/strict');
const G = [1,-3,3,-1]; // coefficients in increasing powers of t
const H = G.map((x,i)=> x+(i+1)**2*(G[i+1]??0));
assert.deepEqual(H,[-2,9,-6,-1]);
function bern3([a,b=0,c=0,d=0]){
  return [3*a,3*a+b,3*a+2*b+c,3*(a+b+c+d)];
}
const f=bern3([-1,100]), h=bern3(H), k=bern3([1,1]), g=bern3(G);
const one=f.map((x,i)=>x-h[i]);
const two=f.map((x,i)=>f.map((y,j)=>x*y-100*(h[i]*k[j]+k[i]*h[j])));
console.log("3 h:",h,"3 (F-h):",one);
console.log("9 R:",two);
assert(Math.min(...one)>0 && Math.min(...two.flat())>0);
const sum=a=>a.reduce((x,y)=>x+y,0);
// Integral of each cubic Bernstein basis element is 1/4.
assert.equal(sum(h),sum(g));
assert.equal(sum(one)+sum(g),12*49);
assert.equal(sum(two.flat())+200*sum(g)*sum(k),144*49**2);
console.log("Exact positivity and both trace identities passed.");
// Independent binomial expansion of the witness integral, denominator 102!
let den=1n;
for(let i=1n;i<=102n;i++) den*=i;
let choose=1n, num=0n;
for(let j=0n;j<=100n;j++){
  num+=(j%2n?-1n:1n)*choose*(100n*(den/(j+2n))-den/(j+1n));
  choose=choose*(100n-j)/(j+1n);
}
assert.equal(num*101n*102n,-2n*den);
console.log("Witness expectation = -2/(49*101*102).");
