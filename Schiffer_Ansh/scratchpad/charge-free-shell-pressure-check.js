// Directed fixed-point verification at the first radial/degree-three shell crossing.
'use strict';
const Q=10n**64n;
const n=x=>[BigInt(x)*Q,BigInt(x)*Q];
const lo=(x,y)=>x<y?x:y, hi=(x,y)=>x>y?x:y;
function floor(a,b){if(b<0n)return floor(-a,-b);return a<0n?-((-a+b-1n)/b):a/b;}
const ceil=(a,b)=>-floor(-a,b);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b));
function mul(a,b){const p=a.flatMap(x=>b.map(y=>x*y));return [floor(p.reduce(lo),Q),ceil(p.reduce(hi),Q)];}
function div(a,b){
  if(b[0]<=0n&&b[1]>=0n)throw Error('zero denominator');
  const p=a.flatMap(x=>b.map(y=>[x*Q,y]));
  return [p.map(([x,y])=>floor(x,y)).reduce(lo),p.map(([x,y])=>ceil(x,y)).reduce(hi)];
}
function atanReciprocal(d){
  let p=BigInt(d),s=n(0);
  for(let j=0;;j++){
    const denom=p*BigInt(2*j+1),a=[floor(Q,denom),ceil(Q,denom)];
    if(a[1]<=1n)return [s[0]-1n,s[1]+1n];
    s=j%2?sub(s,a):add(s,a);p*=BigInt(d*d);
  }
}
const tau=sub(mul(n(32),atanReciprocal(5)),mul(n(8),atanReciprocal(239)));
function rootEquation(x){
  const y=add(x,tau),A=v=>sub(n(15),mul(n(6),mul(v,v))),B=v=>mul(v,sub(mul(v,v),n(15)));
  return sub(mul(A(x),B(y)),mul(A(y),B(x)));
}
let left=7n*Q/10n,right=71n*Q/100n;
if(rootEquation([left,left])[0]<=0n||rootEquation([right,right])[1]>=0n)throw Error('crossing bracket');
for(let j=0;j<94;j++){
  const m=(left+right)/2n, val=rootEquation([m,m]);
  if(val[0]>0n)left=m;else if(val[1]<0n)right=m;else throw Error('root sign');
}
const z=[left,right],k=add(z,tau);
function trig(parity){
  let term=parity?z:n(1),sum=term;
  const z2=mul(z,z);
  for(let j=1;j<40;j++){
    term=div(mul(term,z2),n((2*j+parity)*(2*j+parity-1)));
    sum=j%2?sub(sum,term):add(sum,term);
  }
  // z<1, first omitted term <=1/80! < one grid unit.
  return [sum[0]-1n,sum[1]+1n];
}
const sin=trig(1),cos=trig(0);
let j0=div(sin,k),y0=div(neg(cos),k),j1=div(sub(j0,cos),k),y1=div(sub(y0,sin),k);
let re=n(0),im=n(0),M=n(0),previous;
for(let l=0;l<=22;l++){
  const j=l?j1:j0,y=l?y1:y0,D=add(mul(j,j),mul(y,y));
  const c=[div(mul(j,j),D),div(neg(mul(j,y)),D)],b=n((2*l+1)*(-1)**l);
  re=add(re,mul(b,c[0]));im=add(im,mul(b,c[1]));
  if(previous){const u=sub(c[0],previous[0]),v=sub(c[1],previous[1]);M=add(M,mul(n(l),add(mul(u,u),mul(v,v))));}
  previous=c;
  if(l===22){
    if(!(y1[1]<y0[0]&&y0[1]<0n&&k[1]<7n*Q))throw Error('Neumann tail');
    let df=1n;for(let p=1n;p<=45n;p+=2n)df*=p;
    if(7n**22n*Q*10n**15n>=df*(-y1[1]))throw Error('coefficient tail');
  }
  if(l>0){const factor=div(n(2*l+1),k);[j0,j1]=[j1,sub(mul(factor,j1),j0)];[y0,y1]=[y1,sub(mul(factor,y1),y0)];}
}
// For l>=22, |y_(l+1)|>5|y_l| and A_(l+1)/A_l<=7/(47*5)<1/30.
// The two signed sum tails and the omitted positive difference-square
// terms are each less than 10^-12 from A_22<10^-15.
const gap=Q/10n**12n;
re=[re[0]-gap,re[1]+gap];im=[im[0]-gap,im[1]+gap];M=[M[0],M[1]+gap];
const absmax=a=>hi(-a[0],a[1]);
if(!(re[0]>0n||re[1]<0n||im[0]>0n||im[1]<0n))throw Error('vanishing backward sum');
if(absmax(re)**2n+absmax(im)**2n>=M[0]**2n)throw Error('pressure modulus');
const fmt=a=>a.map(v=>Number(v)/Number(Q)).map(v=>v.toFixed(10)).join('..');
console.log('Strictly 0 < |B|/|L| < 1 certified. Display-rounded intervals:');
for(const [name,a] of Object.entries({k,re,im,M}))console.log(name,fmt(a));
