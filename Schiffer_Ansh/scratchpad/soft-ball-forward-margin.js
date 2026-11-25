// Directed integer intervals proving the forward soft-ball amplitude exceeds
// 1.1 at radius 3/2 throughout a neighborhood of the first dipole root.
const Q = 10n ** 45n;
const integer = n => [BigInt(n) * Q, BigInt(n) * Q];
function floor(a, b) {
  if (b < 0n) return floor(-a, -b);
  return a < 0n ? -((-a + b - 1n) / b) : a / b;
}
const ceil = (a, b) => -floor(-a, b);
const low = xs => xs.reduce((a,b) => a < b ? a : b);
const high = xs => xs.reduce((a,b) => a > b ? a : b);
const add = (a,b) => [a[0]+b[0], a[1]+b[1]];
const neg = a => [-a[1],-a[0]];
const sub = (a,b) => add(a, neg(b));
function mul(a,b) {
  const vals = a.flatMap(x => b.map(y => x*y));
  return [floor(low(vals),Q),ceil(high(vals),Q)];
}
function div(a,b) {
  if (b[0]<=0n && b[1]>=0n) throw Error("interval division through zero");
  const vals = a.flatMap(x => b.map(y => [x*Q,y]));
  return [low(vals.map(([x,y]) => floor(x,y))),high(vals.map(([x,y]) => ceil(x,y)))];
}
const rational = (a,b) => div(integer(a),integer(b));
const widen = (x,t) => [x[0]-t,x[1]+t];
const magnitude = x => high([-x[0],x[1]]);
const quarters = ([u,v],m) => [[u,v],[neg(v),u],[neg(u),neg(v)],[v,neg(u)]][m%4];
function regular(l,x) {
  let term=integer(1);
  for(let j=1;j<=l;j++) term=div(mul(term,x),integer(2*j+1));
  let sum=term;
  for(let m=0;m<45;m++) {
    term=neg(div(mul(term,mul(x,x)),integer(2*(m+1)*(2*l+2*m+3))));
    sum=add(sum,term);
  }
  // The alternating tail after this point is smaller than the last term.
  return widen(sum,magnitude(term));
}
function besselPolynomial(l,x) {
  let term=integer(1), real=integer(1), imag=integer(0);
  for(let m=1;m<=l;m++) {
    term=div(mul(term,integer((l+m)*(l-m+1))),mul(integer(2*m),x));
    const z=quarters([term,integer(0)],m);
    real=add(real,z[0]); imag=add(imag,z[1]);
  }
  return [real,imag];
}
function complexDiv([a,b],[c,d]) {
  const norm=add(mul(c,c),mul(d,d));
  return [div(add(mul(a,c),mul(b,d)),norm),div(sub(mul(b,c),mul(a,d)),norm)];
}
const aL=rational(4493409,1000000), aU=rational(4493410,1000000);
if (!(regular(1,aL)[0]>0n && regular(1,aU)[1]<0n)) throw Error("root bracket");
const x=[rational(449340,100000)[0],rational(449350,100000)[1]];
const R=rational(3,2), z=mul(x,R);
let wr=integer(0), wi=integer(0);
for(let l=0;l<=18;l++) {
  const ratio=complexDiv(besselPolynomial(l,z),besselPolynomial(l,x));
  const c=div(neg(mul(integer(2*l+1),regular(l,x))),R);
  const term=quarters([mul(c,ratio[0]),mul(c,ratio[1])],l);
  wr=add(wr,term[0]); wi=add(wi,term[1]);
}
// Removed global e^{ik(R-1)} has modulus one. The usual positive
// spherical Hankel modulus polynomial bounds |h_l(Rk)/h_l(k)| <=1/R.
// The tail bound is (2l+1) k^l/(2l+1)!! /R, with successive ratio
// k/(2l+1) <1/8 for l>=19 and k<=4.5.
let term=integer(1);
for(let j=1;j<=19;j++) term=div(mul(term,rational(9,2)),integer(2*j+1));
const tail=mul(div(mul(integer(39),term),R),rational(8,7))[1];
wr=widen(wr,tail); wi=widen(wi,tail);
const norm=add(mul(wr,wr),mul(wi,wi));
if (norm[0]*10000n<=12996n*Q) throw Error("failed forward lower bound");
if (!(regular(2,rational(57,10))[0]>0n && regular(2,rational(59,10))[1]<0n))
  throw Error("quadrupole root bracket");
console.log("Dipole root in (4.493409,4.493410), quadrupole root in (5.7,5.9). Forward scattered amplitude at (3/2)d exceeds 1.14 on [4.49340,4.49350].");

// Spherical outgoing Dirichlet evaluation at radius 3/2, using the
// positive coefficients of z^2 |h_l(z)|^2. The modulus ratio
// |h_l(Rk)/h_l(k)| increases in k, so use k=4.5 throughout.
function sqrtCeil(n) {
  let lo=0n, hi=1n;
  while(hi*hi<n) hi*=2n;
  while(hi-lo>1n) {
    const mid=(lo+hi)/2n;
    if(mid*mid<n) lo=mid;
    else hi=mid;
  }
  return hi;
}
function positiveHankelPoly(l,z) {
  let term=integer(1), sum=integer(1);
  for(let j=1;j<=l;j++) {
    const ratio=rational((l+j)*(l-j+1)*(2*j-1),2*j);
    term=div(mul(term,ratio),mul(z,z)); sum=add(sum,term);
  }
  return sum;
}
let sum0=0n,sum1=0n;
let forcing0=0n,forcing1=0n;
const kMax=rational(9,2);
for(let l=0;l<25;l++){
  const den=positiveHankelPoly(l,kMax), num=positiveHankelPoly(l,mul(R,kMax));
  const squared=div(div(num,den),mul(R,R));
  const upper=sqrtCeil(squared[1]*Q);
  sum0+=BigInt(2*l+1)*upper;
  sum1+=BigInt((2*l+1)*(l+3))*upper;
  const forcingSquared=div(integer(1),den);
  const forcingUpper=sqrtCeil(forcingSquared[1]*Q);
  forcing0+=BigInt(2*l+1)*forcingUpper;
  forcing1+=BigInt((2*l+1)*(l+3))*forcingUpper;
}
// For l>=25 the leading Laurent term times exp((Rk)^2/(l+1))
// bounds |h_l(Rk)|, while its leading term alone bounds |h_l(k)|
// from below. Thus ratio <=8*(2/3)^(l+1). Both weighted tails have
// ratio at most 3/4 from l=25 onwards.
const tail0=ceil(4n*8n*51n*2n**26n*Q,3n**26n);
if(sum0+tail0>=36n*Q || sum1+28n*tail0>=240n*Q)
  throw Error("evaluation-kernel bound failed");
console.log("For k<=4.5 the regular angular extension of the forward evaluation kernel has |K|<3, |div(xK)|<20.");
// 1/(k|h_l(k)|) <= k^l/(2l-1)!!; after l=25 the two weighted
// tails decrease by at least a factor 2 at each step.
let forceTail=integer(1);
for(let j=1;j<=25;j++) forceTail=div(mul(forceTail,kMax),integer(2*j-1));
const forceTail0=2n*51n*forceTail[1];
if(forcing0+forceTail0>=34n*Q || forcing1+28n*forceTail0>=230n*Q)
  throw Error("incident forcing bounds failed");
console.log("For k<=4.5 the regular angular extension of the incoming forcing has |g|<34, |div(xg)|<230.");

// Independent planar disk calculation. The shared factor 2/pi in Y_n
// must be retained because the Hankel quotient also contains J_n.
function atanhLog(z) {
  const u=div(sub(z,integer(1)),add(z,integer(1))), u2=mul(u,u);
  if(magnitude(u)*2n>=Q) throw Error("log series range");
  let term=u, sum=integer(0);
  for(let j=0;j<90;j++) {
    sum=add(sum,div(term,integer(2*j+1))); term=mul(term,u2);
  }
  return widen(mul(integer(2),sum),4n*magnitude(term));
}
function atanSmall(z){
  let term=z, s=integer(0);
  for(let j=0;j<50;j++){
    s=add(s,div(term,integer(2*j+1)));term=neg(mul(term,mul(z,z)));
  }
  return widen(s,magnitude(term));
}
const pi=sub(mul(integer(16),atanSmall(rational(1,5))),mul(integer(4),atanSmall(rational(1,239))));
let harmonicN=integer(0);
for(let j=1;j<=32768;j++) harmonicN=add(harmonicN,rational(1,j));
const gammaHigh=sub(harmonicN,mul(integer(15),atanhLog(integer(2))));
// Sum the trapezoidal errors for integral of 1/x from N to infinity.
// Their total absolute value is <=sum_{j>=N}1/(6j^3)<1/N^2.
const gamma=widen(sub(gammaHigh,rational(1,65536)),rational(1,32768*32768)[1]);
function cylindricalJ(l,z){
  let term=integer(1),sum;
  for(let j=1;j<=l;j++)term=div(mul(term,z),integer(2*j));
  sum=term;
  for(let j=1;j<=45;j++){
    term=neg(div(mul(term,mul(z,z)),integer(4*j*(l+j))));
    sum=add(sum,term);
  }
  return widen(sum,magnitude(term));
}
function cylindricalY(z,L){
  const log=add(gamma,atanhLog(div(z,integer(2))));
  let term=integer(1), harmonic=integer(0), s=integer(0), ds=integer(0);
  for(let j=1;j<=45;j++){
    term=neg(div(mul(term,mul(z,z)),integer(4*j*j)));
    harmonic=add(harmonic,rational(1,j));
    const summand=neg(mul(harmonic,term));
    s=add(s,summand);ds=add(ds,div(mul(integer(2*j),summand),z));
  }
  s=widen(s,6n*magnitude(term));ds=widen(ds,600n*magnitude(term));
  const j0=cylindricalJ(0,z),j1=cylindricalJ(1,z),c=div(integer(2),pi);
  const y=[mul(c,add(mul(log,j0),s)),mul(c,sub(sub(mul(log,j1),div(j0,z)),ds))];
  for(let l=1;l<L;l++) y.push(sub(div(mul(integer(2*l),y[l]),z),y[l-1]));
  return y;
}
const diskX=[rational(3831705,1000000)[0],rational(3831711,1000000)[1]];
if(!(cylindricalJ(1,rational(3831705,1000000))[0]>0n &&
     cylindricalJ(1,rational(3831707,1000000))[1]<0n &&
     cylindricalJ(2,rational(51,10))[0]>0n && cylindricalJ(2,rational(52,10))[1]<0n &&
     cylindricalJ(0,rational(287,100))[1]<-Q/6n &&
     magnitude(cylindricalJ(0,diskX))<Q/2n)) throw Error("planar spectral brackets");
const diskZ=mul(R,diskX),y1=cylindricalY(diskX,25),yR=cylindricalY(diskZ,25);
let zr=integer(0),zi=integer(0),sumK=0n,sumDK=0n,sumG=0n,sumDG=0n;
for(let l=0;l<=25;l++){
  const j1=cylindricalJ(l,diskX),jR=cylindricalJ(l,diskZ);
  const ratio=complexDiv([jR,yR[l]],[j1,y1[l]]);
  const weight=(l===0?1:2);
  if(l<=16){
    const coeff=neg(mul(integer(weight),j1)),v=quarters(ratio,l);
    zr=add(zr,mul(coeff,v[0]));zi=add(zi,mul(coeff,v[1]));
  }
  const ratioUpper=sqrtCeil(add(mul(ratio[0],ratio[0]),mul(ratio[1],ratio[1]))[1]*Q);
  const absDenSq=add(mul(j1,j1),mul(y1[l],y1[l]));
  const gUpper=sqrtCeil(div(rational(4,1),mul(mul(pi,pi),absDenSq))[1]*Q);
  const tail=l===25?10n:1n;
  sumK+=tail*BigInt(weight)*ratioUpper;sumDK+=tail*BigInt(weight*(l+2))*ratioUpper;
  sumG+=tail*BigInt(weight)*gUpper;sumDG+=tail*BigInt(weight*(l+2))*gUpper;
}
let diskTail=integer(1);
for(let j=1;j<=17;j++)diskTail=div(mul(diskTail,integer(2)),integer(j));
const diskError=3n*diskTail[1];
zr=widen(zr,diskError);zi=widen(zi,diskError);
if(add(mul(zr,zr),mul(zi,zi))[0]*10000n<=10816n*Q)throw Error("disk forward lower bound");
// Beyond degree 25 the Hankel order recurrence and Nicholson monotonicity
// in order give a ratio at most (2l/R+k)/(2l-k). The (l+2)-weighted
// tails thus have consecutive ratio <0.9. The forcing ratio is smaller.
if(sumK>=4n*pi[0] || sumDK>=30n*pi[0] || sumG>=30n*Q || sumDG>=200n*Q)
  throw Error("disk kernel bounds");
console.log("Disk dipole root in (3.831705,3.831707), next root in (5.1,5.2). At r=3/2 forward amplitude exceeds 1.04 on [3.831705,3.831711]. Kernel/forcing extension bounds 2, 15, 30, 200.");
// A fixed sphere for the exact finite-observation nested countertest.
// The same directed spherical Bessel routines above also give exp(i t).
function satelliteExp(t) {
  const j0=regular(0,t), j1=regular(1,t);
  return [sub(j0,mul(t,j1)),mul(t,j0)];
}
function satelliteProduct(u,v) {
  return [sub(mul(u[0],v[0]),mul(u[1],v[1])),
          add(mul(u[0],v[1]),mul(u[1],v[0]))];
}
function satelliteField(r,sign) {
  const a=integer(6), phase=satelliteExp(sub(r,a));
  let re=integer(0), im=integer(0);
  for(let l=0;l<=25;l++) {
    const ratio=complexDiv(besselPolynomial(l,r),besselPolynomial(l,a));
    const weight=mul(regular(l,a),integer(-(2*l+1)*(sign===1?1:(-1)**l)));
    const term=quarters([mul(weight,ratio[0]),mul(weight,ratio[1])],l);
    re=add(re,term[0]); im=add(im,term[1]);
  }
  const scaled=div(a,r);
  const scattered=satelliteProduct(phase,[mul(scaled,re),mul(scaled,im)]);
  const incident=satelliteExp(mul(integer(sign),r));
  let first=integer(1);
  for(let l=1;l<=26;l++) first=div(mul(first,a),integer(2*l+1));
  // |h_l(r)/h_l(a)|<=a/r, and the tail majorant ratio is <=6/53<1/8.
  const tail=mul(mul(mul(first,integer(53)),scaled),rational(8,7))[1];
  return [widen(add(incident[0],scattered[0]),tail),
          widen(add(incident[1],scattered[1]),tail)];
}
for(const [radius,bounds] of [[integer(11),[-300,-290,250,260]],
                              [rational(79,10),[-190,-180,-90,-75]]]){
  const product=satelliteProduct(satelliteField(radius,1),satelliteField(radius,-1));
  for(let i=0;i<2;i++){
    if(product[i][0]*1000n<=BigInt(bounds[2*i])*Q ||
       product[i][1]*1000n>=BigInt(bounds[2*i+1])*Q)
      throw Error("satellite forward cone check failed");
  }
}
console.log("Radius-6 forward products certified in (-.300,-.290)+i(.250,.260) and (-.190,-.180)+i(-.090,-.075).");
