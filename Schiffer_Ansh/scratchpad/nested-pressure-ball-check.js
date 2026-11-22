// Directed integer intervals for the exact Dirichlet ball pressures at ka=5.
// Each endpoint is an integer multiple of 10^-50. No floating point is used
// except the optional human-readable enclosure at the very end.
const Q = 10n ** 50n;
const exact = n => [BigInt(n) * Q, BigInt(n) * Q];
function floor(a, b) {
  if (b < 0n) return floor(-a, -b);
  return a < 0n ? -((-a + b - 1n) / b) : a / b;
}
const ceil = (a, b) => -floor(-a, b);
const min = xs => xs.reduce((a, b) => a < b ? a : b);
const max = xs => xs.reduce((a, b) => a > b ? a : b);
const add = (a, b) => [a[0] + b[0], a[1] + b[1]];
const neg = a => [-a[1], -a[0]];
const sub = (a, b) => add(a, neg(b));
function mul(a, b) {
  const xs = a.flatMap(x => b.map(y => x * y));
  return [floor(min(xs), Q), ceil(max(xs), Q)];
}
function div(a, b) {
  if (b[0] <= 0n && b[1] >= 0n) throw Error("division through zero");
  const pairs = a.flatMap(x => b.map(y => [x * Q, y]));
  return [min(pairs.map(([x, y]) => floor(x, y))), max(pairs.map(([x, y]) => ceil(x, y)))];
}
function trig(parity) {
  let sum = exact(0), factorial = 1n;
  for (let p = 0; p <= 100; p++) {
    if (p > 0) factorial *= BigInt(p);
    if (p % 2 === parity) {
      const t = 5n ** BigInt(p) * Q;
      const term = [floor(t, factorial), ceil(t, factorial)];
      sum = ((p - parity) / 2) % 2 === 0 ? add(sum, term) : sub(sum, term);
    }
  }
  if (5n ** 101n * Q >= factorial * 101n) throw Error("Taylor tail too large");
  return [sum[0] - 1n, sum[1] + 1n];
}
const sin = trig(1), cos = trig(0), x = exact(5);
let jp = div(sin, x), yp = div(neg(cos), x);
let jc = div(sub(jp, cos), x), yc = div(sub(yp, sin), x);
let bReal = exact(0), bImag = exact(0), M = exact(0), previous;
let dilationReal = exact(0), dilationImag = exact(0), dilationMass = exact(0);
for (let l = 0; l <= 18; l++) {
  const j = l === 0 ? jp : jc, y = l === 0 ? yp : yc;
  const den = add(mul(j, j), mul(y, y));
  const c = [div(mul(j, j), den), div(neg(mul(j, y)), den)];
  const weight = exact((2 * l + 1) * (-1) ** l);
  bReal = add(bReal, mul(weight, c[0]));
  bImag = add(bImag, mul(weight, c[1]));
  const hInvReal = div(j, den), hInvImag = div(neg(y), den);
  const hSquaredReal = sub(mul(hInvReal, hInvReal), mul(hInvImag, hInvImag));
  const hSquaredImag = mul(exact(2), mul(hInvReal, hInvImag));
  dilationReal = add(dilationReal, mul(weight, hSquaredReal));
  dilationImag = add(dilationImag, mul(weight, hSquaredImag));
  dilationMass = add(dilationMass, div(exact(2 * l + 1), den));
  if (previous) {
    const dr = sub(previous[0], c[0]), di = sub(previous[1], c[1]);
    M = add(M, mul(exact(l), add(mul(dr, dr), mul(di, di))));
  }
  previous = c;
  if (l === 18) {
    if (!(yc[1] < yp[0] && yp[1] < 0n)) throw Error("Neumann tail base");
    if (-yc[1] <= 10000000n * Q) throw Error("dilation tail base");
    let df = 1n;
    for (let p = 1; p <= 37; p += 2) df *= BigInt(p);
    // A_18 = 5^18/(37!! |y_18|) bounds |j_18/h_18|.
    if (5n ** 18n * Q * 10n ** 15n >= df * -yc[1]) throw Error("tail base too large");
  }
  if (l > 0) {
    const weight = div(exact(2 * l + 1), x);
    [jp, jc] = [jc, sub(mul(weight, jc), jp)];
    [yp, yc] = [yc, sub(mul(weight, yc), yp)];
  }
}
// Since A_(l+1)/A_l < 1/40 for l>=18, the two backward tails and
// the missing nonnegative M tail are each much smaller than 10^-12.
const tail = Q / 10n ** 12n;
bReal = [bReal[0] - tail, bReal[1] + tail];
bImag = [bImag[0] - tail, bImag[1] + tail];
M = [M[0], M[1] + tail];
// For l>=18, |y_(l+1)|/|y_l| >=(2l-4)/5>6 and |y_18|>10^7.
// The sum of (2l+1)/|y_l|^2 from l=19 on is less than 10^-12.
dilationReal = [dilationReal[0] - tail, dilationReal[1] + tail];
dilationImag = [dilationImag[0] - tail, dilationImag[1] + tail];
dilationMass = [dilationMass[0], dilationMass[1] + tail];
function verify(x, lo, hi, denom) {
  if (!(x[0] * BigInt(denom) > BigInt(lo) * Q && x[1] * BigInt(denom) < BigInt(hi) * Q))
    throw Error("interval check failed");
}
verify(bReal, -1186, -1185, 1000);
verify(bImag, -2262, -2261, 1000);
verify(M, 7734, 7735, 1000);
console.log("Certified Re B in (-1.186,-1.185), Im B in (-2.262,-2.261), M in (7.734,7.735).");
verify(dilationReal, -48876, -48875, 1000);
verify(dilationImag, -119288, -119287, 1000);
verify(dilationMass, 629689, 629690, 1000);
console.log("Certified the three dilation sums. The modulus ratio is between 0.204 and 0.206.");
