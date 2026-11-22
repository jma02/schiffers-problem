// Integer interval certificate for the five real Herglotz probes at k=1,
// outer radius 5, trial support radius 2. Endpoints are multiples of 10^-30.
const scale = 10n ** 30n;
const point = n => [BigInt(n) * scale, BigInt(n) * scale];
function floor(a, b) {
  if (b < 0n) return floor(-a, -b);
  return a < 0n ? -((-a + b - 1n) / b) : a / b;
}
const ceil = (a, b) => -floor(-a, b);
const min = values => values.reduce((a, b) => a < b ? a : b);
const max = values => values.reduce((a, b) => a > b ? a : b);
const add = (a, b) => [a[0] + b[0], a[1] + b[1]];
const sub = (a, b) => [a[0] - b[1], a[1] - b[0]];
function mul(a, b) {
  const products = a.flatMap(x => b.map(y => x * y));
  return [floor(min(products), scale), ceil(max(products), scale)];
}
function div(a, b) {
  if (b[0] <= 0n && b[1] >= 0n) throw Error('zero denominator');
  const pairs = a.flatMap(x => b.map(y => [scale * x, y]));
  return [min(pairs.map(([x, y]) => floor(x, y))), max(pairs.map(([x, y]) => ceil(x, y)))];
}
function trig(x, parity) {
  let sum = point(0), factorial = 1n;
  for (let i = 0; i <= 80; ++i) {
    if (i) factorial *= BigInt(i);
    if (i % 2 !== parity) continue;
    const numerator = BigInt(x) ** BigInt(i) * scale;
    const term = [floor(numerator, factorial), ceil(numerator, factorial)];
    sum = (i - parity) % 4 === 0 ? add(sum, term) : sub(sum, term);
  }
  if (BigInt(x) ** 81n * scale >= 81n * factorial) throw Error('Taylor remainder');
  return [sum[0] - 1n, sum[1] + 1n];
}
function spherical(x) {
  const r = point(x), sine = trig(x, 1), cosine = trig(x, 0);
  const j0 = div(sine, r), y0 = div(sub(point(0), cosine), r);
  const j1 = div(sub(j0, cosine), r), y1 = div(sub(y0, sine), r);
  return [[j0,y0], [j1,y1], [sub(div(mul(point(3),j1),r),j0), sub(div(mul(point(3),y1),r),y0)]];
}
const outer = spherical(5), inner = spherical(2);
let schur = point(0);
for (let l = 0; l <= 2; ++l) {
  const [ja, ya] = outer[l], [js, ys] = inner[l];
  const C = div(mul(js,ja), sub(mul(js,ya),mul(ys,ja)));
  if (!(l < 2 ? C[1] < 0n : C[0] > 0n)) throw Error('incorrect probe inertia');
  const den = add(mul(ja,ja),mul(ya,ya));
  const real = div(mul(ja,ja),den), imag = div(sub(point(0),mul(ja,ya)),den);
  // The sign of Re(i^(l-1) j/h) disappears on squaring.
  const amplitude = l % 2 ? real : imag;
  schur = add(schur, div(mul(point(2*l+1),mul(amplitude,amplitude)),C));
}
if (!(schur[0] * 1000n > 5741n * scale && schur[1] * 1000n < 5742n * scale)) {
  throw Error('Schur certificate not proved');
}
console.log('Four negative probe directions; 5.741 < B C^(-1) B^T/(4 pi) < 5.742.');
