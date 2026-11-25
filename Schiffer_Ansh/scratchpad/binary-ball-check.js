// k = 1, true soft sphere radius a. The bound is the absolute modal sum.
const a = 0.5;
const maxOrder = 16;

function sphericalJ(order, x) {
  let term = 1;
  for (let n = 0; n < order; n++) term *= x / (2 * n + 3);
  let value = term;
  for (let j = 0; j < 100; j++) {
    term *= -x * x / (2 * (j + 1) * (2 * order + 2 * j + 3));
    value += term;
    if (Math.abs(term) < 1e-18 * Math.abs(value)) break;
  }
  return value;
}

function sphericalY(order, x) {
  let previous = -Math.cos(x) / x;
  if (order === 0) return previous;
  let current = -Math.cos(x) / (x * x) - Math.sin(x) / x;
  for (let n = 1; n < order; n++) {
    const next = (2 * n + 1) * current / x - previous;
    previous = current;
    current = next;
  }
  return current;
}

function amplitudeBound(radius) {
  let sum = 0;
  for (let n = 0; n <= maxOrder; n++) {
    const localJ = sphericalJ(n, a);
    const localH = Math.hypot(localJ, sphericalY(n, a));
    const outerH = Math.hypot(sphericalJ(n, radius), sphericalY(n, radius));
    sum += (2 * n + 1) * Math.abs(localJ) * outerH / localH;
  }
  let tail = Math.sqrt(a / radius) * Math.exp(a);
  for (let n = 1; n <= maxOrder + 1; n++) tail *= a / n;
  return {sum, tail};
}

let lower = 4;
let upper = 4.6;
for (let iteration = 0; iteration < 55; iteration++) {
  const mid = 0.5 * (lower + upper);
  if (sphericalJ(1, mid) > 0) lower = mid;
  else upper = mid;
}
const crossing = 0.5 * (lower + upper);
for (const radius of [crossing, 5]) {
  const {sum, tail} = amplitudeBound(radius);
  const volumeRatio = Math.pow(radius / Math.PI, 3) / 2;
  console.log(radius.toFixed(12), sum.toFixed(12), tail.toExponential(3),
    volumeRatio.toFixed(9));
}
