// node scratchpad2/sphere-dipole-sign-check.js
// Every endpoint is an integer in units of 10^-45.
const assert = require("node:assert/strict");
const unit = 10n ** 45n;
const one = [unit, unit];
const zero = [0n, 0n];
const integer = n => [BigInt(n) * unit, BigInt(n) * unit];
const floor = (n, d) => n >= 0n ? n / d : -((-n + d - 1n) / d);
const ceil = (n, d) => -floor(-n, d);
const min = v => v.reduce((x, y) => x < y ? x : y);
const max = v => v.reduce((x, y) => x > y ? x : y);
const add = (a, b) => [a[0] + b[0], a[1] + b[1]];
const neg = a => [-a[1], -a[0]];
const sub = (a, b) => add(a, neg(b));
function mul(a, b) {
  const v = [a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]];
  return [floor(min(v), unit), ceil(max(v), unit)];
}
function inv(a) {
  assert(a[0] > 0n);
  return [floor(unit*unit, a[1]), ceil(unit*unit, a[0])];
}
const div = (a, b) => mul(a, inv(b));
const rad = a => max([-a[0], a[1]]);
const widen = (a, e) => [a[0] - e, a[1] + e];
function square(a) {
  const b = mul(a, a);
  return [max([0n, b[0]]), b[1]];
}
function trig(x, odd) {
  let term = odd ? x : one;
  let sum = term;
  for (let n = 1; n <= 41; n++) {
    const l = 2*n + Number(odd);
    term = neg(div(mul(term, square(x)), integer((l-1)*l)));
    if (n === 41) return widen(sum, rad(term));
    sum = add(sum, term);
  }
}
const left = div(integer(44934094579n), integer(10000000000n));
const right = div(integer(44934094580n), integer(10000000000n));
const rootTest = x => sub(trig(x, true), mul(x, trig(x, false)));
assert(rootTest(left)[0] > 0n && rootTest(right)[1] < 0n);
const k = [left[0], right[1]];
const last = 16;
const j = [one, zero];
const y = [neg(inv(k)), neg(add(one, inv(square(k))))];
for (let n = 1; n <= last; n++) {
  const factor = div(integer(2*n+1), k);
  j.push(sub(mul(factor, j[n]), j[n-1]));
  y.push(sub(mul(factor, y[n]), y[n-1]));
}
assert(y[last+1][0] > y[last][1] && y[last][0] > 0n);
// y[n+1] >= 5 y[n] for n >= last+1 by recurrence and k<5.
const ratio = div(one, integer(5));
const geometric = inv(sub(one, ratio));
const tail = div(add(mul(integer(2*last+3), geometric),
                     mul(integer(2), mul(ratio, square(geometric)))),
                 y[last+1])[1];
function series(x) {
  const p = [one, x];
  for (let n = 1; n < last; n++) {
    const numerator = sub(mul(integer(2*n+1), mul(x, p[n])),
                          mul(integer(n), p[n-1]));
    p.push(div(numerator, integer(n+1)));
  }
  let re = zero, im = zero;
  for (let n = 0; n <= last; n++) {
    const weight = div(mul(integer(2*n+1), p[n]),
                       add(square(j[n]), square(y[n])));
    let a = mul(weight, j[n]), b = neg(mul(weight, y[n]));
    for (let h = 0; h < n % 4; h++) [a, b] = [neg(b), a];
    re = add(re, a);
    im = add(im, b);
  }
  return [widen(re, tail), widen(im, tail)];
}
const eq = series(zero);
function determinant(x) {
  const v = series(x);
  return sub(mul(eq[0], v[1]), mul(eq[1], v[0]));
}
const south = determinant(integer(-1));
const mid = determinant(neg(div(one, integer(2))));
assert(south[0] > 26n*unit && south[1] < 28n*unit);
assert(mid[0] > -10n*unit && mid[1] < -8n*unit);
console.log("Certified determinants: 26 < south < 28 and -10 < mid < -8.");
