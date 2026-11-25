// Integer interval certificate for the two scalar cutoff tests in the companion note.
// One stored unit is 10^{-24}. Every division rounds its two bounds outwards.
const assert = require("node:assert/strict")
const unit = 10n ** 24n
function floorDiv(a, b) {
  return a >= 0n ? a / b : -((-a + b - 1n) / b)
}
function ceilDiv(a, b) {
  return -floorDiv(-a, b)
}
function rat(a, b = 1) {
  a = BigInt(a) * unit
  b = BigInt(b)
  return [floorDiv(a, b), ceilDiv(a, b)]
}
function dec(text) {
  const negative = text.startsWith("-")
  const [i, f = ""] = (negative ? text.slice(1) : text).split(".")
  const value = BigInt(i + f.padEnd(24, "0")) * (negative ? -1n : 1n)
  return [value, value]
}
function add(a, b) { return [a[0] + b[0], a[1] + b[1]] }
function neg(a) { return [-a[1], -a[0]] }
function sub(a, b) { return add(a, neg(b)) }
function mul(a, b) {
  const values = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
  return [floorDiv(values.reduce((a, b) => a < b ? a : b), unit),
    ceilDiv(values.reduce((a, b) => a > b ? a : b), unit)]
}
function div(a, b) {
  assert(b[0] > 0n)
  return mul(a, [floorDiv(unit ** 2n, b[1]), ceilDiv(unit ** 2n, b[0])])
}
const zero = rat(0), one = rat(1), two = rat(2)
const sq = x => mul(x, x)
function trigExp(x, kind) {
  assert(x[0] >= 0n && x[1] <= 9n * unit)
  let term = one, sum = zero
  for (let j = 0; j <= 64; j++) {
    const coeff = kind === "exp" ? (j % 2 ? -1 : 1) :
      (kind === "sin" ? [0, 1, 0, -1][j % 4] : [1, 0, -1, 0][j % 4])
    if (coeff) sum = add(sum, coeff < 0 ? neg(term) : term)
    term = div(mul(term, x), rat(j + 1))
  }
  // x^65/65! bounds the absolute Lagrange remainder for sin, cos and exp(-x).
  return [sum[0] - term[1], sum[1] + term[1]]
}
const expMinus = x => trigExp(x, "exp")
const cos = x => trigExp(x, "cos")
const sin = x => trigExp(x, "sin")
function atanAlternating(x) {
  let power = x, sum = zero
  for (let j = 0; j < 24; j++) {
    const term = div(power, rat(2 * j + 1))
    sum = add(sum, j % 2 ? neg(term) : term)
    power = mul(power, sq(x))
  }
  return [sum[0], add(sum, div(power, rat(49)))[1]]
}
const pi = sub(mul(rat(16), atanAlternating(rat(1, 5))), mul(rat(4), atanAlternating(rat(1, 239))))
const cubeLow = dec("1.2599210498948731"), cubeHigh = dec("1.2599210498948732")
assert(mul(sq(cubeLow), cubeLow)[1] < two[0] && mul(sq(cubeHigh), cubeHigh)[0] > two[1])
const Q = mul(pi, [cubeLow[0], cubeHigh[1]])
assert(Q[0] > dec("3.95815871")[1] && Q[1] < dec("3.95815872")[0])
function W(x, m, initialArc) {
  const p = initialArc ? one : div(m, x)
  return [add(one, mul(p, sub(cos(x), one))), mul(p, sin(x))]
}
function wallSquare(x, m, initialArc, ar, ai) {
  const [u, v] = W(x, m, initialArc)
  return add(sq(add(sub(one, mul(ar, u)), mul(ai, v))), sq(add(mul(ar, v), mul(ai, u))))
}
function mesh(a, b, pieces, fn) {
  const width = sub(b, a)
  for (let j = 0; j <= pieces; j++) fn(add(a, mul(width, rat(j, pieces))))
  return div(width, rat(pieces))
}
function lowerEndpoint() {
  const k = dec("0.360611"), m = mul(two, k), s = dec("0.933799"), t = div(k, Q)
  const a = div(one, sq(s)), h = sub(one, expMinus(mul(s, k)))
  const den = sub(one, mul(add(two, a), h))
  const L = div(mul(t, add(one, mul(a, sub(one, expMinus(mul(s, Q)))))), den)
  const ar = dec("1.0427993"), ai = dec("-0.2938224"), absBound = dec("1.083403"), rho = dec("0.468462")
  assert(add(sq(ar), sq(ai))[1] < sq(absBound)[0])
  for (const [lo, hi, steps, first] of [[zero, m, 600, true], [m, dec("6.284"), 4500, false]]) {
    let max = 0n
    const spacing = mesh(lo, hi, steps, x => {
      const value = wallSquare(x, m, first, ar, ai)[1]
      if (value > max) max = value
    })
    const interpolation = div(mul(rat(3), sq(spacing)), rat(8))
    assert(max + interpolation[1] < sq(rho)[0])
  }
  const upper = add(mul(absBound, t), mul(L, rho))
  assert(upper[1] < dec("0.999992")[0])
  console.log("kappa=0.360611: uniform upper objective < 0.999992")
}
function upperEndpoint() {
  const k = dec("0.360612"), m = mul(two, k), t = div(k, Q), L0 = dec("1.92397")
  for (const [lo, hi, steps] of [[rat(1, 4), dec("0.91"), 330], [dec("0.91"), dec("0.96"), 334], [dec("0.96"), two, 520]]) {
    let least = unit
    const spacing = mesh(lo, hi, steps, s => {
      const s2 = sq(s)
      const first = mul(t, sub(add(s2, one), expMinus(mul(s, Q))))
      const second = mul(L0, sub(mul(add(mul(two, s2), one), expMinus(mul(s, k))), add(s2, one)))
      const g = sub(first, second)[0]
      if (g < least) least = g
    })
    assert(least - div(mul(rat(32), sq(spacing)), rat(8))[1] > 0n)
  }
  const ws = [W(m, m, true), W(dec("3.62501"), m, false)], p = dec("0.37441332")
  const hs = [[dec("0.04876848246284"), dec("-0.9988081023798")], [dec("0.80165313669052"), dec("0.59778611442538")]]
  let cr = zero, ci = zero, support = zero
  for (let i = 0; i < 2; i++) {
    const [hr, hi] = hs[i], [u, v] = ws[i], weight = i === 0 ? p : sub(one, p)
    assert(add(sq(hr), sq(hi))[1] < one[0])
    cr = add(cr, mul(weight, add(mul(hr, u), mul(hi, v))))
    ci = add(ci, mul(weight, sub(mul(hr, v), mul(hi, u))))
    support = add(support, mul(weight, hr))
  }
  assert(mul(sq(L0), add(sq(cr), sq(ci)))[1] < sq(t)[0])
  assert(mul(L0, support)[0] > dec("1.000008")[1])
  console.log("kappa=0.360612: every scalar and Yukawa parameter gives objective > 1.000008")
}
lowerEndpoint()
upperEndpoint()
