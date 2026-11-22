// Exact bounds on the cross-flux coefficient C(x)/k^6 in Experiment 4.
// The positive terms of this cosine series decrease from m=2 on for x<=4.
const gcd = (x, y) => y === 0n ? (x < 0n ? -x : x) : gcd(y, x % y)
function fraction(n, d = 1n) {
  const g = gcd(n, d)
  return [n / g, d / g]
}
function add([n, d], [m, q]) { return fraction(n*q + m*d, d*q) }
function multiply([n, d], [m, q]) { return fraction(n*m, d*q) }
function compare([n, d], [m, q]) { return n*q - d*m }
function bounds(x) {
  let term = fraction(1n, 4n), sum = term, upper
  for (let m = 0n; m < 11n; m++) {
    term = multiply(term, fraction(
      -x*x*(2n*m+3n)*(m+5n)*(m+2n),
      (2n*m+1n)*(2n*m+2n)*(2n*m+4n)*(m+4n)*(m+3n)
    ))
    sum = add(sum, term)
    if (m === 9n) upper = sum
  }
  return [sum, upper]
}
for (const [x, lower, upper] of [[1n, 176n, 177n], [4n, -180n, -179n]]) {
  const [lo, hi] = bounds(x)
  if (compare(lo, fraction(lower, 1000n)) <= 0n ||
      compare(hi, fraction(upper, 1000n)) >= 0n) {
    throw Error('cross-flux bound failed')
  }
  console.log(`${lower}/1000 < C(${x})/k^6 < ${upper}/1000`)
}
