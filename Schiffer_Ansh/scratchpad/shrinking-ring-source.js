// Fourier single-layer density reproducing the unit soft disk at k=1.
// The density is integrated against d(theta)/(2*pi), with kernel i*H0/4.
// Taking logarithms keeps both the small Bessel modes and the source norm in range.
function scaledJ(order, x) {
  let term = 1;
  let sum = term;
  for (let j = 1; j <= 100; ++j) {
    term *= -x * x / (4 * j * (order + j));
    sum += term;
    if (Math.abs(term) < 1e-17 * Math.abs(sum)) break;
  }
  return sum;
}

function sourceLogNorm(radius, maxOrder) {
  const y0 = 0.08825696421567696;
  const y1 = -0.7812128213002887;
  let yRatio = y1 / y0;
  let logAbsY = Math.log(y0);
  let logFactorial = 0;
  const logPowers = [];
  for (let m = 0; m <= maxOrder; ++m) {
    if (m > 0) {
      if (m > 1) yRatio = 2 * (m - 1) - 1 / yRatio;
      logAbsY += Math.log(Math.abs(yRatio));
      logFactorial += Math.log(m);
    }
    const logJ = Math.log(scaledJ(m, 1)) - m * Math.LN2 - logFactorial;
    const hi = Math.max(logJ, logAbsY);
    const lo = Math.min(logJ, logAbsY);
    const logH = hi + 0.5 * Math.log1p(Math.exp(2 * (lo - hi)));
    const logRatioJ = -m * Math.log(radius)
      + Math.log(scaledJ(m, 1)) - Math.log(scaledJ(m, radius));
    const logQ = Math.log(4) + logRatioJ - logH;
    logPowers.push(2 * logQ + (m === 0 ? 0 : Math.LN2));
  }
  const largest = Math.max(...logPowers);
  return 0.5 * (largest + Math.log(logPowers.reduce(
    (value, power) => value + Math.exp(power - largest), 0)));
}

for (const radius of [0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]) {
  const rate = 1 / (2 * radius);
  const cutoff = Math.ceil(2 * rate + 24);
  const logNorm = sourceLogNorm(radius, cutoff);
  const extended = sourceLogNorm(radius, 2 * cutoff);
  if (Math.abs(logNorm - extended) > 1e-10) throw Error('Unstable truncation');
  console.log(radius, logNorm.toFixed(8), (logNorm / rate).toFixed(8));
}
