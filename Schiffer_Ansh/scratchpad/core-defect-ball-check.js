// Three-dimensional soft ball, k=1. Legendre partial waves, regular j_l
// by ascending series, irregular y_l by its stable upward recurrence.
function sphericalBessels(radius, maxDegree) {
  const regular = [];
  const singular = [];
  let leading = 1;
  for (let degree = 0; degree <= maxDegree; ++degree) {
    if (degree > 0) leading *= radius / (2 * degree + 1);
    let term = 1;
    let sum = 1;
    for (let order = 1; order <= 100; ++order) {
      term *= -radius * radius / (2 * order * (2 * degree + 2 * order + 1));
      sum += term;
      if (Math.abs(term) < 1e-17 * Math.abs(sum)) break;
    }
    regular.push(leading * sum);
    if (degree === 0) singular.push(-Math.cos(radius) / radius);
    else if (degree === 1) singular.push(-Math.cos(radius) / radius ** 2 - Math.sin(radius) / radius);
    else singular.push((2 * degree - 1) * singular[degree - 1] / radius - singular[degree - 2]);
  }
  return { regular, singular };
}

function defectEigenvalues(ballRadius, coreRadius, maxDegree) {
  const wall = sphericalBessels(ballRadius, maxDegree);
  const core = sphericalBessels(coreRadius, maxDegree);
  let real = 0;
  let mixed = 0;
  let imaginary = 0;
  for (let degree = 0; degree <= maxDegree; ++degree) {
    const norm = Math.hypot(wall.regular[degree], wall.singular[degree]);
    const j = wall.regular[degree] / norm;
    const y = wall.singular[degree] / norm;
    // i^(degree+1) times the conjugate of the unit Hankel phase.
    let phaseReal = j;
    let phaseImaginary = -y;
    for (let turn = 0; turn < (degree + 1) % 4; ++turn) {
      [phaseReal, phaseImaginary] = [-phaseImaginary, phaseReal];
    }
    const factor = -4 * Math.PI * (2 * degree + 1) * j
      * (y - j * (core.singular[degree] / core.regular[degree]));
    real += factor * phaseReal ** 2;
    mixed += factor * phaseReal * phaseImaginary;
    imaginary += factor * phaseImaginary ** 2;
  }
  const midpoint = (real + imaginary) / 2;
  const halfGap = Math.hypot((real - imaginary) / 2, mixed);
  return [midpoint - halfGap, midpoint + halfGap];
}

for (const core of [3.1, 3.0, 2.5, 2.0, 1.5, 1.0]) {
  const rows = [32, 48, 60].map(degree => defectEigenvalues(5, core, degree));
  console.log(core.toFixed(1), ...rows.map(row => row.map(x => x.toExponential(8)).join(" ")));
}
