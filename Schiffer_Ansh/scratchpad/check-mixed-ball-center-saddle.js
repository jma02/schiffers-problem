// Entire spherical waves on one three-dimensional unit ball, k=1.
// The normalization avoids huge spherical Neumann functions near the center.
function regularBessel(order, radius) {
  let term = 1;
  let sum = 1;
  for (let j = 1; j < 80; j++) {
    term *= -radius * radius / (2 * j * (2 * order + 2 * j + 1));
    sum += term;
    if (Math.abs(term) < 1e-18) break;
  }
  return sum;
}

function sphericalPhase(label, beta, T) {
  const r = 1 / T;
  let real = Math.cos(beta * r), imaginary = Math.sin(beta * r);
  let previousPolynomial = 1, polynomial = 1;
  let wallYm1 = 0, wallY = Math.cos(1);
  let innerYm1 = 0, innerY = Math.cos(r);
  let wallRatioScale = 1, innerRegularScale = 1, mixedScale = T;
  for (let l = 0; l < 180; l++) {
    const wallYp1 = l === 0 ? Math.cos(1) + Math.sin(1) :
      wallY - wallYm1 / ((2 * l - 1) * (2 * l + 1));
    const innerYp1 = l === 0 ? Math.cos(r) + r * Math.sin(r) :
      innerY - r * r * innerYm1 / ((2 * l - 1) * (2 * l + 1));
    const wallJ = regularBessel(l, 1);
    const normalizedRatio = label === 'soft' ? -wallJ / wallY :
      (l * wallJ - regularBessel(l + 1, 1) / (2 * l + 3)) /
      ((2 * l + 1) * wallYp1 - l * wallY);
    const ratio = wallRatioScale * normalizedRatio;
    const ratioTimesY = -normalizedRatio * mixedScale * innerY;
    const ratioTimesJ = ratio * innerRegularScale * regularBessel(l, r);
    const weight = (2 * l + 1) * polynomial / (1 + ratio * ratio);
    const realPart = -weight * (ratio * ratioTimesJ + ratioTimesY);
    const imaginaryPart = weight * (ratioTimesJ - ratio * ratioTimesY);
    switch (l % 4) {
      case 0: real += realPart; imaginary += imaginaryPart; break;
      case 1: real -= imaginaryPart; imaginary += realPart; break;
      case 2: real -= realPart; imaginary -= imaginaryPart; break;
      case 3: real += imaginaryPart; imaginary -= realPart; break;
    }
    const nextPolynomial = l === 0 ? beta :
      ((2 * l + 1) * beta * polynomial - l * previousPolynomial) / (l + 1);
    [previousPolynomial, polynomial] = [polynomial, nextPolynomial];
    [wallYm1, wallY] = [wallY, wallYp1];
    [innerYm1, innerY] = [innerY, innerYp1];
    wallRatioScale /= (2 * l + 1) * (2 * l + 3);
    innerRegularScale *= r / (2 * l + 3);
    mixedScale *= T / (2 * l + 3);
  }
  return Math.log(Math.hypot(real, imaginary)) - Math.log(T);
}

for (const label of ['soft', 'hard']) {
  for (const beta of [0, 0.4, 1 / Math.sqrt(2), 0.8]) {
    const target = 0.5 * Math.sqrt(1 - beta * beta);
    const slopes = [[20, 40], [40, 60], [60, 80]].map(([a, b]) =>
      (sphericalPhase(label, beta, b) - sphericalPhase(label, beta, a)) / (b - a));
    console.log(label, beta.toFixed(4), 'predicted', target.toFixed(6),
      'slopes', slopes.map(value => value.toFixed(6)).join(' '));
  }
}
