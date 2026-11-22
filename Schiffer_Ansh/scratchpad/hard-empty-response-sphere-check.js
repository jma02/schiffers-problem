// Plane-wave hard-sphere check for hard-empty-response-flux.md, n=3 and R=1.
const radius = 0.5;
const firstNeumannRoot = 2.081575977818101;

function sphericalJ(order, argument) {
  if (order === -1) return Math.cos(argument) / argument;
  let term = 1;
  for (let j = 1; j <= order; j++) term *= argument / (2 * j + 1);
  let sum = term;
  for (let m = 1; m <= 100; m++) {
    term *= -(argument ** 2) / (2 * m * (2 * order + 2 * m + 1));
    sum += term;
    if (Math.abs(term) < 1e-17 * Math.abs(sum)) break;
  }
  return sum;
}

function radialTable(argument, maxOrder) {
  const neumann = [-Math.cos(argument) / argument];
  neumann.push(-Math.cos(argument) / argument ** 2 - Math.sin(argument) / argument);
  for (let l = 1; l <= maxOrder; l++) {
    neumann.push((2 * l + 1) * neumann[l] / argument - neumann[l - 1]);
  }
  return Array.from({length: maxOrder + 1}, (_, l) => {
    const j = sphericalJ(l, argument);
    return {j, jp: l * j / argument - sphericalJ(l + 1, argument),
      y: neumann[l], yp: l * neumann[l] / argument - neumann[l + 1]};
  });
}

function rotatingRealPair(real, imaginary, order) {
  return [[real, imaginary], [-imaginary, real], [-real, -imaginary],
    [imaginary, -real]][order % 4];
}

function check(k, maxOrder) {
  const inner = radialTable(k * radius, maxOrder);
  const outer = radialTable(k, maxOrder);
  const response = [0, 0], fill = [0, 0], missingMass = [0, 0];
  for (let l = 0; l <= maxOrder; l++) {
    const a = inner[l], b = outer[l], weight = 4 * Math.PI * (2 * l + 1);
    // j'_l(ka) / (j'_l(ka) + i y'_l(ka)), scaled to avoid large squares.
    const ratio = a.jp / a.yp;
    const cr = ratio ** 2 / (1 + ratio ** 2), ci = -ratio / (1 + ratio ** 2);
    const field = (j, y) => rotatingRealPair(j * (1 - cr) + ci * y,
      -j * ci - cr * y, l);
    const trace = field(b.j, b.y), normal = field(b.jp, b.yp);
    const wall = field(a.j, a.y);
    const mass = radius ** 3 / 2 * (a.j ** 2 -
      sphericalJ(l - 1, k * radius) * sphericalJ(l + 1, k * radius));
    for (let i = 0; i < 2; i++) {
      const emptyCoefficient = normal[i] / b.jp;
      response[i] += weight * k * normal[i] * (trace[i] - emptyCoefficient * b.j);
      fill[i] += weight * radius * l * wall[i] ** 2;
      missingMass[i] += weight * mass * emptyCoefficient ** 2;
    }
  }
  const lower = response.map((m, i) => m +
    k ** 2 * (1 - (k / firstNeumannRoot) ** 2) * missingMass[i]);
  return {response, fill, lower};
}

for (const k of [0.03, 0.1, 0.4, 1, 1.8]) {
  const result = check(k, 24), shorter = check(k, 14);
  for (let i = 0; i < 2; i++) {
    for (const field of ['response', 'fill', 'lower']) {
      if (Math.abs(result[field][i] - shorter[field][i]) > 1e-12) {
        throw new Error('Truncation check failed.');
      }
    }
    if (result.fill[i] + 1e-13 < result.lower[i]) throw new Error('Failed fill bound.');
  }
  console.log(k, ...[...result.response, result.lower[1], result.fill[1]]
    .map(value => (value / k ** 2).toFixed(8)));
}
