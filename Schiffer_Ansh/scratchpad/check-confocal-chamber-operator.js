// Evaluate the separated operators on exp(i k d.x), dividing out that common phase.
// Families include distinct parameters and repeated spherical blocks.
const cases = [
  { axes: [1, 4], x: [1.2, 2.3], direction: [3, -2] },
  { axes: [1, 3, 7], x: [-0.8, 1.4, 2.6], direction: [2, 3, -1] },
  { axes: [1, 1, 4, 9, 9], x: [0.4, -1.1, 1.3, 0.3, 2.7], direction: [4, -2, 3, 1, 5] },
  { axes: [0, 0, 0, 5, 5, 5], x: [1, 2, -1, 3, 1, -2], direction: [2, 1, 4, -3, 3, 1] },
];
const sum = (values) => values.reduce((a, b) => a + b, 0);
const product = (values) => values.reduce((a, b) => a * b, 1);
const dot = (a, b) => sum(a.map((v, i) => v * b[i]));

for (const { axes, x, direction } of cases) {
  const k = 1.7;
  const n = axes.length;
  const d = direction.map(v => v / Math.sqrt(dot(direction, direction)));
  const distinct = [...new Set(axes)].sort((a, b) => a - b);
  const blocks = distinct.map(a => {
    const indices = axes.flatMap((b, i) => a === b ? [i] : []);
    const xs = indices.map(i => x[i]);
    const ds = indices.map(i => d[i]);
    const xd = dot(xs, ds);
    return {
      a, m: indices.length, r2: dot(xs, xs),
      angular: [-k * k * (dot(xs, xs) * dot(ds, ds) - xd * xd), -k * (indices.length - 1) * xd],
    };
  });
  const poles = distinct.map(a => -a).reverse();
  const secular = s => 1 - sum(blocks.map(b => b.r2 / (s + b.a)));
  const roots = poles.map((lo, i) => {
    let hi = (i + 1 < poles.length) ? poles[i + 1] : lo + 1 + dot(x, x);
    for (let j = 0; j < 90; j++) {
      const mid = (lo + hi) / 2;
      if (mid === lo || mid === hi) break;
      if (secular(mid) < 0) lo = mid;
      else hi = mid;
    }
    return (lo + hi) / 2;
  });
  const laplace = [0, 0];
  const interpolated = [0, 0];
  for (const s of roots) {
    const q = product(distinct.map(a => s + a));
    const coefficient = 2 * q * sum(blocks.map(b => b.m / (s + b.a)));
    const dx = x.map((v, j) => v / (2 * (s + axes[j])));
    const ddx = x.map((v, j) => -v / (4 * (s + axes[j]) ** 2));
    const first = dot(dx, d);
    const radial = [-4 * q * k * k * first ** 2, 4 * q * k * dot(ddx, d) + coefficient * k * first];
    for (const b of blocks) {
      const weight = product(distinct.filter(a => a !== b.a).map(a => a - b.a)) / (s + b.a);
      for (let j = 0; j < 2; j++) radial[j] += weight * b.angular[j];
    }
    const pPrime = product(roots.filter(t => s !== t).map(t => s - t));
    for (let j = 0; j < 2; j++) {
      laplace[j] += radial[j] / pPrime;
      interpolated[j] += (s - sum(roots)) * radial[j] / pPrime;
    }
  }
  const xd = dot(x, d);
  const ambient = [
    k * k * (dot(x, x) - xd * xd - sum(d.map((v, i) => (sum(distinct) - axes[i]) * v * v))),
    k * (n - 1) * xd,
  ];
  const error = Math.max(Math.hypot(laplace[0] + k * k, laplace[1]),
    Math.hypot(interpolated[0] - ambient[0], interpolated[1] - ambient[1]));
  console.log('n=' + n + ' blocks=' + blocks.map(b => b.m).join(',') + ' max error=' + error.toExponential(3));
  if (!(error < 5e-11)) process.exitCode = 1;
}
