// Real two-phase conormal defect for a concentric physical ball at k = 1.
// The exact Wronskian formula is derived in supercritical-guard-inertia.md.
function sphericalBessel(maxDegree, x) {
  const j = [];
  const y = [-Math.cos(x) / x, -Math.cos(x) / (x * x) - Math.sin(x) / x];
  let leading = 1;
  for (let degree = 0; degree <= maxDegree + 1; degree++) {
    if (degree > 0) leading *= x / (2 * degree + 1);
    let term = leading;
    let sum = term;
    for (let p = 1; p < 60; p++) {
      term *= -x * x / (2 * p * (2 * degree + 2 * p + 1));
      sum += term;
      if (Math.abs(term) < Math.abs(sum) * 1e-17) break;
    }
    j.push(sum);
    if (degree >= 2) y.push((2 * degree - 1) * y[degree - 1] / x - y[degree - 2]);
  }
  return { j, y };
}

function eigenvalues(label, radius, guard, maxDegree) {
  const inner = sphericalBessel(maxDegree, radius);
  const outer = sphericalBessel(maxDegree, guard);
  let xx = 0, xy = 0, yy = 0;
  for (let l = 0; l <= maxDegree; l++) {
    let j = inner.j[l], y = inner.y[l];
    if (label === "hard") {
      j = l * j / radius - inner.j[l + 1];
      y = l * y / radius - inner.y[l + 1];
    }
    const delta = Math.atan(j / y);
    const sin = Math.sin(delta), cos = Math.cos(delta);
    const radialRatio = cos - sin * outer.y[l] / outer.j[l];
    const energy = -4 * Math.PI * (2 * l + 1) * sin * radialRatio;
    const angle = l * Math.PI / 2 + delta;
    const re = Math.cos(angle), im = Math.sin(angle);
    xx += energy * re * re;
    xy += energy * re * im;
    yy += energy * im * im;
  }
  const halfTrace = (xx + yy) / 2;
  const gap = Math.hypot((xx - yy) / 2, xy);
  const large = halfTrace + (halfTrace >= 0 ? gap : -gap);
  const small = (xx * yy - xy * xy) / large;
  return [large, small].sort((a, b) => a - b);
}

const guard = Math.PI + 1e-6;
for (const [label, radius] of [["soft", 0.2], ["hard", 0.2], ["soft", 1e-7]]) {
  const values = eigenvalues(label, radius, guard, 10);
  console.log(label, radius, values.map(value => value.toExponential(8)).join("  "));
}
