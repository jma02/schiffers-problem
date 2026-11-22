// Deterministic point-source collocation check for the static soft-body Hessian.
// Run with node soft-optical-hessian-check.js. All dimensions refer to the
// original spheroid. epsilon scales its physical size at unit wave number.
const a = 1.6, b = 1;
const e = Math.sqrt(1 - (b / a) ** 2);
const cap = 4 * Math.PI * a * e / Math.atanh(e);
const volume = 4 * Math.PI * b * b * a / 3;
const la = (1 - e * e) * (Math.atanh(e) - e) / (e ** 3);
const lt = (1 - la) / 2;
const deltaM = cap * (a * a - b * b) / 3;
const deltaP = volume * (1 / la - 1 / lt);

function solve(re, im, rhsRe, rhsIm) {
  const n = re.length;
  for (let j = 0; j < n; j++) {
    let pivot = j;
    for (let i = j + 1; i < n; i++) {
      if (Math.hypot(re[i][j], im[i][j]) > Math.hypot(re[pivot][j], im[pivot][j])) pivot = i;
    }
    [re[pivot], re[j]] = [re[j], re[pivot]];
    [im[pivot], im[j]] = [im[j], im[pivot]];
    [rhsRe[pivot], rhsRe[j]] = [rhsRe[j], rhsRe[pivot]];
    [rhsIm[pivot], rhsIm[j]] = [rhsIm[j], rhsIm[pivot]];
    const pr = re[j][j], pi = im[j][j], mag = pr * pr + pi * pi;
    for (let i = j + 1; i < n; i++) {
      const ar = (re[i][j] * pr + im[i][j] * pi) / mag;
      const ai = (im[i][j] * pr - re[i][j] * pi) / mag;
      for (let l = j + 1; l < n; l++) {
        re[i][l] -= ar * re[j][l] - ai * im[j][l];
        im[i][l] -= ai * re[j][l] + ar * im[j][l];
      }
      rhsRe[i] -= ar * rhsRe[j] - ai * rhsIm[j];
      rhsIm[i] -= ai * rhsRe[j] + ar * rhsIm[j];
    }
  }
  for (let j = n - 1; j >= 0; j--) {
    let rr = rhsRe[j], ri = rhsIm[j];
    for (let l = j + 1; l < n; l++) {
      rr -= re[j][l] * rhsRe[l] - im[j][l] * rhsIm[l];
      ri -= im[j][l] * rhsRe[l] + re[j][l] * rhsIm[l];
    }
    const pr = re[j][j], pi = im[j][j], mag = pr * pr + pi * pi;
    rhsRe[j] = (rr * pr + ri * pi) / mag;
    rhsIm[j] = (ri * pr - rr * pi) / mag;
  }
}

function evaluate(nTheta, epsilon, mu) {
  const h = Math.sqrt(1 - mu * mu);
  const points = [];
  for (let i = 0; i < nTheta; i++) {
    const theta = (i + 0.5) * Math.PI / nTheta;
    for (let j = 0; j < 2 * nTheta; j++) {
      const phi = j * Math.PI / nTheta;
      points.push([b * Math.sin(theta) * Math.cos(phi), b * Math.sin(theta) * Math.sin(phi), a * Math.cos(theta)]);
    }
  }
  const sources = points.map(p => p.map(v => v * 0.69));
  const re = [], im = [], real = [], imag = [];
  for (const x of points) {
    const rr = new Float64Array(points.length), ri = new Float64Array(points.length);
    for (let j = 0; j < sources.length; j++) {
      const s = sources[j];
      const dist = Math.hypot(x[0] - s[0], x[1] - s[1], x[2] - s[2]);
      rr[j] = Math.cos(epsilon * dist) / (4 * Math.PI * dist);
      ri[j] = Math.sin(epsilon * dist) / (4 * Math.PI * dist);
    }
    re.push(rr); im.push(ri);
    const arg = epsilon * (h * x[0] + mu * x[2]);
    real.push(Math.cos(arg)); imag.push(Math.sin(arg));
  }
  solve(re, im, real, imag);
  const weights = [];
  let fi = 0, grad1 = 0, grad2 = 0;
  for (let j = 0; j < sources.length; j++) {
    const s = sources[j];
    const arg = -epsilon * (h * s[0] + mu * s[2]);
    const c = -epsilon / (4 * Math.PI);
    const wr = c * (real[j] * Math.cos(arg) - imag[j] * Math.sin(arg));
    const wi = c * (real[j] * Math.sin(arg) + imag[j] * Math.cos(arg));
    const s1 = -mu * s[0] + h * s[2], s2 = s[1];
    weights.push([wr, s1, s2]);
    fi += wi; grad1 += epsilon * s1 * wi; grad2 += epsilon * s2 * wi;
  }
  const p1 = grad1 / fi, p2 = grad2 / fi;
  let diff = 0;
  for (const [w, s1, s2] of weights) {
    diff += w * ((epsilon * s2 - p2) ** 2 - (epsilon * s1 - p1) ** 2);
  }
  const computed = 4 * Math.PI * diff / (epsilon ** 3);
  const predicted = h * h * (deltaM + 16 * Math.PI ** 2 * mu ** 2 * (deltaM - deltaP) ** 2 / cap ** 3);
  return [points.length, epsilon, mu, computed.toFixed(6), predicted.toFixed(6), ((computed / predicted - 1) * 100).toFixed(3)];
}
console.log("nodes epsilon axial_cosine scaled_H_difference predicted relative_error_percent");
for (const nTheta of [8, 12, 16]) {
  for (const mu of [0, 0.6]) {
    for (const epsilon of [0.12, 0.04, 0.015]) console.log(...evaluate(nTheta, epsilon, mu));
  }
}
