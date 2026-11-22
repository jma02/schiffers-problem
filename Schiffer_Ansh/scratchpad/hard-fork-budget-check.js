// node hard-fork-budget-check.js
// Check fixed-disk, single angular-mode controls by direct radial integration.
function integrateDiskForks(radius, step) {
  function traceDerivative(s, state) {
    const [f, df] = state;
    return [df, -df / s - (1 - 1 / s ** 2) * f];
  }
  function increment(state, slope, length) {
    return state.map((value, j) => value + length * slope[j]);
  }
  const roots = [];
  let state = [1, 0];
  for (let index = 0; index < Math.ceil((2 * radius - 1) / step); index++) {
    const s = 1 + step * index;
    const a = traceDerivative(s, state);
    const b = traceDerivative(s + step / 2, increment(state, a, step / 2));
    const c = traceDerivative(s + step / 2, increment(state, b, step / 2));
    const d = traceDerivative(s + step, increment(state, c, step));
    const next = state.map((value, j) => value + step * (a[j] + 2 * b[j] + 2 * c[j] + d[j]) / 6);
    if (s >= radius && state[1] * next[1] < 0) {
      const root = s - step * state[1] / (next[1] - state[1]);
      roots.push(root / radius);
    }
    state = next;
  }
  return roots;
}

const coarse = integrateDiskForks(30, 0.004);
const fine = integrateDiskForks(30, 0.002);
if (coarse.length !== fine.length) throw Error('Root counts differ on refinement');
const error = Math.max(...fine.map((root, j) => Math.abs(root - coarse[j])));
console.log('Frequencies in [1,2] for the radius-30 hard disk and the angular mode m=1');
console.log(fine.map(root => root.toFixed(8)).join(', '));
console.log('Count', fine.length, 'maximum change on refinement', error.toExponential(2));

const length = 0.05;
const cells = 4;
const phase = length / (2 * cells);
const target = 2 * Math.cos(2 * Math.PI / cells);
const sum = (2 * Math.cos(phase) ** 2 - target) / Math.sin(phase) ** 2;
const contrast = (sum + Math.sqrt(sum ** 2 - 4)) / 2;
const trace = 2 * Math.cos(phase) ** 2 - (contrast + 1 / contrast) * Math.sin(phase) ** 2;
console.log('Piecewise one-cell transfer, k=1, perimeter=0.05, cells=4');
console.log('Weight contrast', contrast.toFixed(5), 'trace residual', Math.abs(trace - target).toExponential(2));
