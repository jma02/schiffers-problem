// Check the exact shell Green identity from gaussian-shell-countercontrol.md.
// Each cylindrical mode starts at the inner circle with the same unit slope.
const inner = 0.25;
const amplitude = 0.004;
const phase = Math.PI / 4;
const step = 0.0004;
const points = 1024;
const initial = [0, 1, 0, 1, 0, 1];

function rhs(r, state) {
  const result = [];
  for (let m = 0; m <= 2; m++) {
    const value = state[2 * m], slope = state[2 * m + 1];
    result.push(slope, -slope / r - (1 - m * m / (r * r)) * value);
  }
  return result;
}

function shift(state, direction, scale) {
  return state.map((value, index) => value + scale * direction[index]);
}

const grid = [initial];
for (let i = 0; inner + i * step < 6; i++) {
  const state = grid[i], r = inner + i * step;
  const a = rhs(r, state);
  const b = rhs(r + step / 2, shift(state, a, step / 2));
  const c = rhs(r + step / 2, shift(state, b, step / 2));
  const d = rhs(r + step, shift(state, c, step));
  grid.push(state.map((v, j) => v + step * (a[j] + 2*b[j] + 2*c[j] + d[j]) / 6));
}

function modes(r) {
  const index = Math.floor((r - inner) / step);
  const x = (r - inner - index * step) / step;
  const left = grid[index], right = grid[index + 1], result = [];
  for (let m = 0; m <= 2; m++) {
    const j = 2*m, y = left[j], z = right[j], dy = left[j+1], dz = right[j+1];
    const v = (1-3*x*x+2*x*x*x)*y + (3*x*x-2*x*x*x)*z
      + step*x*(1-x)*(1-x)*dy + step*x*x*(x-1)*dz;
    const w = 6*x*(1-x)*(z-y)/step + (1-4*x+3*x*x)*dy + (3*x*x-2*x)*dz;
    result.push(v, w);
  }
  return result;
}

let baseIndex = 1;
while (grid[baseIndex][0] > 0) baseIndex++;
let baseRoot = inner + baseIndex * step;
for (let i = 0; i < 3; i++) {
  const [y, dy] = modes(baseRoot);
  baseRoot -= y/dy;
}

const wall = [];
for (let i = 0; i < points; i++) {
  const theta = 2 * Math.PI * i / points;
  const cs = Math.cos(theta), sn = Math.sin(theta);
  const c2 = Math.cos(2*theta+phase), s2 = Math.sin(2*theta+phase);
  let r = baseRoot;
  for (let repeat = 0; repeat < 7; repeat++) {
    const [a, da, b, db, c, dc] = modes(r);
    r -= (a + amplitude*(b*cs+c*c2)) / (da + amplitude*(db*cs+dc*c2));
  }
  const [a, da, b, db, c, dc] = modes(r);
  const slope = da + amplitude*(db*cs+dc*c2);
  const dr = amplitude*(b*sn+2*c*s2)/slope;
  wall.push({theta, r, outerWeight:slope*(r+dr*dr/r), innerWeight:inner*(1+amplitude*(cs+c2))});
}

function integrate(wave) {
  const innerSum = [0,0], outerSum = [0,0];
  for (const p of wall) {
    const one = wave(inner, p.theta), two = wave(p.r, p.theta);
    for (let j = 0; j < 2; j++) {
      innerSum[j] += p.innerWeight*one[j];
      outerSum[j] += p.outerWeight*two[j];
    }
  }
  const scale = 2*Math.PI/points;
  return {inner: innerSum.map(v => v*scale), outer: outerSum.map(v => v*scale),
    absoluteError: scale*Math.hypot(innerSum[0]-outerSum[0],innerSum[1]-outerSum[1])};
}

function plane(r,theta,angle,shift) {
  const direction = theta-angle;
  const scale = Math.exp(-r*Math.sinh(shift)*Math.sin(direction));
  const arg = r*Math.cosh(shift)*Math.cos(direction);
  return [scale*Math.cos(arg),scale*Math.sin(arg)];
}

console.log('base root, wall range', baseRoot, Math.min(...wall.map(p=>p.r)), Math.max(...wall.map(p=>p.r)));
for (const shift of [0, 0.8, 1.5]) {
  console.log('complex angle', shift, integrate((r,t)=>plane(r,t,0.37,shift)));
}
const angles = Array.from({length:128},(_,j)=>2*Math.PI*j/128);
const weights = angles.map(a=>Math.exp(32*(Math.cos(a-0.37)-1)));
const mass = weights.reduce((a,b)=>a+b,0);
console.log('Gaussian angular spectrum', integrate((r,t)=>{
  const sum = [0,0];
  for(let j=0; j<angles.length; j++) {
    const v=plane(r,t,angles[j],0);
    sum[0]+=v[0]*weights[j]/mass;
    sum[1]+=v[1]*weights[j]/mass;
  }
  return sum;
}));
