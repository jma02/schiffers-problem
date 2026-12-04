// Exploratory finite-difference calculation for the fixed resonant annulus.
// The crossing in the companion note is established by Sturm comparison.
"use strict";

function radialEigenvalue(order, index, innerRadius, cells) {
  const step = (1 - innerRadius) / (cells + 1);
  const inverseStepSquared = 1 / (step * step);
  const diagonal = Array.from({ length: cells }, (_, j) => {
    const radius = innerRadius + (j + 1) * step;
    return 2 * inverseStepSquared + (order * order - 0.25) / (radius * radius);
  });
  const discreteFreeValue = 4 * inverseStepSquared *
    Math.sin(index * Math.PI / (2 * (cells + 1))) ** 2;
  let lo = discreteFreeValue + order * order - 0.25 - 1;
  let hi = discreteFreeValue + (order * order - 0.25) / innerRadius ** 2 + 1;

  for (let trial = 0; trial < 56; trial++) {
    const energy = (lo + hi) / 2;
    let below = 0;
    let previous;
    for (const entry of diagonal) {
      let pivot = entry - energy;
      if (previous !== undefined) pivot -= inverseStepSquared ** 2 / previous;
      if (pivot === 0) pivot = -Number.MIN_VALUE;
      if (pivot < 0) below++;
      previous = pivot;
    }
    if (below < index) lo = energy;
    else hi = energy;
  }
  return (lo + hi) / 2;
}

for (const cells of [200, 400, 800]) {
  const gap = radius =>
    radialEigenvalue(2, 2, radius, cells) - radialEigenvalue(9, 1, radius, cells);
  let lo = 0.12;
  let hi = 0.85;
  if (!(gap(lo) < 0 && gap(hi) > 0)) throw new Error("Missing sign bracket");
  for (let trial = 0; trial < 40; trial++) {
    const middle = (lo + hi) / 2;
    if (gap(middle) > 0) hi = middle;
    else lo = middle;
  }
  const radius = (lo + hi) / 2;
  const frequency = Math.sqrt(radialEigenvalue(2, 2, radius, cells));
  console.log(cells, radius.toFixed(10), frequency.toFixed(10));
}
