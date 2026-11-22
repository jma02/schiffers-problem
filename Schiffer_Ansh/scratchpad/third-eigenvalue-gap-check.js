// Recompute the lens margins, torsion constants, and first-excited ball tests.
const assert = require("node:assert/strict")

function besselJ(order, x) {
  let term = order === 0 ? 1 : x / 2
  let sum = term
  for (let index = 1; index < 50; index++) {
    term *= -(x * x) / (4 * index * (index + order))
    sum += term
  }
  return sum
}

function positiveToNegativeRoot(f, lower, upper) {
  assert(f(lower) > 0 && f(upper) < 0)
  for (let step = 0; step < 55; step++) {
    const midpoint = (lower + upper) / 2
    if (f(midpoint) > 0) lower = midpoint
    else upper = midpoint
  }
  return (lower + upper) / 2
}

const diskGround = positiveToNegativeRoot(x => besselJ(0, x), 2.4, 2.41)
const diskExcited = positiveToNegativeRoot(x => besselJ(1, x), 3.83, 3.84)
const sphereExcited = positiveToNegativeRoot(x => Math.sin(x) - x * Math.cos(x), 4.49, 4.50)
const volumeSlack = 0.0001
const cases = [
  {
    dimension: 2, asymmetry: 0.04, distance: 1.78, perimeterConstant: 10,
    overlap: s => 2 / Math.PI * (Math.acos(s / 2) - s / 2 * Math.sqrt(1 - s * s / 4)),
    ground: diskGround, excited: diskExcited, reportedGap: 2e-8
  },
  {
    dimension: 3, asymmetry: 0.055, distance: 1.6,
    perimeterConstant: 181 * 27 / (2 - 2 ** (2 / 3)) ** 1.5,
    overlap: s => 1 - 3 * s / 4 + s ** 3 / 16,
    ground: Math.PI, excited: sphereExcited, reportedGap: 1.8e-14
  }
]

for (const {dimension, asymmetry, distance, perimeterConstant, overlap, ground, excited, reportedGap} of cases) {
  const maximumOuterOverlap = asymmetry * (1 + volumeSlack)
  const minimumMiddleOverlap = (1 - volumeSlack) / 2 - maximumOuterOverlap - 2 * volumeSlack
  assert(overlap(distance) > maximumOuterOverlap)
  assert(overlap(distance / 2) < minimumMiddleOverlap)
  const beta = 1 / (8 * (dimension + 2) * perimeterConstant ** 2)
  const gap = Math.expm1(dimension / 2 * Math.log1p(beta * asymmetry ** 3))
  assert(gap >= reportedGap * (1 - 1e-12))
  assert(gap < volumeSlack)
  const ballFactor = (excited / ground) ** dimension
  assert(ballFactor > 2 && ballFactor < 3)
  console.log({dimension, overlapFar: overlap(distance), overlapNear: overlap(distance / 2), gap, ballFactor})
}
