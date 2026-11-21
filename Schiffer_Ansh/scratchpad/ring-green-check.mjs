// Chord-interaction kernel with the common factor 1/(4*pi) suppressed.
// Run with: node ring-green-check.mjs
function ringSum(count, spacing) {
  const diameter = count * spacing / Math.PI;
  let real = 0;
  let imaginary = 0;
  let absolute = 0;
  for (let index = 1; index <= Math.floor(count / 2); index++) {
    const chord = diameter * Math.sin(Math.PI * index / count);
    const weight = (2 * index === count ? 1 : 2) / chord;
    real += weight * Math.cos(chord);
    imaginary += weight * Math.sin(chord);
    absolute += weight;
  }
  return { real, imaginary, absolute };
}

const resonantSpacing = 2 * Math.PI;
const nonresonantSpacing = 4;
const coefficient = 4 / (3 * resonantSpacing);
console.log("N         Bragg real    real minus leading log    non-Bragg modulus    non-Bragg absolute");
for (const exponent of [8, 12, 16, 20]) {
  const count = 2 ** exponent;
  const resonant = ringSum(count, resonantSpacing);
  const nonresonant = ringSum(count, nonresonantSpacing);
  const values = [
    resonant.real,
    resonant.real - coefficient * Math.log(count),
    Math.hypot(nonresonant.real, nonresonant.imaginary),
    nonresonant.absolute,
  ];
  console.log(String(count).padEnd(9), ...values.map(value => value.toFixed(6).padStart(18)));
}
