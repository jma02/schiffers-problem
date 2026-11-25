// Rigorous rational enclosures of the normalized soft-sphere conormal at ka=1.
// Tail bounds and the two convex-hull applications are in nested-gaussian-pressure.md.
function gcd(a, b) {
  if (a < 0n) a = -a;
  while (b !== 0n) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}
class Fraction {
  constructor(n, d = 1n) {
    if (d < 0n) { n = -n; d = -d; }
    const g = gcd(n, d);
    this.n = n / g;
    this.d = d / g;
  }
  plus(b) { return new Fraction(this.n*b.d + b.n*this.d, this.d*b.d); }
  times(b) { return new Fraction(this.n*b.n, this.d*b.d); }
  scale(n, d = 1n) { return new Fraction(this.n*n, this.d*d); }
  bounds(thousandthMargin) {
    const roundedTowardZero = 1000n*this.n/this.d;
    return [roundedTowardZero-thousandthMargin, roundedTowardZero+thousandthMargin]
      .map(v => Number(v)/1000);
  }
}
function partialConormal(numerator, denominator) {
  const u = new Fraction(numerator, denominator);
  let previous = new Fraction(0n), current = new Fraction(1n);
  let olderH = [0n,0n], h = [1n,0n];
  let real = new Fraction(0n), imag = new Fraction(0n);
  for (let l = 0n; l <= 7n; l++) {
    const m = 2n*l+1n, sign = l % 2n ? -1n : 1n;
    const norm = h[0]*h[0]+h[1]*h[1];
    real = real.plus(current.scale(sign*m*h[0],norm));
    imag = imag.plus(current.scale(-sign*m*h[1],norm));
    const legendre = current.times(u).scale(m).plus(previous.scale(-l)).scale(1n,l+1n);
    const nextH = l===0n ? [1n,1n] : [olderH[0]-m*h[1],olderH[1]+m*h[0]];
    [previous,current] = [current,legendre];
    [olderH,h] = [h,nextH];
  }
  return {real:real.bounds(2n),imag:imag.bounds(2n)};
}
for (const n of [-4n,-1n,1n,4n]) console.log(Number(n)/4,partialConormal(n,4n));
