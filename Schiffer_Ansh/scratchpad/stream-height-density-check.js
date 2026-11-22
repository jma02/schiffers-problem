// U = sin(x) + i sin(y), k=1, on the Neumann square centered at (0,0).
// The stream is -cos(x)cos(y). Its sole simple zero has degree +1 and
// height -1. The energy has constant density 2 pi on (-1,0).
const size = 640
const step = Math.PI / size
const trig = Array.from({ length: size }, (_, i) => {
  const x = (i + 0.5) * step - Math.PI / 2
  return [Math.sin(x), Math.cos(x)]
})
const sums = [0, 0, 0, 0]
for (const [sx, cx] of trig) {
  for (const [sy, cy] of trig) {
    const energy = (sy*sy*cx*cx + sx*sx*cy*cy) / (sx*sx + sy*sy)
    const height = cx * cy
    let power = 1
    for (let m = 0; m < sums.length; m++) {
      sums[m] += energy * power
      power *= height
    }
  }
}
for (let m = 0; m < sums.length; m++) {
  const actual = sums[m] * step * step / (2 * Math.PI)
  const target = 1 / (m + 1)
  console.log(m, actual.toFixed(9), target.toFixed(9))
  if (Math.abs(actual - target) > 0.00001) throw Error('moment deviates')
}
