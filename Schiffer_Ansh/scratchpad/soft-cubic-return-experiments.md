# Two continuation tests on the asymmetric sound-soft oval

Both experiments use one physical incident traveling wave and evaluate the complex total field. A positive value along a continued path has a geometric use. An equal-data buried soft rival would have to reproduce the continuation until the path first meets it, where its Dirichlet trace is zero. A return to the same physical wall, or a compulsory critical point of its inverse conformal map, provides a possible endpoint for this contradiction.

## 1. Add a known ripple

At \(k=2.5\) add \(96^{-4}t^{-96}\) to the exterior chart from the [focused beam experiment](gaussian-beam-nested-ovals.md). The incident field is \(e^{ikx}\). Take \(A=13\) and the design depth \(T=0.185169\). Evaluate the trace at the exterior top of a strip using 768 boundary nodes. A weighted Dirichlet Green solve on the exterior and a weighted Volterra solve on the interior give these results. Values in the last column include the first sampled point outside the physical wall.

| Radial steps | Fourier cutoff | First sampled exterior depth | Smallest sampled \(\lvert U(-u)\rvert/u\) |
|---:|---:|---:|---:|
| 48 | 240 | 0.181312 | 8.9691967 |
| 72 | 320 | 0.180026 | 8.9699692 |
| 96 | 400 | 0.179383 | 8.9700049 |

The computed complex wall derivative was \(8.62390-3.92396i\), near the original wall value \(8.62423-3.92416i\). The smallest magnitude is stable under these refinements. The endpoint normalized value moves from \(8.6321-4.2016i\) to \(8.51854-4.14598i\). This finite experiment provides a check on the mechanism. The [asymptotic proof](soft-analytic-approximants-all-rivals.md) separately establishes return and nonvanishing for sufficiently large orders in any prescribed finite smooth neighborhood. [Reproduction script](soft-laurent-small-ripple-check.py)

## 2. Keep the original oval at \(k=16\)

Use the same original wave \(e^{16ix}\) and the *unmodified* chart
\[
 f(t)=2t+0.32e^{0.22i}t^{-1}+0.16e^{0.85i}t^{-2}+0.045e^{-0.41i}t^{-3}.
\]
The short path is \(t=e^{-u+i\arg\tau}\), ending at the simple zero \(\tau=0.67425549+0.07812340i\) of \(f'\), at \(u\simeq0.38748\). Normalize by the signed log coordinate \(s=-u\), taking the conormal limit at zero. First compute the wall charge with high-precision Kress quadrature, then continue the total field using the characteristic integral. A second method obtains the integral from data on a real exterior characteristic.

| Method | Normalized complex endpoint | Smallest sampled normalized magnitude |
|---|---:|---:|
| Kress, 448–576 nodes, 112–144 harmonics | \(-6.61603961+1.58123681i\) | \(0.01541038\) |
| Real-characteristic reflection, independent exterior solution | \(-6.61610839+1.58115274i\) | \(0.01541045\) |

The first method sampled 257 positions. The minimum is at the original wall, where the conormal is about \(0.01498762+0.00358485i\). Refinement is essential. With 192 boundary nodes and 64 harmonics the first method gave \(-64.379-138.084i\); increasing just the cutoff to 94 gave an error of order \(10^6\). With 320 nodes, 64 harmonics still failed and 80 gave \(-6.5879+1.5204i\). Interval arithmetic encloses the discrete charge solve. A continuum error bound is still needed for the true exterior data, propagation through the characteristic integral and interpolation between samples. If these estimates give a positive uniform lower bound, the critical-point obstruction excludes every strictly buried sound-soft rival of this particular oval, with no shape or circumradius constraint on the rival. [Native-sheet obstruction](laurent-critical-hull-all-rivals.md) · [Kress calculation](soft-cubic-physical-critical-path.py) · [Real-characteristic calculation](laurent_real_characteristic_path.py) · [Analytic reflection formula](https://arxiv.org/abs/1009.1262)

**Outcome.** Two independent numerical constructions agree on the short original path and the marked experiment reproduces a physical wall return. A small residual on the real boundary by itself gave unreliable continuation at low resolution. Certifying a whole real characteristic is the remaining step for the unmodified example.

**Subsequent validation.** The missing continuum estimate has since been obtained. The [full proof for the unmodified oval](soft-cubic-one-wave-full-uniqueness.md) establishes a positive bound through the endpoint, a nonzero parameter derivative there, and connected nonzero exterior paths. It identifies the original oval among all admissible planar soft rivals.
