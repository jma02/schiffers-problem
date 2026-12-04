# Explicit frequency width and a fourteen-sample disk conormal witness

Throughout the exact closed band \(7.01558\le kR\le7.01559\), every real unit projection of the physical boundary conormal of the sound-soft disk has twelve strict cyclically alternating signed samples. For every wave number in that same band one fixed physical phase supplies fourteen. In particular both statements hold throughout \(|kR-j_{1,2}|\le3\cdot10^{-6}\). The Bessel bracket \(7.0155866698156187534<j_{1,2}<7.0155866698156187537\) puts that closed symmetric band strictly inside the certified band.

## Experiment 1. Directly enclose the entire fixed sign witness

For a disk centered at the origin and incident direction at angular coordinate zero, the physical outward conormal is \(-2i S/(\pi R)\), where \(S=\sum_{n\ge0}(2-\mathbf1_{n=0})i^n\cos(n\theta)/H_n^{(1)}(kR)\), by the Bessel Wronskian. Thus \(\operatorname{Re}(e^{17\pi i/32}\partial_\nu u)\) is the positive multiple \(2/(\pi R)\) of \(\operatorname{Re}(e^{\pi i/32} S)\). With sample angles \(\theta=j\pi/360\), this normalized projection has the following strict signs, each with magnitude greater than \(0.01\), throughout the closed band.

| \(j\) | 0 | 31 | 69 | 109 | 150 | 193 | 242 | 320 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sign | − | + | − | + | − | + | − | + |

The fourteen cyclic indices are \(0,31,69,109,150,193,242,320,478,527,570,611,651,689\), in units of \(\pi/360\). They use reflection about the incident axis and skip the repeated positive sign at the far end of the upper-half list. Rotation works for any fixed direction. Translating the disk multiplies its total field by the known incident phase at the center, shifting the stated physical projection accordingly.

The direct verifier partitions the frequency band into 64 closed rational boxes, encloses \(J_n,Y_n\) on each box with Arb, and takes coordinatewise unions for the retained complex coefficients \(n<36\). It checks \(Y_{36}<Y_{35}<0\) and sets \(g=72/7.01559-1>1\). The real three-term recurrence gives \(|Y_{n+1}|\ge g|Y_n|\) at every subsequent order throughout the band. Thus the omitted complex tail is bounded by \(2/(|Y_{36}|(1-g^{-1}))<2.01\cdot10^{-20}\). Testing 64 closed projective phase boxes gives at least six upper-half sign changes in each, hence twelve cyclic samples. The named phase has seven upper-half changes by the displayed fixed samples. [Direct Arb verifier](disk_dipole_band_samples.py)

**What worked.** Direct Bessel enclosures give reproducible angle indices with a common numerical sign margin. The earlier derivative-based checker now explicitly asserts both the six- and seven-change conclusions and prints the exact frequency band. [Independent checker](disk_dipole_phase_check.py) · [Original projection argument](disk-dipole-endpoint-audit.md)

**What failed.** A direct evaluation on one wide Arb frequency ball overestimated several low-order Hankel errors. Subdivision into 64 boxes and union of the resulting coefficients retained enough precision without using frequency-derivative estimates.

## Experiment 2. Separate the frequency coverage from the spectral gain

The established subcritical result is uniform in all incident directions and all \(0<kR\le K\) for any fixed \(K<j_{1,2}\), on a filled-Hausdorff neighborhood depending on \(K\). This includes \(K=7.01558\). For \(7.01558\le kR<j_{1,2}\), the fixed fourteen signs above provide eight shell nodal pieces plus the independent quadrature, and the disk has only eight eigenvalues below that frequency. At and above \(j_{1,2}\), the sign samples continue to hold, and the two new dipole eigenvalues require the separate endpoint or quantitative exclusion. [Subcritical theorem and interval atlas](disk-frequency-atlas.md) · [Endpoint argument](disk-dipole-endpoint.md)

**What worked.** The signed-sample width is many orders of magnitude larger than an arbitrarily small explicit positive spectral increment. **Where it stops.** The electrical-radius margin of \(3\cdot10^{-6}\) here is a verified sign margin in frequency. A matching uniqueness increment above the dipole still depends on the separate spectral exclusion.
