# A strict global extension of the 2.22 certificate

The native-disk uniqueness conclusion holds for the exact rational endpoint

\[
 kR\le \frac{111}{50}+10^{-20}.
\]

The rival may have arbitrary size and location under the same one-sided wall and connected-exterior hypotheses as the [2.22 theorem](223-curved-refinement.md). Geometric inclusion of native disks gives every smaller radius. The closed-disk trace limit used at 2.22 also applies at the new endpoint.

Let \(a_0=111/50\) and \(a_1=a_0+10^{-20}\). Keep the 2.22 polygons, spline, partitions, witness choices and cutoff orders. The earlier outer and farthest-point inequalities use the fixed reporting radii 2.27 and 2.30, both larger than \(a_1\). The spline tangent separation exceeds 5/2 and the rational spectral enclosure and its two eigenvalue counts depend only on this geometry.

The spatial exclusion tests use the native radius in four places. The order-16 scalar test forms rational trace weights for every retained multiplier, then encloses each endpoint by its two adjacent machine numbers. The order-16 square and order-24 free-monopole tests enclose the rational Bessel bounds in the same way before taking their ratios. The tail moments use outward upper bounds at 18 radial anchors for order 16 and 46 for order 24. One square-test budget also takes both endpoints of the zeroth tail at radius 5/2. Finally, adaptive suggestions use the order-zero midpoint ratio or the already-enclosed Bessel inputs. The radius thresholds used to select rows have the same outcomes at both endpoints. [Scalar trace enclosure](162-trace.py) · [Higher tail moments](172-jet-cert.py) · [Square tests](182-real-jets.py) · [Free-monopole tests](208-conditional-monopole.py)

The verifier independently evaluates the rational input enclosures at both radii. At each order it verifies the Bessel sign and recurrence hypotheses at the new radius. It then checks equality after rounding for every finite-mode endpoint and every retained scalar row, equality of the rounded midpoint ratios, and equality of all outward tail inputs. Consequently every spatial test in the 2.22 proof takes identical interval operands and the same geometric guards. The 987,052 preliminary, 91 axial, 1,022,986 inner graph and 74,805 outer graph boxes still close. The spectral count remains two even and zero odd modes through one. The discrepancy-chamber argument now gives the stated endpoint. This particular comparison exploits the outward rounding in the original proof. The two rational reporting radii are distinct.

Run from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/233-table-transfer.py
```

Verified output follows.

```text
Order 16: all Bessel endpoints, trace inputs and 18 tail tables agree.
Order 24: all Bessel endpoints, trace inputs and 46 tail tables agree.
All 2,084,934 verified 2.22 box checks apply at 222000000000000000001/100000000000000000000.
```
