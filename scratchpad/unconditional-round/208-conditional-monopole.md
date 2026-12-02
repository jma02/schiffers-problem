# One-wave native-disk uniqueness through 2.20

A planar sound-soft obstacle that fits inside a closed disk of radius \(11/(5k)=2.20/k\) is determined by the full complex far field of one prescribed traveling plane wave among all sound-soft obstacles with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. Only the native obstacle has a size restriction. The 165-piece wall enclosure and the exact spectral count are reproduced by the [fitted-polygon certificate](208-fitted-polygon.py).

The two real phase energies of its native total field and its optical identity together give a quadratic inequality for the outgoing coefficients. At a proposed supporting wall point the field also satisfies three complex linear equations. Keeping the outgoing monopole as an independent complex variable lets the verifier use energy multipliers that give an indefinite quadratic form in the monopole. Only the positive angular orders must admit square completion. [Real trace inequalities and normalization](180-quadrature-budget.md) · [Interval verifier](208-conditional-monopole.py)

## A three-dimensional quadratic certificate

Scale to unit frequency. Write the coefficients in the real orthonormal angular basis, after a phase rotation by \(e^{i\phi}\). Let \(m=(x_0,y_0)\) denote the two real coordinates of the monopole, and let \(z_j\) denote the real and imaginary coordinates of every positive-order sine or cosine coefficient. For each admissible energy multiplier the physical field obeys
\[
 E_0(m)+\sum_{n(j)>0}(z_j^tM_jz_j+L_j^tz_j)\le0.
\]
At a supporting contact with normal \(v\), put \(\tau=(v_y,-v_x)\) and
\[
 C_\rho=(U,U_\tau,(1-\rho)U_{\tau\tau}-\rho U_v),\qquad 0\le\rho\le1 .
\]
For some such \(\rho\), all three complex components vanish. For any real-affine choice of three complex weights \(q(m)\), the real reading \(\Re(q(m)^t C_\rho)\) then vanishes. At fixed \(m\), add twice this reading to the energy and minimize in all positive-order coefficients. Write \(p(q,m)\) for the reading on the incident field and the monopole, and \(A_j(q)\) for its real row on \(z_j\). The resulting necessary inequality is
\[
 Q_\rho(m)=E_0(m)+2p(q(m),m)
 -\sum_{n(j)>0}(L_j/2+A_j(q(m))^t)^t M_j^{-1}
                       (L_j/2+A_j(q(m))^t)\le0 .
\]
Here every positive-order \(M_j\) is positive definite. No sign restriction is needed on the monopole matrix. Homogenizing in \((1,x_0,y_0)\) gives a real symmetric three-by-three matrix. Its strict positivity excludes all possible monopoles simultaneously. For fixed \(m\) and fixed affine weights the lower bound is concave in \(\rho\). Thus positivity of its endpoint forms excludes a whole closed curvature interval. A different witness, phase, and energy multiplier may be used on each interval. [Wall contact and endpoint concavity](182-real-jets.md)

The verifier selects the three coefficient columns of \(q\) by approximate real linear solves for the constant, real-monopole, and imaginary-monopole right-hand sides of the contact equations. A translation of the two monopole coordinates moves the center of the three-dimensional form near the minimizing monopole. This reduces cancellation in the interval verification. The translation and the affine weights are arbitrary fixed binary floating-point numbers on the box. All physical inequalities are checked with outward enclosures.

For angular orders one through sixteen the verifier encloses all six lower-triangular entries after square completion, including the signed off-diagonal sums. The cosine and sine multiplicity and real rotation match the existing real-phase energy formula. For each of the three homogeneous coefficient columns, the positive-order tail is bounded by the scalar trace estimates for zero, one and two Hankel factors with up to four powers of angular order. The squared norm of a sum of three vectors is at most three times the sum of their squared norms. Subtracting three times each column’s tail bound on the corresponding diagonal therefore gives a lower matrix in quadratic-form order. Positivity follows from the first and second leading minors in the two monopole coordinates and the full determinant. A floating-point eigenscore only ranks the candidate witnesses. [High-order bounds](172-jet-cert.py) · [Quantized multiplier choices](208-weights.json)

## The 2.195 native-disk certificate

The support test uses the eighteen-face polygon of the 2.18 result, the same outward-overlapping cone strips, and its additional reflected trim. The coarse support bounds are available for native radii through 2.27. The hypothetical rival can have arbitrary size, position and number of components. At each requested radius, every contact calculation uses the trace data of the larger reporting disk. The geometric polygon itself has the same exact cut-cell count throughout. Its even and odd Dirichlet counts through frequency one are bounded above by two and zero, respectively, on 22,524 upper cells. Two independent real phases on a bounded discrepancy, together with its ground state, would require three. [Geometry and discrepancy proof](204-face-cones.md) · [Integer spectral count](205-symmetric-count.md)


For the run at \(439/200\), each circle trace, each Fourier tail and every supporting-contact test uses this same rational radius. The three long cone sections use the strips from the earlier polygon. On face 17 the section \(21/4\le x\le11/2\) has sixteen further strips of width \(1/64\), each with outward overlap \(2^{-40}\) at both ends. All intervals meet their neighbors, and the outermost intervals cover the original padded endpoints. The 72 cone pieces and the final trim closed on 759,782 polar boxes. The deepest subdivision was 14. The final trim closed on 5,556 boxes.

An intermediate verification at \(219/100\) used 617,737 boxes and reached depth 11. Its sixteen substrips on face 17 used \(439/200\). Each such contact exclusion at the larger reporting radius applies to the smaller native disk by containment. All other claims in that run use \(219/100\) directly. The earlier \(2181/1000\) run used the 57 original cone pieces and final trim, with every trace taken at \(2181/1000\), and closed on 624,161 boxes.

| Face | Pieces | Boxes at 2.19 | Boxes at 2.195 | Greatest depth at 2.195 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 21,335 | 40,022 | 11 |
| 1 | 15 | 113,720 | 151,056 | 9 |
| 2 | 1 | 4,762 | 6,572 | 9 |
| 3 | 1 | 4,131 | 5,807 | 9 |
| 4 | 1 | 4,516 | 6,050 | 8 |
| 5 | 1 | 10,126 | 14,418 | 8 |
| 6 | 1 | 10,754 | 15,757 | 9 |
| 7 | 1 | 6,026 | 7,063 | 9 |
| 8 | 1 | 8,055 | 11,392 | 9 |
| 9 | 1 | 1,125 | 1,316 | 6 |
| 10 | 1 | 1,130 | 1,400 | 7 |
| 11 | 1 | 2,752 | 3,543 | 8 |
| 12 | 1 | 6,843 | 7,940 | 8 |
| 13 | 1 | 3,908 | 5,478 | 8 |
| 14 | 13 | 180,710 | 217,678 | 9 |
| 15 | 1 | 2,040 | 3,175 | 8 |
| 16 | 1 | 4,835 | 7,421 | 9 |
| 17 | 29 | 229,078 | 248,138 | 9 |
| Trim | 1 | 1,891 | 5,556 | 14 |

Run the 2.195 certificate from the repository root. The options `--row I --strip J`, `--trim`, and `--spectrum` replay individual components. Use `--radius 2.19` for the intermediate mixed-radius cover.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/208-conditional-monopole.py
~~~

## The fitted polygon proves uniqueness through 2.20

Increasing the caps of faces 4, 7 and 16 by \(1/128\), and that of the trim by \(2/128\), enlarged the polygon enough that the floating-point odd cut-cell eigenvalue estimate at mesh \(1/48\) fell to \(0.9992523\). Tightening the oblique face with normal \((5/16,1)\) recovered spectral margin. Measured in units of \(1/1024\) above the original caps, the changes \(\{1:-4,4:2,7:2,16:5,\mathrm{trim}:7\}\) give the exact count bound \([2,0]\) on 37,152 upper cells at mesh \(1/36\).

A second fit uses changes \(\{0:16,1:-8,4:2,7:2,13:4,16:5,\mathrm{trim}:7\}\). This accommodates the rear axial and nearly horizontal contact regions. Its exact count bound is also \([2,0]\), now on 37,174 upper cells. Every corresponding support check closed at the exact native radius \(11/5\), including the final reflected trim. The energy test for this fit retains the first 24 positive angular orders before bounding the omitted tail.

For orders 19 through 26 at the exact positive dyadic radial nodes, the fitted verifier propagates the elementary recurrence \(H_{n+1}(r)=(2n/r)H_n(r)-H_{n-1}(r)\) on intervals initialized by the certified values of orders 17 and 18. Orders 25 and 26 enclose derivatives for the top retained order. All signed finite-order sums use one outward addition per order. The same fourth-moment geometric tail proof starts after 24, with its Bessel and geometric-ratio hypotheses checked at that order. The ordinary scalar and two-phase tests still use their original order 16. [Fitted verifier](208-fitted-polygon.py)


The fitted verifier covers the original cone strips and the trim by 165 pieces. Internal divisions have overlap \(2^{-40}\) on each side. The rear axial support uses sixteen strips in the upper half-plane. Four of the front oblique face’s coordinate strips and five of the front axial face’s strips each receive eight parts, as do two strips on face 17. Face 17 also retains the sixteen subdivisions used in the 2.195 proof. As before, reflection supplies the lower face constraints. The complete run checked 1,071,941 polar boxes with maximum spatial depth 11. No box remained unresolved. Combining these support exclusions with the exact 37,174-cell count proves uniqueness for every native radius at most \(11/5\), with unrestricted matching rivals.

| Face | Pieces | Boxes | Greatest depth |
|---:|---:|---:|---:|
| 0 | 16 | 40,513 | 11 |
| 1 | 43 | 299,936 | 11 |
| 2 | 1 | 6,384 | 9 |
| 3 | 1 | 7,584 | 8 |
| 4 | 1 | 7,743 | 9 |
| 5 | 1 | 16,963 | 8 |
| 6 | 1 | 18,637 | 9 |
| 7 | 1 | 6,951 | 9 |
| 8 | 1 | 7,636 | 8 |
| 9 | 1 | 2,283 | 8 |
| 10 | 1 | 1,840 | 8 |
| 11 | 1 | 5,969 | 11 |
| 12 | 1 | 8,937 | 8 |
| 13 | 1 | 7,327 | 8 |
| 14 | 48 | 316,028 | 10 |
| 15 | 1 | 5,575 | 7 |
| 16 | 1 | 8,600 | 10 |
| 17 | 43 | 301,055 | 9 |
| Trim | 1 | 1,980 | 9 |

Run the full 2.20 proof from the repository root. Use `--row I --strip J` to replay one original cone strip, or add `--part N` for one of the additional subdivisions listed in `SPLIT_COUNTS`. The options `--trim` and `--spectrum` replay the final steps separately.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/208-fitted-polygon.py
~~~
