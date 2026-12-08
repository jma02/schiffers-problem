# An explicit right increment for the unrestricted-rival singleton

One prescribed traveling plane and its full complex far field determine every compact regular closed planar sound-soft solid with connected exterior fitting in a disk of radius \(R\), provided

\[
 kR\le a_1=\frac{2301}{1000}+10^{-19}.
\]

Its competitor may have arbitrary size and position. For arbitrary compact obstacles the same argument identifies the zero-extended native field among compact rivals. The increment quantifies a small part of the previously proved right-neighborhood of \(a_0=2301/1000\). Both endpoints round to 2.301 to three decimal places. [Endpoint theorem and right-openness](332-native-radius.md) · [Recovery for compact obstacles](312-rough-recovery.md)

Keep the terminal boxes and witnesses of the endpoint theorem. The far guard was proved at 2.32, the coarse support inequalities and all preliminary polar strips at 2.305. Every inherited axial, Cartesian or fitted piece certified at 2.305 also applies by native-disk inclusion. For the remaining pieces the following comparison verifies the old numerical enclosures at \(a_1\).

**Finite orders and geometry.** The order-24 unweighted energy rows depend on the reporting radius through interval evaluations of \(Y_n(a)/J_n(a)\). The verifier compares the binary64 values of all four rational endpoints for every order through 28 at both radii. They coincide. It rechecks positivity of the regular Bessel functions, the tail recurrence hypothesis, positivity of the fitted rows outside the three inherited central panels and native-disk containment by all supporting tangents and coarse polygon facets. The spatial symbols, interpolation errors for finite orders, curvature ranges and common monopole coordinates depend only on the spatial boxes and geometry. The same holds after reflecting the rear coordinates. [Energy rows](216-shared-supports.py) · [Axial caps](305-axial-caps.py) · [Fixed wall](304-fixed-wall.py) · [Cartesian envelope](306-envelope.py)

**Tail moments.** Set \(N=24\), let \(c_x\) be the previous-order ratio upper bound in 162, and write

\[
 v(a)=(2N/a-c_a)^{-1},\quad
 p(a)=2(N+1)-ac_a-\frac{2a^2}{4(N+2)-a^2},\quad
 h(a)=\text{the rational lower bound on }|H_N^{(1)}(a)|^2.
\]

For \(j=0,1,2\) Hankel factors and moment order \(0\le d\le4\), each tail entry used in 162 and 172 has the form

\[
 \frac{K_j(r)}{p(a)h(a)}
 \sum_{l\ge1} \left(1+\frac{N+l}{r}\right)^d z_j(a,r)^l,
 \qquad z_j(a,r)=v(a)^2(2N/r+c_r)^j.
\]

Here \(K_j(r)>0\) is independent of the reporting radius and includes any outward square root. Each anchor \(r\) in the axial, curved and Cartesian tests lies on the \(1/64\) grid. The first grid point above \(a_0\), \(148/64\), violates the original required \(z_2<1\), so each accepted evaluation has \(r\ge149/64\). On this grid a common upper bound \(C\ge1\) for \(2N/r+c_r\) follows by checking the points through \(5/2\) and then using \(2N/r+c_r\le 2N/(5/2)+1\). [Geometric tail seed](162-trace.py) · [Fourth moments](172-jet-cert.py) · [Curved cell anchor](244-paired-graph.py) · [Directional tail anchor](301-forward-tail.py) · [Axial anchor](250-forward-projective.py)

Put \(q=(v(a_1)/v(a_0))^2\ge1\) and \(Z_i=C^2v(a_i)^2<1\). The term with \(l^e\) in the binomial expansion of the moment has series \(zP_e(z)/(1-z)^{e+1}\), where \(P_e\) has nonnegative coefficients and degree at most \(\max(0,e-1)\). This follows for \(0\le e\le4\) directly from the five power sums in 172. Each moment increases by a factor at most

\[
 \frac{p(a_0)h(a_0)}{p(a_1)h(a_1)}
 q^4\left(\frac{1-Z_0}{1-Z_1}\right)^5
 <1+3.53\cdot10^{-17}<1+2^{-54}.
\]

Indeed \(z_j(a_1,r)=qz_j(a_0,r)\), and \((1-z)/(1-qz)\) is increasing in \(z\). All inequalities for \(q,Z_i\) and the final bound are checked with rational arithmetic. The stored upper endpoint of each original moment \(t>0\) is the binary64 successor of its nearest binary64 rounding. This exceeds or equals \(t(1+2^{-54})\) since the gap to that successor is at least half an upper spacing. Hence every old tail upper endpoint also encloses its new moment. All subsequent spatial comparisons can use exactly the old operands and witnesses. This argument controls all anchors simultaneously, including the separate pressure, gradient and Hessian bounds. [Outward rounding](../soft_disk_cert_ia.py) · [Earlier table-transfer argument](233-table-transfer.md)

**Weighted forward tiles.** The extra affine-rim test uses one finite real quadratic matrix and one Hankel interval vector. The verifier independently constructs them at both radii, checks equality of every lower and upper endpoint, and reruns the high-order coercivity and remote-tail bounds at \(a_1\). The latter returns the same \(10^{-8}\). Its spatial contacts use the common Hankel vector and radius-independent spatial symbols. Thus each residual chart retains its original positive weighted lower bound. This also covers the unweighted parts of these tiles, the refined rear parent and the higher Bernstein depth of the one repaired wall piece. [Affine-rim test](328-weighted-forward.py) · [Sixteen forward tiles](329-forward-parent.py) · [Rear parent](330-rear.py) · [Wall repair](330-native-repairs.py)

The fixed comparison polygon still admits at most two Dirichlet modes through one. Every bounded connected component of the native nonzero pressure would supply at least three. The endpoint theorem's recovery argument applies because \(a_1<j_{0,1}\). [Comparison polygon](296-fitted-curve.md) · [Complete stage inventory](332-native-radius.md)

The transfer check runs from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/335-native-transfer.py
~~~
