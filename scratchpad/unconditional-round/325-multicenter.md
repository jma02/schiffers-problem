# One rim window rejects the three forward-contact columns through radius 2.375

Use planar lengths scaled by the wavenumber, with unit incident field \(e^{ix_1}\). The three degree-16 outgoing columns in [the forward-contact obstruction](323-native-barrier.md) satisfy the exact optical theorem, every linear real-quadrature disk-energy inequality at their respective native radii, and the forward flat-contact equations through order three. **None of these three columns can come from any sound-soft obstacle in the closed disk of radius \(19/8=2.375\) about the specified origin.** One test at one clock and one radius rejects all three. It uses only the full far field of that one incident wave and the proposed native enclosing disk. No geometry of a competing solid enters.

## A sign-resolved conormal test

Let a smooth guard \(B\) strictly enclose a compact native sound-soft obstacle, with \(k^2<\lambda_1(B)\). For a real quadrature \(q\) let \(f=q|_{\partial B}\), \(g=\partial_\nu q|_{\partial B}\), with the normal outward from the guard. Write \(\Lambda_B\) for its empty Helmholtz Dirichlet-to-Neumann map. For every smooth nonnegative rim weight \(\psi\),
\[
 T_B(\psi)=\int_{\partial B}\big[\psi\,\mathbf1_{\{f>0\}}g-f_+\Lambda_B\psi\big]\,dS\ \ge0. \tag{1}
\]

The empty Dirichlet solution \(h\) with trace \(\psi\) is nonnegative by the subcritical maximum principle. Write \(v=q_+\), extended by zero on the material. In the weak Dirichlet equation for \(q\) on the guard use \(h\min(v/\epsilon,1)\) as a test. It vanishes quasi-everywhere on the material. Its gradient contributes \(\epsilon^{-1}\int_{0<q<\epsilon}h|\nabla q|^2\ge0\). The other terms converge to \(\int_B(\nabla v\cdot\nabla h-k^2vh)\) and the outer rim term tends to \(\int_{f>0}\psi g\). Green's formula for the smooth empty solution makes the interior integral \(\int_{\partial B} f_+\Lambda_B\psi\). This proves (1) with the stated sign for variational obstacles, without pointwise conormal data on the native wall. It applies in all dimensions. In particular, a weight supported on a positive rim arc tests its outward normal derivative against the positive-trace empty lift. Different rim weights and clocks all use the same physical column.

Positive Poisson comparison already gave the underlying pointwise majorant inside the guard. The older absolute-value boundary-work matrix also includes the sign-clipped energy test obtained with \(\psi=f_+\), by decomposing \(q_+=(q+|q|)/2\). Here the spatial weight is independent of the pressure values and is chosen on a particular arc. Its low-degree Fourier series makes its conormal explicit. The numerical exclusion below concerns the specific obstruction to the current forward support. [Positive quadrature comparison](318-peak-upper.md) · [Signed and absolute-value rim work](../angular-boundary-tests-for-the-buried-list.md#a-test-using-the-signs-of-a-real-quadrature)

## The numerical certificate

The reporting circle has radius \(b=19/8\), strictly below the first disk resonance. Set \(q=\Re(e^{4i}U)\). With angles in radians from the incident direction, set \(m=32\), \(t_0=7/4\) and
\[
 F_m(t)=\sum_{n=-m}^{m}(1-|n|/(m+1))e^{int},\qquad
 \psi(t)=\frac{F_m(t-t_0)^2+F_m(t+t_0)^2}{2\langle F_m^2\rangle}.
\]
Here \(\langle v\rangle=(2\pi)^{-1}\int_0^{2\pi}v(t)\,dt\). The fixed, even, nonnegative weight has mean one and degree 64. On its \(n\)-th cosine, \(\Lambda_B\) acts by \(J_n'(b)/J_n(b)=n/b-J_{n+1}(b)/J_n(b)\). The following are outward enclosures of \(T_B/(2\pi b)\); the right column allows arbitrary perturbations of sup norm at most \(2^{-20}\) in **each** of the two real rim readings \(f,g\), without a symmetry assumption on the perturbed data.

| Radius in the original column construction | Exact column | With perturbed rim readings |
|---:|---:|---:|
| \(921/400\) | \([-0.173954,-0.173909]\) | \([-0.174945,-0.172918]\) |
| \(2303/1000\) | \([-0.155207,-0.155163]\) | \([-0.156139,-0.154231]\) |
| \(461/200\) | \([-0.083186,-0.083143]\) | \([-0.084093,-0.082236]\) |

The calculation encloses every coefficient choice in the optical-root bracket of the original three columns. It uses their exact contact solve for orders zero and one. The incident plane and its radial derivative are expanded through angular order 28. Their two uniform remainder bounds are each smaller than \(2^{-65}\), from the alternating Bessel series and the adjacent-order derivative identity. The code encloses the positive rim arcs by dyadic interval subdivision and integrates \(\psi g-f\Lambda_B\psi\) over the certified positive arcs by its cosine antiderivative. On the unresolved cells, it bounds the integral in absolute value by the cell fraction times the sum of absolute cosine coefficients, plus the uniform remainder. The perturbation run widens the sign tests and the integrand by the allowed errors. The symmetric reference and symmetric window justify using both halves of each arc with these same pointwise enclosures. For an obstacle only known to lie in the **closed** reporting disk, apply (1) on slightly larger circles. For the three columns the rim trace is nonidentically zero and analytic, hence the integrals converge by dominated convergence to the negative reported values as the radius decreases. [Certificate](325-multicenter.py) · [Exact source coefficients](323-native-columns.json)

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/325-multicenter.py
~~~

## What shifting a containing guard does to ordinary disk energy

Suppose \(B\Subset B'\) are two smooth subcritical guards, possibly with different centers, and a proposed real field is an actual free Helmholtz solution on the closed region between them. It can be an artificial outgoing column inside \(B\). For either guard write \(W_B=\int_{\partial B} f(g-\Lambda_B f)\). Glue its empty interior lift in \(B\) to the proposed field in the surrounding region to obtain \(v\) in \(B'\), and let \(h'\) be the empty lift from \(\partial B'\). Green's identity in the surrounding region gives exactly
\[
 W_{B'}=W_B+\int_{B'}\bigl(|\nabla(v-h')|^2-k^2|v-h'|^2\bigr)\ge W_B .\tag{2}
\]
The glued trace is continuous and \(v-h'\in H^1_0(B')\). Thus every ordinary real-phase energy test on every shifted **superset** of the original disk follows from the original test. Tangent containing disks follow by thickening the outer disk before passing to the limit. This explains why recentering the linear test alone cannot eliminate these exact columns. A second known enclosing disk which cuts through the first provides additional geometric information and lies outside this implication.

Equation (1) removes the three recorded columns and their indicated rim neighborhoods from the forward-support relaxation, including for a centered true size \(2.367\). Other coefficient vectors could still realize a contact satisfying (1). The complete size-only singleton certificate remains \(kR\le2.3006\). An increase would require a uniform exclusion over the unresolved contacts and the remaining geometric stages. [Complete certificate](315-native-radius.md) · [Remaining stages](323-native-barrier.md#partial-replay-at-2301)
