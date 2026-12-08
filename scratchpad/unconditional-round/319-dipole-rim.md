# A one-wave singleton neighborhood with a native enclosing radius of \(5.11/k\)

Consider the planar sound-soft problem with one fixed traveling plane wave, and center coordinates at the center of the known enclosing disk. The reference is the disk of radius \(2.2/k\) about this center. There is a finite number \(m\) and a tolerance \(\delta>0\) with the following property. If the true solid lies within radius \(5.11/k\) and its first signed angular far-field coefficients of orders \(|n|\le m\) differ from the reference coefficients by less than \(\delta\), the **entire exact pattern at that one incidence uniquely identifies the solid**. Native and competing solids may be disconnected, regular closed, and have arbitrary walls, with connected exterior and the variational Dirichlet condition. Competing sizes are unrestricted. The tolerance and cutoff here are existential. The finite coefficients certify uniqueness for the full column; equality of finitely sampled far fields is a different inverse problem.

The reference radius and the maximum radius of the unknown have different meanings. The latter allows any shape in a disk over twice as large as the reference disk. The neighborhood contains attainable nondisk data: small smooth noncircular deformations of the reference disk have far fields converging to its field. The theorem tests the data and applies without a deformation assumption. At this size the earlier enclosure count gives three available modes, enough for one chamber. The measured boundary work uses one of the three, leaving two. [Earlier reference-pattern neighborhoods](211-finite-readings.md) · [Measured boundary work and chamber counts](../measured-interior-traces-bound-the-full-one-wave-list.md)

## The test from the measured field

Scale to \(k=1\). Suppose every bounded chamber and candidate lies within a reporting disk \(B=B_b\) with some spare exterior collar. Let \(q_1,q_2\) be the real and imaginary parts of the total field and use \(f_i=q_i\), \(g_i=\partial_\nu q_i\) on the report circle. They are known by exterior continuation. At a nonresonant radius let \(z_i\) be the regular solution of the empty disk Helmholtz equation with trace \(f_i\). Form the real symmetric matrix
\[
 M_{ij}=\int_{\partial B} f_i\,(g_j-\partial_\nu z_j)\,ds.
\]
For each nonempty regular closed candidate with \(h\) bounded chambers,
\[
              3h+n_{\le0}(M)\ \le\ N_{B}^{<}(1).                         \tag{1}
\]
Here \(n_{\le0}\) counts nonpositive eigenvalues of a two-by-two matrix. The same argument works when the guard contains just the counted chambers with room to spare and the counted candidate has its whole material inside. This is the outer-boundary-work estimate with no interior marks. Its usefulness here is that the sign of \(M\) persists under perturbations of one *measured* far field.

For clarity, extend the native \(q_i\) by zero through the candidate. The two corrections \(q_i-z_i\) vanish on the reporting circle and their Helmholtz energy form has Gram matrix \(M\), by testing the two weak equations. Symmetry follows from the same calculation. Every chamber has two independent real Dirichlet eigenfunctions at one and a strictly lower ground state. Their zero extensions span a nonpositive three-plane. The corrections pair to zero with that plane since the native quadratures and the free lifts solve the weak equation against chamber tests. Different chambers have disjoint supports. A linear combination of the corrections that is a sum of chamber trials would make the corresponding free lift vanish on open material. Continuation makes the lift zero in \(B\); on the spare exterior collar the native phase combination then vanishes, impossible for a nonzero combination for traveling incidence. Thus dimensions add. Min–max on the nonresonant empty disk proves (1). These restrictions and zero extensions are valid at rough walls. [Variational chamber restrictions](../finite-waves-for-arbitrary-regular-closed-solids.md)

At the reporting radii used below, \(j_{1,1}<b<j_{2,1}\) and \(b<j_{0,2}\). Hence \(N_B^<(1)=3\), the radial ground mode and the two first angular modes. One strictly negative measured direction in (1) gives \(h=0\) for every matching candidate. If distinct regular closed solids had the same data, at least one of them would have a bounded chamber: the common unbounded nonzero component determines a greatest same-data regular closed solid, and every proper submatch has a bounded chamber. This proves singleton recovery, including for irregular-wall rivals. [Greatest solid and chamber criterion](../one-chamber-nested-reduction.md)

There is also a direct test of **any pair contained in the reporting disk**, even if the total has zeros outside that disk. For two distinct matching solids the unbounded joint exterior already contains the outside of the disk. After labeling, an open ball of the second solid is in the first solid's fluid behind this joint exterior. A complex-nonzero chamber through a nonzero point of that ball cannot reach the joint exterior: its projected joint-exterior indicator is locally Sobolev and is either zero or one throughout each connected nonzero chamber. Thus this particular chamber is contained in the disk. Its three trials suffice for the contradiction. [Rough-wall indicator proof](../one-wave-rough-closed-rivals.md)

## Checking one negative direction

Use incidence along the positive horizontal axis, reference radius \(a=11/5\), and \(H_m=H_m^{(1)}\). With angular measure normalized to one the radial Fourier coefficients of the reference total and of its boundary-work discrepancy are
\[
 f_m=i^m\left[J_m(b)-J_m(a)H_m(b)/H_m(a)\right],\qquad
 s_m=b f'_m-\frac{bJ'_m(b)}{J_m(b)}f_m
      =-\frac{2i}{\pi}\frac{i^m J_m(a)}{H_m(a)J_m(b)} .
\]
The last equality is the Bessel Wronskian. The coefficients at \(-m\) and \(m\) coincide. For \(L(z)=X\Re z+Y\Im z\), the normalized matrix quadratic form is
\[
 \frac{(X,Y)M(X,Y)^\top}{2\pi}
      =L(f_0)L(s_0)+2\sum_{m\ge1}L(f_m)L(s_m).
\]
The rational verifier encloses the low-order terms, bounds the entire tail, and certifies the negative sign. At \(b=5.102\) the clock \((4,5)\) already gives approximately \(-0.379935\). At \(b=5.11308\) the clock \((18,23)\) still gives approximately \(-0.0008933\). The latter reporting circle is strictly outside the allowed native disk. [Certificate](319-dipole-rim.py) · [Bessel Wronskians](https://dlmf.nist.gov/10.5)

The same mechanism gives a measured lower bound on the reach of a rival for general data. Suppose the true solid is strictly inside the circle of radius \(j=j_{1,1}\), and the known scattered field about its center has a nonzero coefficient of order \(1\) or \(-1\). Select a real quadrature whose trace on the circle has a nonzero projection onto the corresponding real dipole space. This is possible since the incident dipole trace vanishes there and \(H_1(j)\ne0\). As \(b\downarrow j\) from above, the empty dipole logarithmic derivative is \(b/(b-j)+O(1)\). All other terms in the measured boundary work stay bounded: the physical field is smooth in a fixed collar and the other multipliers are uniformly of order \(1+|m|\) there. Thus this clock's work tends to \(-\infty\). A reporting radius \(b>j\) with negative work can be found from the observed column alone, as close to the resonance as necessary. Every distinct rival must reach outside that disk by the preceding pair test. In physical units divide the radii by \(k\). This extra clearance depends on the actual column and the chosen center.

## A weighted test on the full measured column

Write the measured scattered field as \(\sum_{m\in\mathbb Z} c_m H_{|m|}(r)e^{im\theta}\) and let \(c_m^*\) be the coefficients of the reference disk. At \(b=5.11308\) set
\[
  D_b=\sum_{m\in\mathbb Z}|c_m-c_m^*|
    \left(|H_{|m|}(b)|+\frac{2}{\pi|J_{|m|}(b)|}\right).
\]
The first weight bounds the pointwise pressure error for all \(r\ge b\), by radial decrease of the Hankel modulus. The second bounds the error in \(b\partial_r U-b\Lambda_B U\) at \(r=b\), by the same Wronskian. Both sums converge if the native solid lies strictly inside \(B_b\), using a slightly smaller reporting circle in the free fluid and the fixed-argument large-order Bessel estimates.

For the clock \(L(z)=18\Re z+23\Im z\), let \(A=\|L(f_*)\|_2,\ B_0=\|L(s_*)\|_2\), using normalized rim measure, and let \(u_*=\inf_{r\ge b,\theta}|U_*(r,\theta)|>0\). A directly sufficient condition is
\[
 D_b<u_*,\qquad \sqrt{853}\,(A+B_0)D_b+853D_b^2<0.0008931.
\]
Indeed the changes in each projected rim factor have \(L^2\) norm at most \(\sqrt{853}\,D_b\). Expanding their product and using Cauchy–Schwarz preserves the negative sign, while the first condition keeps the known exterior nonzero. This weighted condition uses all angular coefficients. The compactness argument below gives a different sufficient condition involving only finitely many of them.

In particular **\(D_b\le 1/3{,}000{,}000\) suffices**. The verifier gives \(A<20\), \(B_0<61\), and \(u_*>1/32\). Since \(\sqrt{853}<30\), the change in the work is less than \(0.000811\). The reference modulus check covers 5,664 polar boxes from \(r=5.11\) to \(r=32\), then uses a uniform outgoing tail bound. Replay the work, spectrum, rim norms and exterior margin together from the repository root:

~~~sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/319-dipole-rim.py --guard
~~~

## Why the sign works for a neighborhood of attainable patterns

Fix the native bound \(a_0=5.11<b=5.11308\), and choose \(a_0<a'<s<b\). At any fixed native radius the traveling plane fields have a uniform distant guard where the scattered modulus is at most one half, and are precompact in \(C^j\) on every compact exterior collar, for every finite \(j\). These are exterior estimates and do not require an upper bound on the hidden pressure. [All-size planar guard and collar compactness](191-all-size-planar-list.md)

Here is the extension of those exterior estimates from smooth walls to a regular closed native solid \(D\subset\overline B_{a_0}\). Exhaust its connected exterior from within by connected smooth exterior domains whose obstacles stay in \(B_{a'}\). One construction takes smooth outer neighborhoods of \(D\) shrinking to it, keeps the unbounded component of each exterior, and fills the other components. Every compact subset of the true exterior is eventually exterior to these obstacles: connect a finite cover of it to the exterior of the guard by finitely many paths of positive clearance. The zero-extended Dirichlet spaces on a fixed truncation sphere then converge in the variational sense. Weak limits still vanish quasi-everywhere on \(D\), since every approximating space is contained in the space for \(D\). Smooth functions supported off \(D\), dense with the outer trace left free, give recovery. With the exact outgoing boundary operator on the truncation sphere, normalized blow-up would have a weak homogeneous limit and hence zero limit by uniqueness. Compact volume embedding and the Gårding estimate would contradict unit norm. Bounded solutions therefore converge weakly to the solution for \(D\), and local elliptic estimates give convergence on exterior collars. All uniform smooth-obstacle bounds for the common radius \(a'\) pass to these physical fields. [Truncated outgoing variational argument](168-ground-moment.md)

If no finite \(m,\delta\) worked, take a sequence agreeing more and more accurately with the reference in every fixed Fourier coefficient. Collar compactness and the outgoing Fourier expansion force convergence to the reference in \(C^1\) on the annulus from \(s\) to the uniform distant guard (and in higher norms on slightly smaller collars). The reference total is nonzero everywhere on that annulus; this is covered by the disk certificate at the reference radius \(2.2\). Beyond the guard the common uniform estimate prevents zeros. Thus the native field is nonzero at all \(|x|\ge s\) eventually. Any rival reaching \(s\) would have a farthest wall point there or farther, contradicting the nonzero native value by continuation from the exterior radial ray. Equivalently one may use the common unbounded nonzero component and regular closedness for a rough rival. Consequently all rivals and their bounded chambers lie inside the same reporting circle, and all agree with the native field on the outside collar. [Physical disk nonvanishing](../soft-disk-2d.md) · [Containment for rough rivals](312-rough-recovery.md)

Finally the reference sign persists by \(C^1\) trace convergence (or \(H^{1/2}\) continuity of the empty disk Dirichlet-to-Neumann form and convergence of the rim normal traces). Equation (1) applies to each matching obstacle on this sequence and rules out a second one. The argument works for every fixed native bound strictly less than the certified reporting radius, with its own cutoff and tolerance. For general data at this size either the exterior may contain inaccessible regions or the required negative boundary work may fail. Uniform one-wave uniqueness for every input pattern remains at the explicit bound \(kR\le2.3006\). [Uniform one-wave theorem](315-native-radius.md)

There are actual measured columns for which this fixed reporting circle supplies no negative direction. Take a concentric native disk of sufficiently small positive radius \(\epsilon\). The Dirichlet eigenvalues of \(B_b\setminus\overline B_\epsilon\) decrease to those of \(B_b\) as \(\epsilon\downarrow0\): a logarithmic cutoff around the origin approximates each smooth disk trial in \(H^1\), and domain monotonicity gives the reverse inequality. Both spaces then have exactly three eigenvalues below one and no eigenvalue at one. In the empty disk's nondegenerate Dirichlet energy-minus-mass form, the perforated Dirichlet space already contains the entire negative index. Its form-orthogonal complement is positive definite, by nondegeneracy of both forms and the splitting obtained by solving on the perforated space. All the measured corrections \(q_i-z_i\) belong to that complement. Thus the same clock test that excludes a rival near the radius-\(2.2\) disk cannot supply a negative value for these small-disk data, although their actual list is also a singleton.
