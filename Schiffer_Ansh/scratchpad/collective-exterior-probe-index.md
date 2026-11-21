# A measured negative index for every branch of the sound-soft fiber

Fix one traveling plane wave at one positive frequency. Let \(\Omega\) be a bounded smooth enclosure, with connected exterior and \(k^2\) outside its Dirichlet spectrum. Assume every admissible sound-soft generator of the measured column is strictly inside \(\Omega\) and that the measured total-field germ supplies the physical Cauchy traces \(f_i,g_i\) on its boundary. Here \(i=1,2\) denotes the two real phases. Put
\[
 M_{ij}=\int_{\partial\Omega}f_i(g_j-\Lambda_\Omega f_j),\qquad
 r=n_-(M),\qquad N_\Omega=\#\{\lambda_j^D(\Omega)<k^2\}.
\]
The interior real Dirichlet-to-Neumann operator \(\Lambda_\Omega\) and the matrix \(M\) are computed at the same physical frequency. Let \(A\) denote the unbounded nonzero continuation component determined by the measured field, and let \(s=\#\{\lambda_j^D(A\cap\Omega)\le k^2\}\), counting multiplicities. A smaller open set certified to lie in \(A\cap\Omega\), or simply \(s=0\), also gives a valid lower count. Then the full one-wave fiber obeys
\[
                   |\mathcal F|\ \le\
       2^{\lfloor (N_\Omega-r-s)/3\rfloor}.
\]
The footprint, topology and number of components of a rival are otherwise unrestricted. In a nonresonant three-dimensional test ball with \(j_{3/2,1}<kR<j_{5/2,1}\), there are four lower enclosure modes. Hence \(r+s\ge2\) proves one-wave uniqueness. At the upper endpoint \(j_{5/2,1}=5.763459\ldots\) the displayed DtN matrix is undefined; a passed nonresonant interior radius with clearance gives the conclusion. [Two-quadrature probe](one-column-probe-index.md) · [Binary fiber theorem](soft-fiber-binary-bound.md)

## 1. Zero-fill only the initial collective exterior

For any nonempty finite candidate list \(S\), let \(O\) be the unbounded component of the intersection of all its exteriors. Every member's field agrees on \(O\); its common value tends to zero on \(\partial O\) because some member owns a wall at each point. The finite list has a common free collar about \(\partial\Omega\) in \(O\). Extend the two real phases from \(O\cap\Omega\) by zero in \(\Omega\setminus O\), obtaining \(u_i^0\in H^1(\Omega)\). For example use signed truncations of the phases vanishing where their absolute value is below \(\epsilon\), taking an outer cutoff only when testing away from \(\partial\Omega\). The truncated functions vanish near the interior frontier on compact subsets, and converge in \(H^1\) by the bounded physical energy and dominated convergence. This avoids regularity assumptions on the frontier of \(O\).

Let \(p_i\) be the regular interior Helmholtz solution with trace \(f_i\), and \(w_i=u_i^0-p_i\in H^1_0(\Omega)\). With \(Q(v,w)=\int_\Omega(\nabla v\cdot\nabla w-k^2vw)\), one has \(Q(w_i,w_j)=M_{ij}\). In detail, to evaluate \(Q(u_i^0,u_j^0)\), replace the second factor by one fixed candidate's physical field on its own exterior in \(\Omega\). The values and gradients agree in \(O\); the first factor and gradient vanish almost everywhere elsewhere. The first factor has zero trace on that candidate's wall, since it is \(H^1\) and vanishes in its solid. Ordinary Green's identity on the fixed smooth candidate exterior therefore gives just \(\int_{\partial\Omega}f_i g_j\). All other terms involving \(p_i\) are computed by its smooth-domain identity. Symmetry follows as well.

Every vector of \(\operatorname{span}\{w_i\}\) is \(Q\)-orthogonal to \(H^1_0(O\cap\Omega)\) and to zero-extensions of \(H^1_0(B)\) for every open \(B\subset\Omega\setminus O\). The first statement follows by the interior Helmholtz equations on \(O\); the second uses the vanished physical term and the regular \(p_i\). Pick an \(r\)-dimensional negative subspace of these defect vectors. It is linearly independent of every \(Q\)-orthogonal nonpositive subspace.

Along each branch of the binary proof, every charged chamber \(B\) lies in the original \(\Omega\setminus O\). Indeed reducing the candidate list only enlarges the collective exterior. Each charged chamber is outside the collective exterior of its parent node. If an owner branch does not enlarge that exterior the charged chamber lies inside the new fixed solid, also outside the parent exterior. The construction makes the charges pairwise disjoint down a single branch. Equivalently, take any packing by connected open sets \(B_j\subset\Omega\setminus O\) with \(\lambda_3(B_j)\le k^2\); the binary argument bounds the finite family by \(2^{\max\#\{B_j\}}\) already at its initial node. The three zero-extended low modes from each such set give a nonpositive space of dimension three per chamber. They are mutually \(Q\)-orthogonal, and orthogonal to the \(s\) nonpositive modes of \(A\cap\Omega\subset O\cap\Omega\). The latter inclusion holds by following a nonzero path from infinity: it cannot first hit any of the zero walls. The entire direct sum with the \(r\) defect vectors is nonpositive. Min–max and the nonresonance of \(\Omega\) give \(3\#\{B_j\}+s+r\le N_\Omega\). This proves the claimed bound for every finite list and hence for the whole fiber.

**What worked.** The same initial exterior serves every later branch; no selected physical field inside a charged chamber has to agree with the field inside another chamber. **Limit.** Directly zero-filling \(A\) in place of \(O\) would require agreement with the actual Cauchy data throughout an exterior collar. The inclusion \(A\subset O\) suffices for the additional count \(s\) in the proof above.

## 2. A certified test away from the first dipole pole

Normalize \(k=1\), take \(d=e_3\), and consider the physical test sphere of radius \(a=19/8\) about \(c=(1,0,2)\). The enclosing probe is centered at the origin and has \(R=187/40=4.675\). Its near-side and far-side orientation are determined by the incident wave. In the convention \(u-I\sim e^{ir}F/r\), the translated far data are
\[
 F(\omega)=e^{2i-i\omega_1-2i\omega_3}\,
 i\sum_{j\ge0}(2j+1)\frac{j_j(a)}{h_j^{(1)}(a)}P_j(\omega_3).
\]
This follows by matching every spherical incoming partial wave to its outgoing Dirichlet reflection. Use a real spherical harmonic basis orthonormal for normalized surface measure. For the coefficient \(\widehat F_{lm}\), write \(C_{lm}=i^{l+1}\widehat F_{lm}\), \(B_{lm}=\delta_{m0}i^l\sqrt{2l+1}\), and \(q_l=y_l(R)/j_l(R)\). The sine-in-azimuth coefficients vanish. If \(v(z)=(\Re z,\Im z)^t\), the Wronskian gives
\[
 \frac{M}{4\pi}=\sum_{l,m}
 v\big(B_{lm}+(1+iq_l)C_{lm}\big)\ v(iC_{lm})^t.
\]
Indeed the Dirichlet coefficient is \(j_l(R)B_{lm}+h_l(R)C_{lm}\), and the normal-minus-regular-DtN coefficient is \(iC_{lm}/(R^2j_l(R))\).

The exact rational calculation gives the following finite-mode values through \(l=21\), shown rounded,
\[
            \begin{pmatrix}-1.820234&0.564285\\
                             0.564285&-0.993490\end{pmatrix}.
\]
The total operator-norm error, including every omitted mode, is below \(0.142\). By the real symmetric quadratic form bound using the two diagonal entries and the off-diagonal magnitude, the full matrix is strictly negative definite. The normalized true sphere is therefore a physical \(r=2\) witness with \(|c|+a=4.6110\ldots>j_{3/2,1}\). Its true radius from the probe center precludes an enclosing test arbitrarily close above that dipole pole. [Exact rational sign check](probe-sphere-rational.py) · [Independent floating-point quadrature and search](probe-sphere-check.py)

Here are details to reproduce the rigorous error. For the finite modes, use \(z=\omega_3\) and the real normalized cosine harmonic with weight \(W_{lm}=(2l+1)(2-\delta_{m0})(l-m)!/(l+m)!\). The azimuth integral of \(e^{-i\omega_1}\cos(m\varphi)\) gives \((-i)^m J_m(\sqrt{1-z^2})\). Combining the associated Legendre factor with its Bessel series gives \(i^m P_l^{(m)}(z)\sum_{q\ge0}(-1)^q(1-z^2)^{m+q}/[2^{m+2q}q!(m+q)!]\), before multiplying by \(\sqrt{W_{lm}}\). Integrate the resulting polynomials with the exact rational moments
\[
 \frac12\int_{-1}^1 z^h(1-z^2)^p\,dz
 =\frac{2^p p!}{(h+1)(h+3)\cdots(h+2p+1)}
\]
for even \(h\), and zero for odd \(h\). The program avoids square roots by applying \(W_{lm}\) only in the final quadratic product.

The incident-phase Taylor polynomial through degree 60 has absolute remainder at most \(2^{61}/61!\) on \([-1,1]\). The cylindrical Bessel terms past \(q=25\) have absolute sum at most \(2/[4^{26}(26!)^2]\). The site far series past \(j=26\) has absolute sum below \(2\cdot10^{-50}\): bound \(|j_j(a)|\le a^j/(2j+1)!!\) by its plane-wave integral, and \(|h_j(a)|\ge (2j-1)!!/a^{j+1}\) by the positive squares formula. The next terms of this tail decrease geometrically. These errors, including multiplication by the site far norm at most 160 proved below, give absolute error \(<10^{-46}\) in each normalized mode through degree 21, since the corresponding normalized angular function is bounded by \(\sqrt{2(2l+1)}\). All integrations of the approximating polynomials use the Python standard library's exact rational arithmetic. Rounding site coefficients to 65 decimal places gives less than \(10^{-60}\) far error after their angular summation. Rounding the final polynomial's fewer than 90 coefficients and an unnormalized mode to 60 places costs \(<10^{-56}\) in the corresponding normalized mode. [Positive formula for spherical Bessel squares](https://dlmf.nist.gov/10.49.E18)

The elementary sine and cosine truncations in the script have error below \(10^{-104}\) after rounding. The alternating spherical Bessel series and the explicitly propagated spherical Neumann recurrence give \(|\Delta j_l|<10^{-99}\), \(|\Delta y_l|<2\cdot10^{-75}\) at the required radii. The checked bounds \(|j_l(R)|>10^{-16}\), \(|q_l|<10^{28}\) give \(|\Delta q_l|<10^{-54}\) including final rounding. Also \(|j_l(a)+iy_l(a)|\ge1/a\) controls division in the site far coefficient. With every normalized far coefficient bounded by 160, these errors change the finite matrix norm by less than \(10^{-9}\) after summation over its 253 cosine modes.

For the infinite tail, represent the site far field by an equivalent source on the sphere of radius one about \(c\), using normalized angular measure. Its zonal coefficients before the \(2j+1\) factors are \(i j_j(a)/[h_j(a)(-i)^j j_j(1)]\), apart from the unit translation incidence phase. Since \(j_j(1)\ge(5/6)/(2j+1)!!\) by its alternating series, the source total variation is bounded by its \(L^2\) norm, at most
\[
  (6/5)a\left[\sum_{j\ge0}(2j+1)
                    \left(\frac{a^{2j}}{(2j-1)!!}\right)^2\right]^{1/2}
   <160 .
\]
The script checks the first 35 terms rationally and bounds the rest geometrically. All sources are at radius at most \(\tau=3.237\) from the probe origin. The spherical addition formula then gives
\(\|C_{l,\cdot}\|_2\le160\sqrt{2l+1}\,\tau^l/(2l+1)!!\).
For \(l>L=21\), use \(j_l(R)\ge R^l[1-R^2/(2(2l+3))]/(2l+1)!!\). The finite Hankel polynomial gives \(|h_l(R)|\le e^R(2l-1)!!/R^{l+1}\): relative to the leading inverse-radius power its coefficient in downward index \(s\) is bounded by \(R^s/s!\), using the factorial formula. The incident cross term is bounded by \(\sqrt{2l+1}\|C_l\|_2\); the pure scattered term by \(|h_l(R)/j_l(R)|\|C_l\|_2^2\). Sum the resulting factorial and geometric tails. With \(b=(\tau/R)^2\) this gives the rationally checked upper bound
\[
 \frac{320\,\tau^{L+1}}{(2L+1)!!}
 +\frac{108\cdot160^2}{R[1-R^2/(2(2L+5))]}
                      \frac{b^{L+1}}{1-b}<0.141 .
\]
[Finite outgoing Hankel polynomial](https://dlmf.nist.gov/10.49.E6)

**What worked.** Displacing the physical sphere away from the incidence axis of the probe made both measured quadratures negative. Polynomial integration and an effective source strictly inside the true wall give a fully controlled sign. **Limit.** The numerical search found no rank-two negative examples among the surveyed concentric spheres in this four-mode range. The sign at \(R=4.675\) does not claim sign persistence all the way to the next pole.

## 3. Connected asymmetric witnesses that fit in no first-dipole ball

Keep the same sphere and choose \(R_0=4.64<R\). In \(B_{R_0}\), join its back side to \(p=-4.57c/|c|\) by a compact smooth arc which meets the sphere at one end and otherwise stays exterior to it. The arc can follow a curved asymmetric route. Take smooth solids \(D_\epsilon\) containing the sphere and \(p\), converging to their union with this arc, by thickening the arc into a capped tube and smoothing the attachment in its shrinking neighborhood. Small positive thickness gives a connected obstacle with connected exterior. Its diameter is at least \(4.57+|c|+a>9.18>2j_{3/2,1}\). In particular no translation of an earlier first-dipole-radius enclosure can contain this true obstacle.

The arc has zero \(H^1\) capacity in three dimensions. The physical fields converge on compact subsets of the exterior of the limiting sphere and arc, including a fixed collar of \(\partial B_R\). More explicitly, the Dirichlet spaces converge by the recovery test functions cut off near the arc with a transverse logarithmic cutoff, and by retention of the original sphere for the lower weak-limit condition. On a fixed truncation sphere, a hypothetical unbounded sequence, normalized in \(H^1\), has a zero homogeneous exterior limit on the original sphere by these tests. Rellich compactness on the truncation ball for zero extensions and the outgoing variational identity give strong convergence of the normalized gradients to zero, a contradiction. The bounded physical fields now converge to the original sphere solution by the same testing and exterior uniqueness. Interior estimates upgrade this to smooth convergence on fixed compact free sets. On smaller complex neighborhoods of those sets they converge holomorphically as well, by the fixed free-space Green formula on local enclosing spheres. A fixed outer sphere representation makes the real far tail uniformly zero-free for all sufficiently small \(\epsilon\). Thus the measured defect remains strictly negative definite. [Capacity-zero connecting tubes and the scattering limit](large-capacity-data-only.md)

The same convergence gives a data-certified enclosure for every rival, independently of the actual shape of the tube. The limiting sphere's total and its reflected conjugate \(U^\#(z)=\overline{U(\bar z)}\) have no common complex hypersurface germ at any real point exterior to the sphere. Indeed, in the two meridional variables \((\log|x-c|,d\cdot(x-c)/|x-c|)\), all common analytic curves have constant radius by the angular-fiber theorem. A constant real radius other than \(a\) cannot be an entire zero sphere, by the strictly positive large-angular-order radial comparison. Hence the meridional common-zero germs at these real exterior arguments are isolated. Pullback to three complex Cartesian coordinates preserves complex codimension at least two, including the incident axis: prescribing the two variables fixes the longitudinal coordinate and the sum of squares of two transverse coordinates, whose fibers have complex dimension one even when the prescribed sum is zero. [Common angular fibers and radial exclusion](soft-disk-angular-fibers.md)

Absence of such germs persists in each smaller free compact annulus. At a common zero of the limiting pair choose a transverse complex two-plane with isolated intersection at the point. A small fiber ball in that plane has no joint zero on its boundary. That lower bound holds on the same fiber boundary for all sufficiently close parallel translates, and then for both perturbed holomorphic functions by uniform convergence. Each joint fiber in the corresponding product is a compact analytic subset of a complex two-ball; it is finite. The local fiber dimension theorem gives complex dimension at most one for the entire perturbed common-zero set there. At a limiting nonzero point uniform convergence alone suffices. Finitely many such neighborhoods cover the compact annulus. Consequently its real common zero set contains no \(C^2\) two-dimensional wall patch: a complex analytic curve has locally only isolated singularities, and the tangent space to its regular part is a complex line, which cannot contain a real two-plane in \(\mathbb R^3\).

Apply the annular statement from any fixed radius strictly between \(R_0\) and \(R\) out to the uniformly zero-free real tail. If an equal-data obstacle protruded beyond that smaller radius, an outermost point and an adjacent exposed graph patch would lie in this free annulus (or tail). The analytic measured continuation agrees on the exterior side by approach from infinity, and must vanish on that patch by the rival's soft trace. This contradicts the complex dimension bound. Thus every candidate lies strictly in \(B_R\), using only properties of the exact far germ on the tested exterior. The four-mode index theorem proves uniqueness of all sufficiently thin members against arbitrary admissible \(C^2\) soft rivals. The same sign and free-annulus condition are open for further sufficiently small smooth perturbations with the same support collar.

**What worked.** Zero-capacity appendages preserve the favorable measured index while increasing the true minimum enclosing radius past the first dipole pole at every center. The separate complex-germ argument confines unknown rivals even when the real exterior field has zeros. **Limit.** Tube thickness is qualitative. This proves an explicit open family below the second angular pole and does not determine the sign of the defect for arbitrary data throughout that interval.
