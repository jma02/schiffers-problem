# The two phases of one traveling wave forbid scalar Schwarz reflection

Let a bounded planar sound-soft obstacle have one real-analytic Jordan wall \(\Gamma\). At any \(k>0\), illuminate it by \(e^{ikd\cdot x}\). Write \(U\) for the total field continued through the wall and \(R\) for the local antiholomorphic Schwarz reflection fixing the wall. On every open collar patch there are points where \(U(x)\) and \(U(Rx)\) are linearly independent **over the reals**. This allows an arbitrary position-dependent real amplitude in a putative pointwise reflection formula.

More precisely, let \(\ell\) be counterclockwise arclength, \(\nu\) the exterior normal, \(\tau\) the unit tangent, and \(\nu_\ell=\kappa\tau\). Set
\[
 p=\partial_\nu U,\qquad J=\operatorname{Im}(\bar p\,p_\ell),\qquad
 D=J\kappa_\ell-\kappa J_\ell .
\]
The real analytic function \(D\) has only finitely many zeros on \(\Gamma\). At every other point the first failure of real collinearity occurs at order seven in a conformal transverse coordinate. The result holds for every positive frequency and every prescribed traveling direction.

## The reflected determinant

Take a local holomorphic parametrization \(F(s+i\theta)\) with the wall at \(s=0\), the exterior at \(s>0\), and counterclockwise coordinate \(\theta\). Such charts can be obtained by complexifying analytic arclength. Schwarz reflection exchanges \(s\) and \(-s\) at fixed \(\theta\). Write \(u=(\Re U,\Im U)\circ F\), \(q=u_s(0,\theta)\), \(V=k^2|F'|^2\), \(V_0=V(0,\theta)\), and \(V_1=V_s(0,\theta)\). Both real components satisfy \(u_{ss}+u_{\theta\theta}+Vu=0\) with zero wall trace. Use \(a\wedge b=a_1b_2-a_2b_1\) and \(W=q\wedge q'\), with primes for \(\theta\)-derivatives.

Expand \(u=sq+s^3a+s^4b+s^5c+s^6e+O(s^7)\). The equation gives
\[
 a=-\tfrac16(q''+V_0q),\qquad b=-\tfrac1{12}V_1q,\qquad
 e=-\tfrac1{30}\big(b''+V_0b+V_1a+V_{sss}(0,\theta)q/6\big).
\]
The wedge of the values at opposite parameters is twice the wedge of the odd and even parts. Its fifth-order term vanishes because \(b\) is parallel to \(q\). At seventh order the coefficient is \(2(q\wedge e+a\wedge b)=(V_1'W-V_1W')/90\). If \(h=|F'(i\theta)|\), then \(W=h^3J\), \(V_1=2k^2h^3\kappa\), and \(\partial_\theta=h\partial_\ell\). Consequently
\[
 \operatorname{Im}\big(\overline{U(F(s+i\theta))}\,U(F(-s+i\theta))\big)
       =\frac{k^2 h^7}{45}D\,s^7+O(s^9).
\]
The determinant is odd in \(s\). In arclength coordinates \(h=1\) on the wall. The fourth-order defect of ordinary odd reflection is parallel to the conormal and thus cancels in this determinant. [Ordinary odd reflection and the fourth normal derivative](../Schiffer_Ansh/scratchpad/annular-double.md)

## Why the measured wave makes the coefficient nonzero somewhere

Choose a unit vector \(v\perp d\). The derivative \(B=\partial_v U\) is purely outgoing because the transverse derivative of the incident plane vanishes. With the convention \(U_s(r\omega)=r^{-1/2}e^{ikr}(F_d(\omega)+O(r^{-1}))\) for the scattered field, its flux is
\[
 I=\operatorname{Im}\int_\Gamma\bar B\,\partial_\nu B\,d\ell
   = k^3\int_{S^1}(v\cdot\omega)^2|F_d(\omega)|^2\,d\omega>0 .
\]
Green's identity gives the equality. Vanishing would force the continuous far field to be zero, hence the incident plane itself to satisfy the homogeneous wall condition. At the wall \(B=(v\cdot\nu)p\), the normal-normal Hessian is \(-\kappa p\), and the mixed normal-tangent Hessian is \(p_\ell\). Thus
\[
             I=\int_\Gamma(v\cdot\nu)(v\cdot\tau)J\,d\ell .
\]
If \(D\equiv0\), on any open curved arc \(J=c\kappa\) for a real constant \(c\). A closed analytic Jordan wall has such an arc. Analytic continuation around the wall gives the same identity everywhere, including all inflections. The last integral then vanishes because \(\partial_\ell(v\cdot\nu)^2=2\kappa(v\cdot\nu)(v\cdot\tau)\). Its strict positivity proves \(D\not\equiv0\), hence finiteness of its zero set and the asserted failure on every open collar patch. [Differentiated traveling waves and wall momentum](../Schiffer_Ansh/scratchpad/plane-wave-wall-momentum-tensors.md)

If \(\kappa>0\) everywhere, the size of the defect has a measured lower bound. Integration by parts gives
\[
  I=\frac12\int_\Gamma\frac{D}{\kappa^2}(v\cdot\nu)^2\,d\ell,
  \qquad
  \int_\Gamma\frac{|D|}{\kappa^2}\,d\ell\ge4I .
\]
Indeed \(D/\kappa^2=-(J/\kappa)_\ell\) has integral zero, so one can subtract \(1/2\) from the squared normal factor. The defect takes both signs.

Even a fixed nonsingular real linear change \(M\) of the two quadratures cannot restore scalar reflection. A relation \(u(-s,\theta)\wedge M u(s,\theta)=0\) on an open collar patch continues analytically to the wall and gives \(q\wedge Mq=0\). The directions of the nonzero \(q\)'s take infinitely many values on every wall interval. Otherwise on some subinterval a nonzero real quadrature would have zero Cauchy data, contrary to its standing incident part and the decay of its scattered part at infinity. A two-by-two real matrix with infinitely many real eigendirections is scalar, already excluded.

## Kelvin reflection at a sphere in every dimension

For a spherical wall of radius \(a\) in \(\mathbb R^n\), use \(r=ae^s\). Kelvin reflection exchanges \(s\) and \(-s\). The vector of physical quadratures times the positive factor \(e^{(n-2)s/2}\) satisfies
\[
 u_{ss}+\Delta_{S^{n-1}}u+\big(k^2a^2e^{2s}-(n-2)^2/4\big)u=0 .
\]
The two factors at opposite parameters have product one, so the reflected determinant is unchanged by this rescaling. Here \(V_1=2k^2a^2\) is constant and the same Taylor recurrence replaces two angular derivatives with the sphere Laplacian. With \(p(\omega)=\partial_rU(a\omega)\) and \(j=\operatorname{Im}(\bar p\nabla_Sp)\) on the unit sphere it gives
\[
 \operatorname{Im}\big(\overline{U(ae^s\omega)}U(ae^{-s}\omega)\big)
    =-\frac{k^2a^4}{45}\operatorname{div}_S j(\omega)\,s^7+O(s^9).
\]
Indeed \(q=ap\) in complex notation and \(q\wedge\Delta_S q=a^2\operatorname{div}_S j\). For \(v\perp d\) put \(g(\omega)=v\cdot\omega\). The strictly positive outward flux of the outgoing field \(\partial_vU\) is
\[
 I=a^{n-2}\int_{S^{n-1}}g\nabla_S g\cdot j
   =-\tfrac12a^{n-2}\int_{S^{n-1}}g^2\operatorname{div}_S j .
\]
The normal-normal derivative contributes only a real multiple of \(|p|^2\) to the boundary pairing. The mixed derivatives supply the tangential gradient of \(p\). Hence \(\operatorname{div}_S j\) is a nonzero analytic function and the two quadratures fail scalar Kelvin reflection on every open collar patch. Again \(\int_S|\operatorname{div}_S j|\ge4a^{2-n}I\) by subtracting \(1/2\) from \(g^2\).

## The remaining two-wall problem

If two strictly nested planar Jordan solids with initially only \(C^2\) walls match, the smaller obstacle's physical field is analytic across the entire outer wall. The outer wall is automatically analytic. At a zero of a nonzero real quadrature its leading homogeneous polynomial is harmonic and has distinct real tangent lines. In a real blowup each line gives one analytic branch by the implicit function theorem. A regular \(C^1\) zero arc follows the branch with its own tangent. Thus the seventh-order obstruction applies to the outer wall of every such hypothetical pair.

The calculation rules out a pointwise reflection of its two phases even after allowing a real amplitude correction. In particular any test that assumes repeated conformal reflections transport the projective phase across the two walls fails already on a single analytic wall. The homogeneous Dirichlet condition on the second wall supplies a shell eigenfunction condition and does not itself imply such a reflection law. The unrestricted nested case remains open. [Planar nodal branches at a real point](rational-interior-wall-source-balance.md) · [Shell conormal test at arbitrary multiplicity](outer-dtn-at-a-shell-doublet.md) · [The accessible complex wall can stay in a compact collar](../Schiffer_Ansh/scratchpad/joint-exterior-winding.md)
