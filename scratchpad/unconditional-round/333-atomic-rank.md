# Every physical plane column admits a strictly positive reciprocal comparison

Fix any nonempty bounded sound-soft native obstacle in dimension \(n\ge2\), a frequency \(k>0\), and a traveling plane with direction \(d\). Use its actual scattering matrix \(S=I+F\) in the free-identity normalization on the probability direction sphere. Assume the usual unitary reciprocity and analytic angular smoothing of \(F\). Let \(g=\delta_d\), and let \(p=Fg\) be the measured column. For every \(\eta>0\) there is a distinct **abstract** reciprocal unitary endpoint \(S_1\), joined to \(S_0=S\) by an analytic path, for which all the following statements hold.

1. The common incident distributions are exactly
   \[
   \ker_{\mathcal D'}(S_1-S)=
   V=\operatorname{span}_{\mathbb C}\{\delta_d,\delta_{-d}+Jp\},
   \qquad Jh(\omega)=\overline{h(-\omega)} .
   \]
   Thus the first column is exactly \(p\), its atomic and smooth parts are preserved under reversal, and there are no nonzero \(L^2\) returns. The two distinct atoms and the nonzero smooth tail imply that \(d\) is the only matching pure direction.
2. The clockwise generator \(B_t=iS_t^*\dot S_t\) has a strictly positive quadratic form on **every** nonzero angular distribution at every \(0\le t\le1\). The continuous clockwise phase of \(\det(S^*S_t)\) increases by exactly three full turns plus the sum of the small endpoint eigenangles. Any prescribed integer \(r\ge2\) can replace three.
3. For the whole traveling-plane column along this path, write \(p_t=(S_t-I)g\) and \(a_t=\langle g,B_tg\rangle\), with the first slot conjugate-linear. Then
   \[
     2\pi < \int_0^1\frac{\|\dot p_t\|_2^2}{a_t}\,dt
       \ \le\ \int_0^1\|B_t\|\,dt < 2\pi+\eta .
   \]
   The endpoint can simultaneously be made arbitrarily close to the native in every fixed finite list of smooth-kernel seminorms.

This applies to **every attainable** \(p\) and keeps the full native matrix. It tests deductions from atomic rank, reversal, phase monotonicity and the cost of one discrepancy chamber. Realization of the second endpoint by an obstacle would require an additional spatial argument. Previously the exact two-dimensional return space was obtained for a physical disk and an abstract endpoint. Actual obstacles can also pass finite moment or Sobolev jump tests with other illuminations. [Disk completion](../../Schiffer_Ansh/scratchpad/reversed-column.md) · [Opposite-atom costs](18-opposite-atoms.md) · [Critical angular indices](331-incoming-trace.md) · [One-column speed](327-nested-column.md) · [Chamber winding](319-incoming-channel.md)

## Prescribing the exact distributional kernel

The antiunitary involution \(L=JS\) acts continuously on smooth functions and distributions. It interchanges \(g\) and \(Lg=\delta_{-d}+Jp\). The space \(V\) is \(L\)-invariant and \(V\cap L^2=0\), by its two different atoms. The measured tail \(p\) is nonzero because the incident plane cannot meet a nonempty sound-soft wall on its own. These facts also give the asserted uniqueness of the matching pure direction in \(V\). [Reversal and wall trace](320-agreement-jet.md)

We first construct a positive analytic smoothing \(H\) with \(HL=LH\), for which the extended form on distributions vanishes exactly on \(V\). Let \(\mathcal P\) denote the spherical polynomials and let \(\mathcal P_0\) be the polynomials annihilating \(V\) under the smooth-test pairing. The subspace \(\mathcal P_0\) is dense in the smooth annihilator \(V^\perp\) in the smooth topology. Indeed spherical harmonic truncations approximate every smooth function in that topology. The two independent distributions defining \(V\) have independent restrictions to \(\mathcal P\) by this density. Two fixed polynomials can therefore cancel both moments of every approximant, with correction tending to zero. In particular the distributions annihilated by all of \(\mathcal P_0\) are precisely \(V\).

Take a countable polynomial basis \((\phi_j)\) of \(\mathcal P_0\) and put
\[
 H=\sum_j c_j\big(|\phi_j\rangle\langle\phi_j|
                   +|L\phi_j\rangle\langle L\phi_j|\big),\qquad c_j>0 .
\]
The second summands also annihilate \(V\). Positive summable weights may be chosen to give a jointly analytic kernel and positive finite trace. For example, bound each pair of kernels on a compact exhaustion of a common complex neighborhood of the real sphere, taking \(c_j\) small enough that its first \(j\) bounds are at most \(2^{-j}\). Each \(L\phi_j\) is analytic there since the correction to \(S\) is an analytic kernel. The sum then converges smoothly on the real sphere and in trace norm. Pairing the series with \(v\) in both angular variables gives a sum of squared absolute values even for distributions. It is zero exactly for \(v\in V\). Conjugation by \(L\) exchanges the two rank-one terms. In particular \(H\) is strictly positive on nonzero \(L^2\) inputs.

If the native correction extends to the complex direction quadrics with compact-source bounds \(C(1+|z|+|w|)^M e^{b(|\Im z|+|\Im w|)}\), \(b>0\), the comparison also admits such bounds. Restricted polynomials have finite norm with any positive exponential weight on the quadric, since \(|z|^2=1+2|\Im z|^2\). Hence each \(\phi_j\) and \(L\phi_j\) satisfies the native one-variable bound, with an individual constant and fixed polynomial degree in the prefactor after absorbing the polynomial term into \(e^{b|\Im z|}\). Take the weights small enough also to sum those squared constants. Products through real angular variables preserve the two-variable bound, as does \(H Q H\) for bounded \(Q\) by Cauchy–Schwarz. This gives the same exponential type for the exponentials below, using \(e^{-i\tau H}-I=-i\tau H+H Q_\tau H\), and for their products. [Angular growth of a reciprocal completion](57-rigid-incidence.md)

## A strictly positive path with any prescribed number of turns

Choose \(r\ge2\). There is a rank-\(r\) orthogonal projection \(P\) onto smooth analytic functions with \(PL=LP\) whose restriction to \(V\) is injective. To see this, the \(L\)-real analytic tests \(\phi+L\phi\) and \(i(\phi-L\phi)\), \(\phi\in\mathcal P\), span a space over \(\mathbb C\) containing every polynomial. They separate \(V\). Their pairings on the real form of \(V\) are real, so two of these tests already separate its two real dimensions. Extend their real span to dimension \(r\) in that same space of analytic \(L\)-real tests. Its complex span defines \(P\). Write \(R=I-2P\), \(D_t=e^{-i\pi tP}\), \(H'=RHR\), and
\[
            W_t=D_t e^{-i\epsilon t H'}D_t,\qquad S_t=S W_t .
\]
We have \(LW_tL=W_t^*\), which gives reciprocity of \(S_t\) since \(JS_t=LW_t\) is an involution. The identity \(D_1=R\) gives \(W_1=e^{-i\epsilon H}\). Choose \(0<\epsilon\|H\|<\min(2\pi,\eta)\). Then the distributional kernel of \(W_1-I\) is exactly \(V\). Indeed \(Hv\) is smooth and \(W_1-I=q_\epsilon(H)H\), where \(q_\epsilon(\lambda)=(e^{-i\epsilon\lambda}-1)/\lambda\) including its continuous value at zero. This factor has a bounded \(L^2\) inverse on the spectrum of \(H\). The exponential expansion also proves convergence of the endpoint kernel to the native one in the asserted seminorms.

Put \(Z_t=e^{-i\epsilon tH'}\). The product rule gives
\[
 B_t=(Z_tD_t)^*\pi P(Z_tD_t)+D_t^*\epsilon H'D_t+\pi P .
\]
All three forms are nonnegative on distributions, by their smoothing factorizations. If the last vanishes on \(v\), then \(Pv=0\) and \(D_tv=Rv=v\). Vanishing of the middle form now implies \(v\in V\), so injectivity of \(P|_V\) gives \(v=0\). The same formula yields \(\|B_t\|\le2\pi+\epsilon\|H\|\), while \(\operatorname{tr}B_t=2\pi r+\epsilon\operatorname{tr}H\). The Fredholm determinant is explicitly
\[
            \det W_t=\exp[-it(2\pi r+\epsilon\operatorname{tr}H)] .
\]
All nonunit endpoint angles lie in \((0,2\pi)\) in the clockwise convention and sum to \(\epsilon\operatorname{tr}H\). In particular \(r=3\) attains the three complete turns used by the ground state and two pressure quadratures of one physical discrepancy. This identifies the determinant lift only. No physical shell spectrum is assigned to the comparison.

## Strict one-plane speed at a closed endpoint

Write \(u=Pg\ne0\), \(Q=I-P\). We may arrange \(v=QHu\ne0\). Indeed the smooth nonzero \(u\) is outside \(V\), hence some \(L\)-real analytic test \(\phi\) annihilates \(V\) and pairs nontrivially with \(u\). Use the real and imaginary \(L\)-parts of \(\mathcal P_0\) in the density argument above. Such a test can be taken outside \(\operatorname{Ran}P\) by adding a test from the infinite-dimensional annihilator if needed. Add a positive multiple of \(|\phi\rangle\langle\phi|\) to \(H\). All the previous properties persist, and at most one choice of multiple can leave \(QHu=0\). Fix \(H\) this way before choosing \(\epsilon\).

Let \(q_t=(W_t-I)g\), so \(p_t-p=S q_t\). When \(\epsilon=0\), \(q_t=(e^{-2\pi it}-1)u\). Differentiation at zero and \(Hg=0\) give
\[
      Q\,\partial_\epsilon q_t\big|_0
            = i t(1+e^{-i\pi t})v .
\]
Indeed \(R D_t g=g-(1+e^{-i\pi t})u\). After dividing the first-order transverse coefficient by the zeroth-order coefficient and removing the common factor \(i\), the ratio is \(t/(e^{-i\pi t}-1)\), with real part \(-t/2\) for \(0<t<1\). Thus the two columns at \(t=1/4,1/2\), relative to their initial column, are linearly independent for every sufficiently small \(\epsilon>0\). For example the determinant of their coordinates against \(u,v\) has a nonzero first derivative at zero, since \(u\perp v\).

Finally \(a_t=-\Im(\dot p_t(d)+\langle p_t,\dot p_t\rangle)>0\) by the distributional unitary flux identity. Since \(p_1=p_0\), integrating eliminates the point evaluation. Reparameterize by \(s=\int_0^t a_\tau\,d\tau/\int_0^1a_\tau\,d\tau\). The Fourier-series area inequality for this closed \(L^2\)-valued curve gives \(E=\int\|\dot p_t\|_2^2/a_t\,dt\ge2\pi\), with equality only on a single complex affine line. The two independent changes just proved give strictness. Finally \(\|\dot p_t\|_2^2=\|B_tg\|_2^2\le\|B_t\|a_t\) by positive-operator Cauchy–Schwarz, extended by smooth approximation of the atom. This proves the bounds in item 3. [Fourier identity with its equality case](327-nested-column.md)

An earlier positive reciprocal path connected the free matrix to a disk, with different endpoint plane columns, and allowed a large intermediate signal at one fixed winding. Here the endpoints have the same prescribed column, and the angular speed can be arbitrarily close to the closed-column threshold from above. The construction uses no additional measured direction. Realizing the second endpoint by a homogeneous sound-soft obstacle remains open. [Earlier disk path](167-disk-fill.md#limit-of-an-argument-using-scattering-phase-ordering-alone)
