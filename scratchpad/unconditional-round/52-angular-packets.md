# Two nearly linear spectral values forced by a returning plane wave

Fix a wavenumber \(k_0>0\) and two distinct bounded sound-soft obstacles \(K,D\) with one-sided \(C^2\) boundaries and connected exteriors, in dimension \(n\ge2\). Use the free-identity unitary scattering matrices on \(H=L^2(S^{n-1})\), with incident angular density in the plane-wave convention. Write \(A=S_D-S_K\), \(N=\ker_H A\), \(h=\dim N\), and \(p=n-1\). The dimension is finite by restriction to a geometric discrepancy chamber. Let \(Q_Kg=\partial_\nu U_K(g)|_{\partial K}\) be the pressure of the total field produced by \(g\), and \(T=Q_K^*Q_K\). All these operators are evaluated at \(k_0\). [Restriction and time reversal](22-relative-angular-cost.md)

## A fixed-frequency test for an arbitrary pair

Write \(b_j(t)\) for the positive eigenvalues of the compact selfadjoint operator
\[
                  tT-A^*A, \qquad t>0,
\]
in decreasing order, counting multiplicity and appending zeros if needed. The scalar \(t\) is a numerical weight. If the far fields agree for one prescribed traveling plane, then for all sufficiently small \(t\),
\[
 b_{h+2}(t)\ \ge\ c\,t\left(\frac{\log\log(1/t)}{\log(1/t)}\right)^p,
 \qquad b_{h+1}(t)=o(t).                                      \tag{1}
\]
Here and below constants can depend on the actual pair and \(k_0\). The first \(h\) eigenvalues are of order \(t\) when \(h>0\). In particular, a plane coincidence forces two additional positive eigenvalues whose ratios to \(t\) tend to zero, yet both dominate \(t^{1+\epsilon}\) for every \(\epsilon>0\).

**A sufficient exclusion.** Suppose on \(N^\perp\) the form inequality \(T\le C|A|^\gamma\) holds for some \(0<\gamma<2\), with \(|A|=(A^*A)^{1/2}\). The spectral theorem and min-max give
\[
 b_{h+1}(t)\le\sup_{s\ge0}(Ct s^\gamma-s^2)
                =O(t^{2/(2-\gamma)}).
\]
This excludes a coincident plane in every direction, at arbitrary multiplicity and without an inclusion assumption. More generally (1) itself gives the necessary scale in the absence of a power inequality. The calculation uses both candidate scattering operators and either chosen candidate's native pressure map.

**Angular approximation.** At a coincidence, the distributional kernel of \(A\) contains
\[
  m_+=\delta_d,\qquad m_-=JS_K\delta_d=\delta_{-d}+f,
  \qquad Jg(\omega)=\overline{g(-\omega)},\quad f\in C^\infty(S^{n-1}).
\]
They are independent modulo \(N\) by their distinct point masses. The second identity uses time reversal of each physical total. Put \(W=N+\operatorname{span}\{m_+,m_-\}\), choose an orthonormal basis of \(N\) followed by these two vectors, and write \(|z|\) for the Euclidean norm of coefficients of \(w\in W\). Form \(w_L\in H\) by replacing each point mass by its orthogonal spherical harmonic projection through degree \(L\), retaining every regular summand. The diagonal of this rotation-invariant reproducing kernel is its rank divided by the area of the sphere. Thus
\[
 \|w_L\|\le C(1+L)^{p/2}|z|,\qquad
 \|A w_L\|+\|Q_K(w_L-w)\|\le C\eta_L |z|,\qquad
 \eta_L=(C_0/L)^L.                                             \tag{2}
\]
To see the factorial estimate, subtract the degree-\(L\) Taylor polynomial in \(ik_0\omega\cdot x\) of the incident exponential. Its remainder on any fixed ball, including a fixed number of spatial derivatives, is bounded by a polynomial in \(L\) times \(C_1^L/L!\). Evaluating the projected remainder at the atom costs at most \(O((1+L)^{p/2})\) by the same diagonal bound. The direct Dirichlet solution, boundary pressure and far field are bounded maps of sufficiently smooth incident traces on the fixed walls. Enlarging \(C_0\) absorbs the polynomial factors. This argument uses only spatially smooth incident traces on the fixed \(C^2\) walls. Also \(w_L\to w\) in a fixed negative angular Sobolev norm, uniformly on \(|z|\le1\).

The pressure map \(Q_K\) is injective on \(W\). Zero pressure and the zero Dirichlet value give zero exterior total by Cauchy uniqueness. The entire incident Herglotz wave would be outgoing, hence zero, forcing its angular distribution to vanish. Finite dimension now gives \(\|Q_Kw\|\ge c_0|z|\); for large \(L\), (2) gives \(\|Q_Kw_L\|\ge c_0|z|/2\). Choose
\[
 L=\left\lceil 3\log(1/t)/\log\log(1/t)\right\rceil .         \tag{3}
\]
On the resulting \((h+2)\)-dimensional subspace, \(t\|Q_Kw_L\|^2-\|Aw_L\|^2\ge ct|z|^2\). Division by the first bound in (2) and min-max give the lower estimate in (1). Using \(N\) alone yields an order-\(t\) lower bound for the first \(h\) values, and \(t\|T\|\) bounds them all above.

For the small upper estimate it suffices to take the supremum on unit vectors in \(N^\perp\) by min-max. A sequence there having positive form as \(t\downarrow0\) satisfies \(\|Av\|\to0\), so every weak cluster point belongs to \(N\cap N^\perp=0\). Compactness of the incident-to-pressure map gives \(\|Q_Kv\|\to0\). Its compactness follows, for example, from uniform compact convergence of bounded Herglotz families with every fixed number of spatial derivatives and boundedness of the direct solution map. This proves \(b_{h+1}(t)=o(t)\).

**Check at a regular resonance.** For concentric planar disks of radii \(0<a<b\), choose the inner disk for \(Q_K\). The operators are diagonal in the Fourier basis. At order \(m\to+\infty\), up to fixed positive multiplicative constants their magnitudes are
\[
 T_m\asymp\frac{(k_0a/2)^{2m}}{((m-1)!)^2},\qquad
 |A_m|\asymp\frac{(k_0b/2)^{2m}}{m!(m-1)!}.
\]
The first estimate follows from the Bessel Wronskian giving pressure proportional to \(1/H_m^{(1)}(k_0a)\). In the second, the outer disk dominates the difference of the two \(J_m/H_m^{(1)}\) coefficients. The same formulas hold with \(|m|\) for negative orders. Hence \(T_m/|A_m|=O(m(a/b)^{2m})\) for positive large \(m\). After discarding the finite regular kernel, the form inequality holds with \(\gamma=1\), giving \(b_{h+1}=O(t^2)\) even at a shared partial-wave resonance. [Disk coefficients and equal-dipole example](../../numerics/finite_list_disks.py)

## The same rate for actual relative eigenphases of a strictly nested pair

Suppose now \(K\Subset D\) and put \(V(k)=S_K(k)^*S_D(k)\). Choose a small circle about \(1\) that separates the essential point from every upper-half-plane eigenvalue of \(V(k_0)\), all eigenvalues of nonpositive real part, and any other eigenvalues outside the circle. Such a circle exists because there are only finitely many counterclockwise-side eigenvalues at a fixed frequency for this ordered pair. For \(k=k_0-t\) list in decreasing order the **positive** imaginary parts \(s_j(t)\) of eigenvalues inside this fixed circle, appending zeros as above. Then a one-plane coincidence implies
\[
 s_{h+2}(t)\ge c\,t\left(\frac{\log\log(1/t)}{\log(1/t)}\right)^p,
 \qquad s_{h+1}(t)=o(t).                                      \tag{4}
\]
The first \(h\) values again have order \(t\). Each of these eigenvalues tends to \(1\), and its angle is asymptotic to its imaginary part. This concerns a fixed pair of physical obstacles. The wavenumber variation in (4) is separate from the entirely fixed-frequency test (1). [Relative phase sum and finiteness](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md) · [Classical inside–outside duality for a single planar obstacle](https://arxiv.org/abs/chao-dyn/9405001)

Write \(H(k)=\operatorname{Im} V(k)=(V(k)-V(k)^*)/(2i)\). On \(W\) the frequency derivative has the crossing form
\[
 -\langle H'(k_0)w,w\rangle
       =c_{n,k_0}\int_{D\setminus\overline K}|U_K(w)|^2\,dx,
       \qquad c_{n,k_0}>0.                                     \tag{5}
\]
Indeed, differentiate each physical total at fixed incoming density and subtract the two outer Green fluxes for the differentiated and undifferentiated total, in the order \(D-K\). The fixed-wall boundary terms vanish. Since the totals agree outside \(D\), the volume difference is \(+2k_0\) times the shell mass. On the outer sphere the difference of the differentiated fields is outgoing with amplitude proportional to \((S_D'-S_K')w\). Its flux with the common total is \(2ik_0\) times the pairing of this amplitude with the common outgoing amplitude, using the inner product linear in its first argument. The radial normalization contributes a positive squared modulus. Unitarity gives \(V'w=S_K^*(S_D'-S_K')w\) on returning inputs, proving the negative sign in (5). For angular distributions, compute on a fixed enclosing sphere: the incoming and outgoing spherical harmonic Wronskians give the same flux pairing, first by truncating the angular channels of the common total. The purely outgoing differentiated difference has smooth far amplitude and the pairing converges against the distributional outgoing amplitude of the common total. The partial sums of the physical traces on this fixed sphere converge in the Green pairing by spatial smoothness. The shell Gram matrix is strictly positive on \(W\) by unique continuation and injectivity of the incident representation. [Plane-wave frequency flux identity](../../Schiffer_Ansh/scratchpad/stress.md)

Let \(P(t)\) project onto the finite collection of eigenchannels of \(V(k_0-t)\) outside the circle. The Riesz projection is orthogonal and varies in norm by \(O(t)\). Since \(V(k_0)-I=S_K^*A\), the spectral theorem and (2) give \(\|P(0)w_L\|+\|H(k_0)w_L\|\le C\eta_L |z|\). Furthermore \(H'(k_0)\) has a smooth two-angle kernel, so its forms on \(w_L\) converge to those on \(w\), uniformly on \(|z|\le1\). Norm analyticity of the direct scattering problem gives a Taylor remainder \(O(t^2)\) for \(H(k_0-t)\). Put \(L=L(t)\) from (3). The constant Taylor term costs at most \(C\eta_L L^{p/2}|z|^2\), and the remainder costs \(Ct^2 L^p|z|^2\). Removing \(P(t)w_L\) costs at most \(C(\eta_L+tL^{p/2})^2|z|^2\) in the quadratic form because the projection commutes with \(H\). All are \(o(t)|z|^2\). Thus (5) leaves a positive \(ct|z|^2\) on the projected packet space; min-max gives the first bound in (4). On \(N\), the same proof has uniformly bounded packet norm and gives the order-\(t\) lower bound.

For the upper estimate identify \((I-P(t))H\) with \((I-P(0))H\) by a norm-analytic unitary transport (the polar unitary of \(P(t)P(0)+(I-P(t))(I-P(0))\) suffices). The transported imaginary part has expansion \(B_0+tC+O(t^2)\), with \(B_0\le0\), \(\ker B_0=N\), and \(C\) compact by norm differentiability of compact operators. Test again in \(N^\perp\) in this transported space. A sequence of positive unit tests must satisfy \(\|(-B_0)^{1/2}v\|\to0\), hence converges weakly to zero. Its compact derivative contribution is \(t\,o(1)\); min-max proves the second bound. Norm continuity and \(B_0\le0\) also bound all positive values by \(O(t)\).

The existing shell index identifies the multiplicity of a shell resonance through the total phase. Estimate (4) constrains how quickly two further phases can approach the essential point if that resonance carries a traveling plane. Neither estimate rules out every admissible physical pair: establishing a uniform power bound, or a different contradiction for the remaining spectra, is open here.
