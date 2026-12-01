# A positive spectral measure for the forward charge of two calibrated walls

Let \(K\Subset D\) be bounded sound-soft solids with smooth walls, connected exteriors and connected shell \(C=D^\circ\setminus K\). Write \(\nu_K,\nu_D\) for the normals out of the respective materials. Fix the actual incident direction \(d\) and wavenumber \(k>0\). For a Dirichlet eigenvalue \(\lambda\) of the shell, choose a real \(L^2(C)\)-orthonormal basis \(\phi_j\) of its whole eigenspace. Define
\[
 S_\lambda(d)=\sum_j\left|\int_{\partial K}
 e^{-i\sqrt\lambda d\cdot x}\partial_{\nu_K}\phi_j\,dS\right|^2 .
 \tag{1}
\]
Use zero for an absent eigenvalue. A match requires **a strictly positive residue \(S_{k^2}(d)\)**, however large the shell multiplicity. This residue can be bounded by real maximum-principle solves on a pair of known guards around a proposed inner obstacle. No physical frequency derivative or second illumination is needed.

Indeed write \(p=e^{ikd\cdot x}\), and let \(q_D\) be the exterior conormal of the actual Dirichlet total for the outer candidate. The calibrated forward charge is \(Q=\int_{\partial D}\bar p q_D\). Green's formula with the incident plane identifies this with the corresponding inner integral if the pair matches. Equivalently \(Q\) is the known nonzero constant multiple of the forward far coefficient from the ordinary outgoing single layer. In the usual normalization \(\Im Q=-k\|F\|_2^2<0\), by conservation of flux and nontransparency of a nonvanishing incident plane on a sound-soft wall. The matching total restricted to \(C\) is a complex shell eigenfunction \(U\). By (1),
\[
                0<|Q|^2\le S_{k^2}(d)\|U\|_{L^2(C)}^2 .             \tag{2}
\]
For a trial inner solid star-shaped about \(o\), the shell Dirichlet Rellich identity for dilation gives the directly calibrated test
\[
  2k^2|Q|^2\le S_{k^2}(d)
    \int_{\partial D}((x-o)\cdot\nu_D)|q_D|^2\,dS .                 \tag{3}
\]
Indeed the shell integral on the right of the Rellich identity also contains the term \(-\int_{\partial K}((x-o)\cdot\nu_K)|\partial_{\nu_K}U|^2\), which is nonpositive. A guard version below also handles inner shapes without a sign condition. [Physical forward charge](48-projective-data.md) · [Full outer layer test for a fixed pair](../finite-list-interior-layer-test.md)

## The gauged condenser

Let \(c\) be harmonic in \(C\), one on the inner boundary and zero on the outer boundary. Put \(H=H^1_0(C;\mathbb C)\), with the Dirichlet energy inner product linear in the first argument. Define \(g\in H\) and \(T:H\to H\) by
\[
 (u,g)_H=\int_C u\partial_d c,\qquad (Tu,h)_H=i\int_C (\partial_d u)\bar h.
\]
The operator \(T\) is self-adjoint by integration by parts and compact by the compact inclusion \(H\to L^2\) and its adjoint. Its kernel is trivial since the zero extension of a kernel vector has distributional derivative zero along \(d\) and bounded support. For each eigenvalue \(\lambda\) of the ordinary shell, the \(T\)-eigenspace at \(1/(2\sqrt\lambda)\) has the orthonormal basis
\[
        (2\lambda)^{-1/2}e^{-i\sqrt\lambda d\cdot x}\phi_j(x).
\]
This follows by conjugating the equation \(-\Delta v=2it\partial_d v\) by \(e^{itd\cdot x}\) at \(t=\sqrt\lambda\). The converse exhausts the positive eigenvalues. Conjugation gives the negative partners. For normalization, \(\int\partial_d\phi_j\,\phi_l=0\) on a common eigenspace, by testing the Dirichlet commutator \([-\Delta,d\cdot x]=-2\partial_d\) against \(\phi_l\).

For \(v=e^{-itd\cdot x}\phi_j\), integrate the gauged equation against \(c\). Harmonicity gives \(\int\nabla c\cdot\nabla v=0\), and the outward normal of the shell on its inner wall is \(-\nu_K\). Thus the integral in (1) is \(-2it(v,g)_H\). The positive spectral projection of \(g\) at \(1/(2\sqrt\lambda)\) consequently has squared norm \(S_\lambda(d)/(8\lambda^2)\). The real \(g\) has the same mass on its negative partner. Completeness gives the sum rule
\[
                   \sum_{\lambda>0}\frac{S_\lambda(d)}{\lambda^2}
                         =4\|g\|_H^2.                                \tag{4}
\]
In particular the sum is finite. The right side is at most \(4\int_C|c-\bar c_C|^2\le |C|\), where \(\bar c_C\) denotes the shell average, by testing against \(u\in H\), integrating by parts and using \(0\le c\le1\).

For \(s>0\), solve the real Dirichlet problem
\[
 (\Delta-2\sqrt{s}\,\partial_d)h_s=0,\qquad
 h_s|_{\partial K}=1,\quad h_s|_{\partial D}=0 .
\]
Let \(Y(s)=\int_{\partial K}\partial_{\nu_C}h_s\), where \(\nu_C=-\nu_K\) there, and put \(Y(0)=\int_C|\nabla c|^2\). Define \(M(s)=(Y(s)-Y(0))/s\). Then
\[
 M(s)=\sum_{\lambda>0}\frac{S_\lambda(d)}{\lambda(\lambda+s)}
     =\int_{[0,L]}\frac{d\mu(x)}{1+s x},
 \qquad \mu=\sum_\lambda \frac{S_\lambda(d)}{\lambda^2}\delta_{1/\lambda},
 \quad L\ge1/\lambda_1(C).                                          \tag{5}
\]
To verify this, put \(z=i\sqrt{s}\) and \(w=h_s-c\). The weak equation reads \((I-2zT)w=2izg\). Green's identity gives \(Y(s)=Y(0)+2iz(w,g)_H\), using \(\int c\partial_d c=0\) because its constant traces are on closed walls. Insert the spectral resolution and combine the two signs of each eigenvalue. This gives (5) and shows that the meromorphic continuation of \(Y(-\zeta)\) has residue \(S_\lambda(d)\) at \(\zeta=\lambda\) whenever that residue is nonzero. A single positive-parameter solve gives \(S_{k^2}(d)\le k^2(k^2+s)M(s)\).

## Finite positive-parameter tests with guard walls

Fix \(D\), enclose the unknown \(K\) between smooth trial guards \(K_-\subseteq K\subseteq K_+\Subset D\), and use subscripts for the two endpoint condensers. For \(s\ge0\), comparison gives \(h_{s,-}\le h_s\le h_{s,+}\) on the appropriate common fluid. All have zero outer trace. The sum of inner and outer outward fluxes is \(2\sqrt{s}\int_C\partial_d h_s=0\), by their constant boundary values. Thus \(Y_-(s)\le Y(s)\le Y_+(s)\) from the outer normal derivative. In particular
\[
 \frac{Y_-(s)-Y_+(0)}s\ \le M(s)\le\ \frac{Y_+(s)-Y_-(0)}s .       \tag{6}
\]
Use \(L\ge1/\lambda_1(D^\circ\setminus K_-)\). For any real finite sum \(r(x)=\sum b_i/(1+s_i x)\), \(s_i>0\), satisfying \(r\ge0\) on \([0,L]\) and \(r(1/k^2)\ge1\), one has
\[
            S_{k^2}(d)\le k^4\sum_i b_i M(s_i)                      \tag{7}
\]
when \(1/k^2\in[0,L]\). Otherwise the eigenvalue is absent. In (7) each signed term can use the proper endpoint of (6). The conditions on \(r\) are univariate polynomial inequalities after clearing positive denominators.

At coincident guards the infimum of these upper bounds is the exact residue. The linear span of the displayed resolvents is uniformly dense on the compact interval. Its closure contains constants by \(s\downarrow0\), separates points, and is an algebra by partial fractions and by uniform approximation for repeated poles. Continuous nonnegative bumps equal to one at \(1/k^2\), supported on shrinking neighborhoods, integrate to its atomic mass in the limit. Uniformly approximate each bump and correct any deficit by a small positive multiple of \(1/(1+x)\). This supplies the required finite majorants, including when the true residue is zero. The positivity in (5) is a property of an auxiliary boundary-value problem of the single fixed pair. The charge density \(\bar p\,\partial_\nu U\) at a physical wall can have varying complex phase.

There is also a computable replacement for the dilation bound in (3). Let \(K_0\) be a fixed smooth reference between the guards with connected shell. Write \(R_-,R_0,R_+,R_K\) for the inverses of \(1-\Delta\) on their respective Dirichlet shells, extended by zero on the solid in \(L^2(D)\). These positive compact operators obey \(R_+\le R_K,R_0\le R_-\) in form order. Hence \(\|R_K-R_0\|\le\|R_--R_+\|\). Put \(t=(1+k^2)^{-1}\). If \(t\) is absent from \(\sigma(R_0)\), a norm bound smaller than its spectral distance excludes all matching fillings. Otherwise let \(P\) be its spectral projection and \(\delta=\operatorname{dist}(t,\sigma(R_0)\setminus\{t\})>0\). For every actual matching \(U\), extended by zero in \(K\),
\[
 \|(I-P)U\|_2\le\eta\|U\|_2,\qquad \eta=\|R_--R_+\|/\delta.
\]
Choose smooth test functions \(h_j\) supported in a fixed outer collar, up to its boundary, such that \(Bv=(\int_D v\overline{(-\Delta-k^2)h_j})_j\) is injective on \(P L^2(D)\). Such a choice exists since for these eigenfunctions the integrals equal the pairings of their outer conormals with \(h_j|_{\partial D}\), and boundary Cauchy uniqueness separates that finite-dimensional space. Let \(\sigma>0\) be the smallest singular value of this restriction. If \(\eta<1\) and \(b=\sigma\sqrt{1-\eta^2}-\|B\|\eta>0\), then
\[
 \|U\|_2\le b^{-1}\left(\sum_j\left|\int_{\partial D}
               q_D\bar h_j\right|^2\right)^{1/2}.                    \tag{8}
\]
Indeed \(BU=BP U+B(I-P)U\), and integration by parts in the fluid identifies \(BU\) with the displayed physical traces. Substitution in (2) gives a finite guard test without a star-shapedness or component-count condition on \(K\).

For smooth guards approaching a smooth reference by inward and outward parallel offsets, the endpoint norms \(\|R_--R_+\|\) tend to zero. Variational minimization on their nested form spaces gives strong convergence to \(R_0\), since the increasing smooth shell interiors exhaust the reference and the decreasing spaces intersect in its zero-trace space. Compactness of the bounded zero-extended images in \(H^1_0(D)\) as subsets of \(L^2(D)\) upgrades strong convergence to norm convergence using self-adjointness. For each fixed \(s_i\), the endpoint \(Y_\pm(s_i)\) converge to the reference value by smooth domain perturbation, or by transferring the uniformly elliptic Dirichlet problems to the reference under diffeomorphisms converging to the identity in \(C^2\). Thus any reference with \(S_{k^2}(d)=0\) admits two separated guards and a finite certificate rejecting every intervening smooth filling. First choose the outer moments in (8), then a sufficiently small bound (7) at the reference, and then bring the guards sufficiently close to preserve the strict inequalities. Earlier heat-kernel guards apply to any fixed mismatch using the full continued wave. Here the witness at a shell pole uses its scalar forward residue and finitely many conormal moments from the same physical experiment. [Heat-kernel guards](46-heat-layer.md)

## Arbitrarily high multiplicity, including a small nonzero residue

In three dimensions take concentric spheres of radii \(a,b\). For any angular degree \(l\ge1\), choose \(ka,kb\) to be successive sufficiently large positive zeros of the spherical Bessel function \(j_l\). Their spacing tends to \(\pi\), so \(b-a<2\pi/k\). After multiplication by \(r\), the radial Dirichlet operator in sector \(h\) is \(-\partial_r^2+h(h+1)/r^2\). Its first eigenvalue strictly increases with \(h\). In degree \(l\) the mode \(j_l(kr)\) has no intervening zero, hence is the first radial mode. Every second radial eigenvalue is at least \((2\pi/(b-a))^2>k^2\). Thus the entire resonant eigenspace is exactly degree \(l\), of dimension \(2l+1\). Its inner conormal is a fixed nonzero scalar times a spherical harmonic of that degree. The plane expansion shows all forward pairings in (1) vanish because \(j_l(ka)=0\), for every direction \(d\). The calibrated forward-amplitude obstruction excludes the pair. [Bessel zeros and their spacing](https://dlmf.nist.gov/10.21.vi) · [Plane-wave expansion](https://dlmf.nist.gov/10.60.E7)

Vary \(a\) slightly and take \(b\) to be the first larger zero of the degree-\(l\) real radial solution at \(k\) vanishing at the new \(a\). Simplicity and continuous dependence of the ODE give nearby \(b\), and the same argument preserves the exact multiplicity \(2l+1\). At \(j_l(ka)\ne0\) the residue is strictly positive by the same plane expansion and the nonvanishing diagonal of the spherical harmonic projection kernel. It tends to zero by continuous dependence of the normalized radial modes. The native outer conormal and its forward charge depend continuously on \(b\), by smooth rescaling of the exterior problem, and the limiting \(Q\) is nonzero. Consequently (3) still excludes these pairs for all sufficiently small perturbations. Rotational symmetry gives the same strict inequality at every \(d\).

For a general fixed pair, a nonzero residue of sufficient size is compatible with (2). The argument gives no bound forcing that residue below the value required by the native conormal moments of every pair. The auxiliary maximum principle therefore supplies a calibrated exclusion and a sharp scalar residue test, while the possibility of a general pair realizing the same physical column remains open.
