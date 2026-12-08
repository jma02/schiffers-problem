# Two consecutive angular orders test a nested pair at any size

Let \(K\Subset W^\circ\) be two bounded sound-soft solids with smooth walls and connected exteriors in dimension \(n\ge2\). Assume the outer interior and the shell \(C=W^\circ\setminus K\) are connected. Fix \(k>0\), with no size bound, and let \(E\) be the complex Dirichlet eigenspace of \(C\) at \(k^2\), of dimension \(m\). The criteria below use the two proposed geometries. The scattering data they use come from the original incident plane alone.

Use probability measure on the incoming sphere, and the free-identity scattering convention \(S=I+F\). Write \(f=F_W\delta_d\) for the normalized scattered pattern of the outer obstacle for the prescribed plane. Translate coordinates so a ball about zero lies inside \(W^\circ\), and use unit incident phase at that origin. Translation entails the known rephasing of the outgoing pattern. Let \(Jg(\omega)=\overline{g(-\omega)}\). The incoming directions of a total field and its complex conjugate are \(g\) and \(JS_Wg\), respectively. For a matching plane they therefore give the two independent distributions \(\delta_d\) and \(\delta_{-d}+h\), with **known** \(h=Jf\). [Time reversal for distributions](../../Schiffer_Ansh/scratchpad/reversed-column.md)

## Recovering the incoming coefficients on one interior sphere

Choose real orthonormal spherical harmonics \(Y_{\ell s}\), \(1\le s\le h_\ell\), where \(h_\ell\) is the dimension at degree \(\ell\). For \(v\in E\) form the outgoing free single layer \(H_v=S^+_{\partial W}(\partial_\nu v)\) inside the outer solid, with the normal out of \(W\) and fundamental solution of \(-\Delta-k^2\). The interior-layer criterion says that \(H_v\) equals the prescribed plane on a ball exactly when \(v\) supplies its matching shell state. More generally, if \(H_v\) equals an entire Herglotz incident field there, the same jump proof glues \(v\) to this incident field minus the exterior layer, giving matched totals. These statements hold even if the filled outer solid is resonant. [Interior-layer criterion](../finite-list-interior-layer-test.md) · [Finite interior point tests](151-incidence.md)

Choose \(r>0\) so that \(\overline B_r\subset W^\circ\) and \(kr<1\). Define linear maps on the shell eigenspace by

\[
 (T_\ell v)_s=\frac{\int H_v(r\theta)Y_{\ell s}(\theta)\,d\sigma(\theta)}{\beta_\ell(kr)},
 \qquad \beta_\ell(z)=i^\ell\Gamma(n/2)(2/z)^{n/2-1}J_{\ell+n/2-1}(z).
\]

The denominator is nonzero for every order at this radius, by the alternating Bessel series. The plane-wave spherical expansion gives these precisely as the spherical coefficients of the incoming distribution whenever it exists. This normalization follows, for example, by expanding the exponential against each harmonic with the Funk–Hecke formula. Equivalently one can compute \(\beta_\ell\) as the scalar of the spherical integral operator with kernel \(e^{iz\theta\cdot\omega}\) on degree \(\ell\). For any incident distribution its Herglotz field is entire. If the sequence \(T_\ell v\) has polynomial growth, it defines a distribution on the sphere. Its entire Herglotz field has the same trace on \(\partial B_r\) as \(H_v\), and their regular spherical expansions give equality throughout \(B_r\). Thus

\[
 \ker_{\mathcal D'}(S_W^*S_K-I)\ \simeq
 \{v\in E:\ (T_\ell v)_{\ell\ge0}\text{ has polynomial growth}\}.
\]

In the forward direction restrict the matching total to the shell, and use the zero-extended exterior Green representation. In the converse direction use the interior-layer jump just described. The extension of \(S_W^*\) to distributions is the identity plus a smooth kernel. The layer-state map is injective by outgoing uniqueness and the normal jump, followed by Cauchy uniqueness on the shell. In particular the ordinary \(L^2\) kernel corresponds to \(\sum_\ell\|T_\ell v\|^2<\infty\). These identities distinguish the incoming atom from a regular scattering eigenchannel. [Earlier finite-measure quotient and residual](../../Schiffer_Ansh/scratchpad/soft-fixed-core-shell-modes.md)

## A common compression in every pair of adjacent harmonic degrees

Use any orthonormal basis on \(E\), and put

\[
 A_\ell=T_\ell^*T_\ell/h_\ell,\qquad B_j=(A_j+A_{j+1})/2.
\]

For the two known incoming distributions \(g_+=\delta_d\), \(g_-=\delta_{-d}+h\), form the \(h_\ell\)-by-2 matrix of coefficients \(D_\ell=[P_\ell g_+,P_\ell g_-]\), where \(P_\ell\) denotes the degree-\(\ell\) coefficient vector. Set \(R_\ell=D_\ell^*D_\ell/h_\ell\). If the pair matches, **one rank-two matrix \(X:\mathbb C^2\to E\)** satisfies

\[
                 X^*A_\ell X=R_\ell\qquad(\ell\ge0).                 \tag{1}
\]

Indeed take \(X\)'s columns to be the two shell totals described above. If they were dependent their incident distributions would be proportional, which is impossible since their atoms have different locations. Equation (1) follows by applying \(T_\ell\). With a real shell eigenbasis the second column of \(X\) is the complex conjugate of its first. In particular, for **any finite real coefficients** \(a_\ell\), the positive and negative indices of \(\sum a_\ell A_\ell\) must separately dominate those of \(\sum a_\ell R_\ell\). In a shell doublet both indices are equal for every such pencil. All degrees of \(h\) used in this test are measured in the single original far-field column. The tests can detect angular regularity even when the two shell eigenfunctions both pass the scalar frequency test.

There is also a version which dispenses with the phases of all measured coefficients. Put

\[
 \epsilon_j^2=\frac12\left(\frac{\|P_j f\|^2}{h_j}+\frac{\|P_{j+1} f\|^2}{h_{j+1}}\right).
\]

The addition formula gives \(\|P_\ell\delta_d\|^2=h_\ell\), and \(P_\ell\delta_{-d}=(-1)^\ell P_\ell\delta_d\). Thus, with the two weights \(1/(2h_j),1/(2h_{j+1})\), the two opposite bare atoms form an **exact orthonormal pair** at *every* \(j\), including zero. The perturbation of their second column has norm \(\epsilon_j\). For every \(j\) the same \(X\) therefore obeys

\[
       (1-\epsilon_j)_+^2 I\ \preceq\ X^*B_jX\ \preceq\ (1+\epsilon_j)^2 I.       \tag{2}
\]

In particular, whenever \(\epsilon_i,\epsilon_j<1\), define

\[
           a=\frac{(1-\epsilon_j)^2}{(1+\epsilon_i)^2},\qquad
           b=\frac{(1+\epsilon_j)^2}{(1-\epsilon_i)^2}.
\]

Both \(B_j-aB_i\) and \(bB_i-B_j\) must admit a nonnegative subspace of dimension at least two, and those bounds hold on the **same** two-plane, with \(B_i\) positive there. A matrix with at most one nonnegative eigenvalue in either test excludes the prescribed collision. Already a single block \(B_j\) of rank below two excludes it if \(\epsilon_j<1\). Bounds for \(\epsilon_i,\epsilon_j\) uniform over incident directions make the resulting veto independent of direction. The smooth angular kernel of \(F_W\) supplies superalgebraically decaying such bounds for a fixed outer wall.

At a shell doublet \(X\) is invertible. Thus the full even and odd subsequences of \(A_\ell\) must converge to two rank-one positive forms with different kernels. Indeed, for \(h=0\) the exact right side of (1) is the matrix with diagonal entries one and off-diagonal entries \((-1)^\ell\). The error for general \(h\) has norm at most \(2\sqrt2\,\|P_\ell h\|/\sqrt{h_\ell}+\|P_\ell h\|^2/h_\ell\). It tends to zero faster than any inverse power. The two limiting kernels in incoming coordinates are the distinct lines generated by \((1,-1)\) and \((1,1)\). Every consecutive average therefore converges superalgebraically to one positive definite form in shell coordinates. For larger multiplicity these conclusions apply to the compression onto \(X\mathbb C^2\).

For example, on two concentric balls each shell eigenspace at fixed \(k\) uses only finitely many angular degrees. The angular gradient term for degree \(\ell\) has Rayleigh quotient at least \(\ell(\ell+n-2)/b^2\) at outer radius \(b\). Spherical symmetry preserves each degree in both the outer conormal and its interior layer. Thus \(B_j=0\) in all sufficiently high bands, even for shells supporting an exact doublet or a higher multiplet. The original plane is excluded since \(\epsilon_j\to0\). Regular finite-mode illuminations can genuinely return on such walls. [Explicit two-disk Herglotz return](../../Schiffer_Ansh/scratchpad2/isolated-two-disk-herglotz-fiber.md)

For comparison, the number of \(L^2\) returning channels can also be recovered from the finite shell matrices. For \(G_N=\sum_{\ell\le N}T_\ell^*T_\ell\), the multiplicity equals the number of ordered ascending eigenvalues of \(G_N\) which stay bounded as \(N\to\infty\). The square-summable states give one inequality by min–max. Conversely, if the \(q\)-th eigenvalue stays bounded, take a subsequential limit in the Grassmannian of \(q\)-dimensional bottom subspaces. Every fixed \(G_N\) is bounded by that same constant on the limiting subspace by monotonicity. Letting \(N\to\infty\) gives \(q\) square-summable states. Weighting the summands by \((1+\ell(\ell+n-2))^{-s}\) similarly counts returning inputs in \(H^{-s}\).

## A necessary jump at the critical angular Sobolev index

Let \(\kappa(s)=\dim\ker_{H^{-s}(S^{n-1})}(S_W^*S_K-I)\) and \(s_*=(n-1)/2\). A match for even one plane forces

\[
                    \kappa(s_*+)-\kappa(s_*)\ \ge 2.                    \tag{3}
\]

Thus absence of this specific jump rules out **all** incident planes for the fixed pair, regardless of how many \(L^2\) illuminations return. The right limit exists since the spaces are nested inside a single finite-dimensional eigenspace. Formula (3) strengthens the count obtained by comparing only the \(L^2\) and distributional kernels.

The jump criterion itself also covers **crossing** distinct bounded \(C^2\) sound-soft obstacles with connected exteriors. Fix one nonempty bounded connected discrepancy of the pair, relabeling its owner if needed. Every matched distribution produces a smooth incident wave and the usual zero-trace Dirichlet eigenfunction on this same discrepancy. Restriction is injective: a zero restriction makes the native total vanish throughout its connected exterior, so the entire incident field is outgoing and hence zero, which forces its distribution to vanish. This gives the same finite-dimensional ambient space for all \(s\); the two incident distributions and their time reversal are unchanged. The one-interior-sphere formula for computing the spaces above uses the strictly nested geometry.

Indeed the squared degree-\(\ell\) norm of \(a\delta_d+b\delta_{-d}\) is \(h_\ell|a+(-1)^\ell b|^2\). For \(\ell\ge1\), \(h_\ell=2\) in two dimensions, and in higher dimensions it is asymptotic to \(2\ell^{n-2}/(n-2)!\). At \(s_*\) the norm sum has weight effectively proportional to \(1/\ell\). Every nonzero pair \(a,b\) gives divergence on at least one parity, while each atom belongs to \(H^{-s}\) at every \(s>s_*\). Adding the fixed smooth density \(bh\) preserves these assertions. The two matched states are therefore independent modulo the entire critical kernel, proving (3).

There is a finite-cutoff signature of this endpoint. With \(w_\ell=(1+\ell(\ell+n-2))^{-s_*}\), \(G_N^*=\sum_{\ell\le N}w_\ell T_\ell^*T_\ell\) (the superscript here denotes critical weight), and \(d_N=\sum_{\ell\le N}w_\ell h_\ell\), the same coordinate map satisfies

\[
                       X^*G_N^*X=d_N I+O(1),
            \qquad d_N=\frac{2}{(n-2)!}\log N+O(1).
\]

The opposite-atom cross term is the alternating sum of \(w_\ell h_\ell\), which differs from \(2/((n-2)!\ell)\) by \(O(\ell^{-2})\). Its partial sums are bounded. The smooth-density and mixed contributions are absolutely summable by the rapid angular decay of \(h\). For \(m=2\), this proves convergence of the critical matrix divided by \(d_N\) to a positive definite form and gives \(\kappa(s)=0\) for \(s\le s_*\), \(\kappa(s)=2\) for \(s>s_*\). For general multiplicity the estimate is on the indicated two-plane. The same argument at the critical index, after inserting the additional weight \(\log(2+\ell)^{-\alpha}\), requires at least two new independent returning states when passing from \(\alpha=1\) to any \(\alpha>1\).

One can count incidences and their angular orders separately by these jumps. In the plane, let \(a_t\) be the number of distinct **unoriented** incident axes with a matching direction at which the far-field difference and its first \(t\) angular derivatives vanish. The two orientations of one axis count only once. For every \(t=0,1,\ldots\),

\[
             2a_t\ \le\
             \kappa((1/2+t)+)-\kappa(1/2+t).
\]

Differentiate the delta incidence \(t\) times at each such direction. The resulting order-\(t\) point distribution is annihilated by the difference operator, since its output is the angular derivative of the column. Its time reverse gives the same nonzero order at the opposite point plus a smooth density. On the circle the Fourier coefficients of a \(t\)-th delta derivative have modulus proportional to \(|j|^t\). It belongs to every \(H^{-s}\) with \(s>1/2+t\) and fails at equality. A smooth cutoff isolating each support point is bounded on these Sobolev spaces, so the \(2a_t\) leading jets are independent modulo the critical kernel. This proves the bound for every finite collection of axes and hence for all of them. For \(t=0\) the analogous count by unoriented axes holds in every dimension by the same cutoff argument and (3). Thus a vanished jump at \(3/2\) certifies that every planar angular agreement is simple, even if the shell multiplicity alone allows angular tangencies. [Earlier count from the full discrepancy eigenspace](228-simple-agreement.md)

The exact trace identity and time reversal are prior ingredients. The new tests compare the *same two-dimensional compression* across angular orders, with a known opposite parity at each single order and a measured error on each adjacent pair. The interior Bessel inversion can be ill conditioned at high order. The proof supplies no universal bound for resolving it numerically. For a general nested pair the shell layers may meet every one of these inequalities. No argument here excludes a pure incoming atom in every such eigenspace, and harmonic powers alone do not determine its phases. [Earlier small-weight angular packet test](52-angular-packets.md)

## Genuine analytic obstacles can have the critical jump and separate every plane

In three dimensions there are strictly nested real analytic, strictly convex solids with \(\kappa(1+)-\kappa(1)\ge2\) for which every single traveling plane distinguishes the pair. In four dimensions the analogous jump can be arbitrarily large, still for strictly nested analytic convex solids separating every plane. The incoming distributions producing these jumps have zero scattered field for each obstacle.

First, two concentric balls of distinct radii \(a<b\) give different far fields for every incident plane at fixed \(k\). At all sufficiently large angular degrees \(\ell\), the annular Dirichlet form on that sector has Rayleigh quotient at least \(\ell(\ell+n-2)/b^2>k^2\). A coincident plane would yield a shell mode at every degree, since the nonzero degree projection of the incident atom produces a nonzero native total in that sector by uniqueness of the incident decomposition. The \(L^2\) pattern difference is independent of direction by rotation, hence has a fixed positive minimum. This minimum persists under sufficiently small smooth deformations of both balls. Indeed a smooth ambient change of variables, the identity near an enclosing reporting sphere, pulls the truncated outgoing variational problem back to the original domain with forms converging in operator norm. Invertibility of the reference problem yields convergence of solutions and patterns uniformly over the compact set of plane incident loads. Dilation reduces the constructions to \(k=1\).

**Three dimensions.** On the unit sphere take the real normalized spherical harmonics \(Y_{\ell1}^c,Y_{\ell1}^s\), with azimuthal factors \(\cos\varphi,\sin\varphi\) and the same polar normalization. For \(e=c,s\) prescribe the incoming distribution

\[
        g_e=i^{-1}Y_{11}^e+\epsilon\sum_{\ell\ge1}
                     i^{-\ell}\sqrt{\ell}\,Y_{\ell1}^e .
\]

Choose the same nonzero real \(\epsilon\) for both. The polynomial coefficient growth defines distributions. The squared \(H^{-s}\) norm of any nonzero combination of their tails is a positive multiple of \(\sum_{\ell\ge1}\ell(1+\ell(\ell+1))^{-s}\), finite exactly for \(s>1\). Their classes are therefore independent modulo \(H^{-1}\).

Their entire Herglotz fields are real because the factor \(i^{-\ell}\) cancels the phase in the spherical plane-wave expansion. They have the respective forms

\[
       x_1 Q_\epsilon(x_1^2+x_2^2,x_3),\qquad
       x_2 Q_\epsilon(x_1^2+x_2^2,x_3)
\]

with the same real analytic factor. To see this also on the rotation axis, the pair of entire fields transforms as the ordinary two-dimensional vector under rotations and reflections in \((x_1,x_2)\). Reflection across \(x_1=0\) makes the first component divisible by \(x_1\) analytically; reflection across \(x_2=0\) gives the corresponding division for the second. At a point off the axis reflection about its radial direction forces the vector to be radial. The two quotients thus coincide by analytic continuation and are rotation invariant. An invariant convergent power series near the axis is a power series in \(x_1^2+x_2^2,x_3-x_{3,0}\), by invariance of each homogeneous polynomial in \(x_1,x_2\). At \(\epsilon=0\) this factor is a nonzero constant times \(j_1(r)/r\), \(r=|x|\), with \(j_1\) the spherical Bessel function. The perturbing factor is fixed and real analytic on neighborhoods of any two positive simple zero spheres. The implicit function theorem on those compact spheres gives two nested analytic radial graphs of \(Q_\epsilon=0\), converging smoothly to the spheres. Small perturbations retain strict convexity. Both entire fields vanish on both walls, and hence supply genuine zero-scattering solutions for these generalized illuminations. The preceding positive minimum for the concentric reference proves all-direction separation for the resulting pair.

These inputs are distributions, and even their singular parts need not be mistaken for finite measures. Here they cannot be finite measures. Indeed a finite measure in the azimuthal order-one sector has no atoms: away from the poles an atom would give atoms around a full rotation orbit by the two-dimensional rotation law applied to the vector of cosine and sine measures, and at a pole the vector would have to be rotation invariant. If a single real-sector series gave a measure, rotating it by \(\pi/2\) would give its partner. For an atomless measure on \(S^2\),

\[
       (N+1)^{-2}\sum_{\ell\le N}\|P_\ell g\|^2\longrightarrow0 .
\]

In fact the left side is the double integral of the normalized degree-\(\le N\) reproducing kernel. The addition formula and Cauchy–Schwarz bound its modulus by one. Off the diagonal it tends to zero: by the Christoffel–Darboux identity its value is \((P_{N+1}(t)-P_N(t))/((N+1)(t-1))\), with \(t=\omega\cdot\omega'\) and \(P_N\) the Legendre polynomial normalized at one. This tends to zero at every \(t<1\) since \(|P_N(t)|\le1\). Dominated convergence for the product of the total variations proves the assertion. For either displayed input the same energy tends to \(\epsilon^2/2\), a contradiction.

**Arbitrarily large jump in four dimensions.** Write \(x=(x',z)\) with \(x'\in\mathbb R^3\). Fix any integer \(m\ge1\) and a real basis \(P_1,\ldots,P_{2m+1}\) of the homogeneous harmonic polynomials of degree \(m\) on \(\mathbb R^3\). Each \(P_j(x')\) is also a harmonic polynomial on \(\mathbb R^4\). Define the even entire radial factors

\[
         g_{n,m}(r)=r^{-m-(n-2)/2}J_{m+(n-2)/2}(r)
\]

by their power series at zero. For each \(j\) the two terms of

\[
      V_j(x',z)=P_j(x')\big[g_{4,m}(|x|)+\epsilon z\,g_{3,m}(|x'|)\big]
\]

solve the four-dimensional Helmholtz equation. The first is the ordinary regular spherical wave. The second is linear in \(z\) times a three-dimensional Helmholtz solution. The common real factor again retains two nested analytic strictly convex zero walls near any two positive simple zeros of \(g_{4,m}\), with all \(2m+1\) waves transparent on both obstacles. All planes still separate for sufficiently small nonzero \(\epsilon\).

The first term has smooth incoming density. For the second term use latitude coordinates \(\omega=(\sqrt{1-t^2}\,\sigma,t)\), \(\sigma\in S^2\), near the equator of \(S^3\). Apply to the plane kernel the distribution \(\int_{S^2}P_j(\sigma)\,\partial_t|_{t=0}(\,\cdot\,)\,d\sigma\). The result is \(iz\int_{S^2}P_j(\sigma)e^{ix'\cdot\sigma}\,d\sigma\), a nonzero known constant times \(zP_j(x')g_{3,m}(|x'|)\). The singular part of the incoming distribution is therefore a first normal derivative of equatorial surface measure with smooth density. In smooth local product coordinates, a localized nonzero term is \(b(y)\delta'(t)\), up to terms of order zero, with tangential Fourier transform \(\widehat b(\eta)\). Its squared \(H^{-s}\) norm has normal-frequency integral proportional to \(\int \tau^2(1+|\eta|^2+\tau^2)^{-s}\,d\tau\). It converges exactly for \(s>3/2\); tangential smoothness supplies the remaining integrability. Every nonzero linear combination has nonzero weight on some patch, so the \(2m+1\) classes are independent modulo \(H^{-3/2}\). This yields \(\kappa(3/2+)-\kappa(3/2)\ge2m+1\) in one fixed spatial dimension. These explicit normal derivatives are not measures. Neither smooth construction exhibits two independent returning pure atoms.

If Lipschitz corners are allowed, two finite **atomic measures** suffice in the plane. Take the inner square \([0,\pi]^2\), the outer square \([-\pi,2\pi]^2\), and \(k=\sqrt5\). The entire fields \(\sin x\sin(2y)\) and \(\sin(2x)\sin y\) each consist of four incident atoms on the frequency circle, with disjoint supports for the two fields. Both vanish on all sides of both squares. Their incoming measures are independent modulo \(H^{-1/2}\). Any match for a single traveling plane would make the inner total vanish along the outer left side. The whole straight line \(x=-\pi\) is free of the inner square, so analyticity would extend that zero along the whole line, contradicting the unit incoming amplitude and decay of the scattered field there. This control does not give analytic or \(C^2\) walls for the atomic-measure version.
