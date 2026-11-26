# A volume bound at exactly unit scattered amplitude

Fix dimension \(n\ge2\) and a finite scaled volume \(V>0\). There is a number \(a_n(V)>0\) with the following property. Let \(C\) be any bounded open set with \(k^n|C|\le V\), and let \(U\ne0\) be any complex Dirichlet eigenfunction on \(C\) at \(k^2>0\). For every unit \(d\) and phase \(\beta\), put \(p=e^{i(kd\cdot x+\beta)}\). Then
\[
 \left|\left\{x\in C:\ \Re(\bar pU)<-a_n(V) k^{n/2}\|U\|_{L^2(C)}\right\}\right|
 \ \ge\ a_n(V) k^{-n}.                                             \tag{1}
\]
Changing \(\beta\) by \(\pi\) gives the same lower bound on the positive side. No bound on diameter, boundary regularity or eigenvalue multiplicity enters (1).

For a prescribed unit incident plane and its scattered field \(w=U-p\), the set in (1) satisfies \(|w|>1+a_n(V)k^{n/2}\|U\|_2\), by taking the real part of \(-\bar p w\). Thus at a nested collision the smaller candidate must spend at least \(a_n(V)k^{-n}\) of fluid volume **above unit scattered amplitude**, in every nonempty shell component of scaled volume at most \(V\). Its actual complex quadratures may have arbitrarily unequal norms. For a bounded component of the physical nonzero set the same conclusion holds using its variational Dirichlet restriction. A guard containing several whole disjoint such chambers incurs the sum of their costs. Previous estimates gave a uniform volume cost strictly below unit amplitude and the existence of an open superlevel component at unit amplitude. The volume cap here makes the endpoint cost uniform, and the compactness proof gives no explicit value for \(a_n(V)\). [Earlier threshold estimate and chamber restriction](volume-above-a-scattered-amplitude-threshold.md)

One can obtain the required volume cap from the same candidate's own field even when there is no prescribed size bound. In its exterior \(E\), set
\[
      V_D=4k^n\int_E (|w|^2-1/4)_+\,dx,\qquad
      P_D=k^n|\{x\in E:|w(x)|>1\}|.
\]
Both are finite by outgoing decay. On each bounded chamber the established estimate \(\int_C|w|^2>|C|/2\) implies \(k^n|C|< V_D\). Thus \(b\ge1\) disjoint bounded chambers require \(P_D\ge b\,a_n(V_D)\). One may choose \(a_n\) nonincreasing by taking the best constant up to each volume cap and halving it, capped at one. In particular, along any sequence of putative nested matches with \(P_D\to0\), the smaller candidates must have \(V_D\to\infty\). Both statistics use one prescribed incident field for each candidate. The common data at infinity fix the exterior germ. Evaluating the integrals inside a proposed shell requires the smaller candidate's physical continuation. [Mean scattered energy of a chamber](scattered-energy-cost-of-a-finite-list-split.md)

## A whole-space rigidity lemma

Work in units \(k=1\), with \(d=e_1\). Suppose \(u\in H^1(\mathbb R^n;\mathbb C)\cap L^\infty\) satisfies
\[
 \|\nabla u\|_2^2\le\|u\|_2^2,\qquad
 \operatorname{div}J=0,\quad J=\Im(\bar u\nabla u),\qquad
 \Re(e^{-ix_1}u)\ge0\quad\text{a.e.}
                                                                    \tag{2}
\]
Then \(u=0\).

Indeed \(J\in L^1\cap L^2\) and \(\int J_1=0\). For the latter test its divergence with \(x_1\) times a cutoff equal to one on \(B_R\) and zero off \(B_{2R}\), with gradient \(O(R^{-1})\). The error is bounded by a constant times the tail of \(|J|\).

On \(\{u\ne0\}\) take the bounded argument \(g=\arg(e^{-ix_1}u)\in[-\pi/2,\pi/2]\). For a smooth radial cutoff \(\eta_\epsilon\) vanishing below \(\epsilon\) and equal to one above \(2\epsilon\), the test \(\eta_\epsilon(|u|)g\), extended by zero at zeros, belongs to \(H^1\). The truncated argument is Lipschitz on the closed right half-plane, extends as a Lipschitz function on the plane, and vanishes near the origin. Its weak differential on the nonzero set uses \(\nabla g=J/|u|^2-e_1\). On the imaginary axis this follows as well by locality of Sobolev derivatives or by a smooth local extension of the argument. Using this test in \(\operatorname{div}J=0\) is legitimate by density, since \(J\in L^2\). The cutoff error is bounded by a constant times \(\int_{0<|u|<2\epsilon}|\nabla u|^2\to0\). Passing to the limit gives
\[
       \int_{u\ne0}\frac{|J|^2}{|u|^2}=\int J_1=0.
\]
In particular \(J=0\) a.e.

On almost every line parallel to \(e_1\) the restriction of \(u\) has its absolutely continuous local representative. On every open interval where this representative is nonzero, \(J_1=0\) forces its phase to be a single constant \(\alpha\). The half-plane condition then gives \(\cos(x_1-\alpha)\ge0\) throughout the interval, so its length is at most \(\pi\). Its endpoint traces vanish. Summing the one-dimensional Dirichlet Poincaré inequality on these intervals and integrating over lines gives \(\|\partial_1u\|_2^2\ge\|u\|_2^2\). Equation (2) forces all transverse derivatives to vanish. An \(L^2(\mathbb R^n)\) function constant in even one full transverse direction vanishes. This proof also covers real standing eigenfunctions, for which a phase-winding argument alone supplies no contradiction.

## Compactness uniform over the shape

Scaling, rotation and a constant phase reduce to \(k=1\), \(d=e_1\), \(\beta=0\) and \(\|u\|_2=1\). If (1) failed for every \(a=1/j\), there would be Dirichlet eigenfunctions \(u_j\), extended by zero, with \(|C_j|\le V\) and
\[
       |\{\Re(e^{-ix_1}u_j)<-1/j\}|<1/j .
\]
Their global \(H^1\) norms are bounded by the eigenfunction identity. The Dirichlet heat semigroup dominated by the free kernel \(G(x)=(4\pi)^{-n/2}e^{-|x|^2/4}\) gives \(|u_j|\le e\,G*|u_j|\) and a uniform \(L^\infty\) bound. Choose \(x_j\) with \(|u_j(x_j)|\ge1/(2\sqrt V)\) where this inequality holds. For a fixed \(L=L(n,V)\), the contribution from \(|y-x_j|>L\) is at most \(e\|G\mathbf1_{|\cdot|>L}\|_2<1/(4\sqrt V)\). The remaining contribution is at most \(e\|G\|_2\|u_j\|_{L^2(B_L(x_j))}\). Thus one ball of fixed radius retains a fixed positive norm. This step allows the diameters and positions to diverge. [Heat semigroup domination for open-set Dirichlet Laplacians](https://arxiv.org/abs/1410.1816)

Translate each \(x_j\) to the origin and multiply the translated function by \(e^{-i(x_j)_1}\) to retain the negative-set estimate. A subsequence converges weakly in global \(H^1\), strongly in local \(L^2\) and almost everywhere to a nonzero \(u\in H^1\cap L^\infty\). The negative-set estimate forces \(\Re(e^{-ix_1}u)\ge0\) a.e. Testing the individual eigenfunction equations with a real smooth compactly supported multiplier times \(u_j\) gives distributionally divergence-free zero-extended currents. Strong local \(L^2\) convergence in the undifferentiated factor and weak gradient convergence give \(\operatorname{div}\Im(\bar u\nabla u)=0\).

Global mass may be lost at infinity. To obtain the needed energy inequality at the mass of this particular limit, use the localized identity
\[
    \|\nabla(\chi u_j)\|_2^2
       =\|\chi u_j\|_2^2+\|u_j\nabla\chi\|_2^2,
       \qquad \chi\in C_c^\infty(\mathbb R^n;\mathbb R).
\]
It follows by testing on \(C_j\) with \(\chi^2u_j\), taking real parts. Local strong convergence and lower semicontinuity give the corresponding inequality for \(u\). Cutoffs tending to one on expanding balls give \(\|\nabla u\|_2^2\le\|u\|_2^2\). The rigidity lemma contradicts \(u\ne0\) and proves (1).

## A finite interior test for a specified shell

Let \(C\) now be connected with real eigenspace dimension \(m\ge1\), and let \(\phi_1,\ldots,\phi_m\) be a real basis. For the prescribed \(p\), set
\[
    v(x)=(\Re(\bar p)\phi_1,\ldots,\Re(\bar p)\phi_m,
              -\Im(\bar p)\phi_1,\ldots,-\Im(\bar p)\phi_m)(x).
\]
There are \(2m+1\) distinct interior points \(x_i\) whose vectors form a simplex containing zero in its interior. In particular there are strictly positive \(\lambda_i\) with \(\sum\lambda_i=1\) and
\[
             \sum_i\lambda_i\,\overline{p(x_i)}U(x_i)=0
                \quad\text{for every complex shell mode }U.
\]
For every nonzero mode at least one of the real sample projections is strictly negative and another strictly positive. For a proposed nested pair, equal columns therefore require the inner candidate to scatter above unit amplitude at one of these interior sites. The same sites work for every constant phase rotation of the prescribed plane.

For the simplex claim, (1) gives both signs for each nonzero real linear functional on \(v(C)\). By separation the origin is interior to its convex hull, already for a finite selection of points, for example by placing a small coordinate cross inside the hull and taking its finite convex representations. Positive spanning persists under small perturbations. The image of any open ball in \(C\) spans \(\mathbb R^{2m}\), since a linear functional vanishing there vanishes on connected \(C\) by real analyticity, contrary to the sign property. Perturb the finite selection one point at a time inside small balls to make all subsets of at most \(2m\) vectors linearly independent. At each step the forbidden finite union of proper subspaces has preimage with empty interior by the same analytic argument. Carathéodory's theorem now provides \(2m+1\) points with a strictly positive dependence, and their vectors span the full space. The barycentric relation kills the real part of every evaluation sum. Applying it to \(iU\) kills the imaginary part. On a known shell the simplex can be found by enumerating tuples in an interior dense set, checking full rank and the strict signs of the barycentric coordinates.

## Testing both quadratures of one candidate

Let \(D\) be a bounded \(C^2\) sound-soft solid with connected exterior \(E\) and measured total \(U=p+w\). At each point set \(P=(\Re p,\Im p)^{\mathsf T}\) and \(T=(\Re U,\Im U)^{\mathsf T}\). For a real \(2\times2\) matrix \(M\), put \(h_M=P^{\mathsf T}MT\). On every bounded nonzero chamber \(C\), the two entries of \(T\) are linearly independent real Dirichlet modes. A dependence would continue throughout \(E\) and contradict the traveling wave at infinity. Thus, for **every** \(M\ne0\), the complex function with real and imaginary parts \((MT)_1,(MT)_2\) is a nonzero Dirichlet eigenfunction on \(C\). Its projection against \(p\) is \(h_M\). Formula (1) gives both signs on \(C\) for every such matrix, including singular ones. This particular four-parameter sign conclusion uses the independence of the physical quadratures.

For a finite exterior volume statistic, restrict to the normalized matrices
\[
 \mathcal M=\{M:\ S=(M+M^{\mathsf T})/2>0,\quad \operatorname{tr}S=2\},
 \qquad H_D(M)=k^n|\{x\in E:h_M(x)<0\}|.
\]
The normalization removes positive scaling and allows any skew part. Outside a ball where \(\|M\|_{\rm op}\sup|w|<\lambda_{\min}(S)\), the inequality \(h_M\ge\lambda_{\min}(S)-\|M\|_{\rm op}|w|>0\) verifies the full tail. Every bounded nonzero chamber has scaled volume less than \(V_D\). Hence their count \(b(D)\), when positive, satisfies
\[
             b(D)\,a_n(V_D)\ \le\ \inf_{M\in\mathcal M} H_D(M).
\]
For \(M=I\) the negative set is \(\{\Re(\bar p w)<-1\}\), contained in \(\{|w|>1\}\). Optimizing over \(M\) can also compare the two quadratures with unequal weights. A single \(M\in\mathcal M\) satisfying \(h_M\ge0\) throughout the exterior rules out every bounded chamber, independently of \(V_D\) or the unknown constant in (1). Each tested point gives one linear inequality in the four entries of \(M\). Verifying existence requires control between samples. At the wall \(T=0\), so the exterior sign requires \(P^{\mathsf T}M\partial_\nu T\ge0\) there for the normal into the fluid. Wall phases can already exclude a proposed matrix.

Conversely every bounded chamber contains five distinct points \(x_i\) for which the four-entry matrices \(P(x_i)T(x_i)^{\mathsf T}\), viewed in \(\mathbb R^4\), form a simplex with zero in its interior. Their Frobenius pairings with \(M\) are exactly \(h_M(x_i)\). The sign property for all nonzero \(M\), interior analyticity and the perturbation argument above prove the assertion, regardless of the dimension of the full eigenspace. These five points disprove every separating matrix at once. Finding such points in the exterior alone does not establish that they belong to a hidden chamber.

## When one verified candidate determines the full list

Assume the exterior sign certificate \(h_M\ge0\) holds for \(D\). Every matching bounded regular closed rival \(K\) with connected exterior is contained in \(D\). Otherwise its open material in \(E\) would give a bounded discrepancy supporting the two independent Dirichlet modes of \(D\), contradicting the two-sign test. The variational restriction to a discrepancy suffices even for a rough rival. [Variational discrepancy for regular closed solids](finite-waves-for-arbitrary-regular-closed-solids.md)

If every connected material component \(O\) satisfies **\(\lambda_3(O)\ge k^2\)**, the one verified candidate is the full list. A contained rival partly filling \(O\) would create a chamber with two independent real Dirichlet modes at \(k^2\) and a strictly lower ground mode. All three zero extensions vanish on a ball of the rival material in \(O\). Their projection on the strictly lower spectrum of the connected \(O\) is injective by unique continuation, forcing \(\lambda_3(O)<k^2\). Complete removal of \(O\), at any eigenvalue index, would make its interior mode match the physical conormal on the whole wall. The exterior sign condition gives \(P^{\mathsf T}M\partial_\nu T\ge0\) there by taking the one-sided derivative. Every nonzero interior mode has both conormal signs by the boundary theorem. This also deals with equality for disconnected verified obstacles. [Boundary sign theorem and its finite wall test](opposite-conormal-signs-on-every-removable-component.md)

## Why the volume dependence matters

There is no positive area bound independent of \(V\) for arbitrary planar complex Dirichlet eigenfunctions with independent quadratures, even at an exact doublet. For an integer \(q\ge3\) take the open rectangle \((0,L)\times(0,W)\), where
\[
       L=\pi\sqrt{4+3/(q^2-1)},\qquad
       W=L\sqrt{(q^2-1)/3}.
\]
The separated modes \(\phi_{2,1}\) and \(\phi_{1,q}\) have eigenvalue one, using \(\phi_{r,s}=\sin(r\pi x/L)\sin(s\pi y/W)\). These are the only modes there, since longitudinal index three already exceeds unit energy. Set \(p=e^{ix}\). For \(u=i\phi_{2,1}\), the sign of \(\Re(\bar p u)\) in the rectangle is the sign of \(\sin(x)\sin(2\pi x/L)\). Its negative set is confined to the two strips between the corresponding zeros at \(\pi,L/2\) and \(2\pi,L\). Its area is \(O(W(L-2\pi))=O(1/q)\).

For each rectangle first add an arbitrarily small nonzero real multiple of \(\phi_{1,q}\). The negative area converges to the preceding value by dominated convergence, because the original projection has a zero set of area zero. Then multiply the resulting field by a sufficiently small positive scalar \(s\). The area of \(\{|su-p|>1\}\) converges to its negative projection area as \(s\downarrow0\), since the inequality reads \(\Re(\bar p u)<s|u|^2/2\) and the nontrivial analytic projection still has area-zero level zero. Taking both parameters small at each \(q\) gives independent quadratures and superlevel area tending to zero. These rectangular modes establish the limitation in the Dirichlet eigenfunction class. The incident normalization and radiation condition of an actual obstacle remain additional constraints.
