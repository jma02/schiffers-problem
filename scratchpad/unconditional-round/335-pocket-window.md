# Two eigenvalues strictly above the wave frequency in the trapped common fluid

Take two compact regular-closed sound-soft obstacles \(K,W\subset\mathbb R^n\), \(n\ge2\), with connected individual exteriors. They may have arbitrary size or wall geometry. Fix \(k>0\) and a prescribed traveling plane. Suppose \(W\) has an open ball of material outside \(K\). Let \(G\) be their unbounded common exterior, and let \(P_{\rm all}\) be the union of all bounded components of their common fluid. These are geometric sets that can be determined for any proposed pair.

For \(\kappa>0\) write \(p_A=p_{A,\kappa}\) for the screened potential, equal to one on the compact set \(A\) quasi-everywhere, tending to zero at infinity and solving \((-\Delta+\kappa^2)p_A=0\) outside \(A\). Put \(A=K\cup W\) without filling its holes and define
\[
 c_{n,k}=\left(\frac{e k^2}{2\pi n}\right)^{n/4},\qquad
 b=\min\big\{\|(p_W-p_K)_+\|_\infty,\ c_{n,k}\|p_A-p_K\|_2\big\}.
\]
**If the original far fields agree**, put \(\delta=(1+k^2/\kappa^2)b\). Whenever \(\delta<1\), the Dirichlet spectrum of \(P_{\rm all}\) has **at least two slots, counted with multiplicity**, in
\[
              \boxed{\quad k^2<\lambda\le
                \frac{k^2+\kappa^2}{1-\delta}-\kappa^2 .\quad}       \tag{1}
\]
An eigenvalue equal to \(k^2\), even with arbitrarily high multiplicity, pays for neither slot. The two slots may come from different trapped components. If both obstacles protrude, the estimate holds in both orientations. The quantities involve the shapes and the original wavenumber. No second physical measurement is used.

For example, take \(\kappa=k\). If the trapped common fluid has fewer than two slots in \((k^2,3k^2/2]\), any match requires \(b>1/10\). If the common fluid has no trapped component at all, it requires \(b\ge1/2\). More generally, let \(\Lambda\) be the **second** slot of \(P_{\rm all}\) strictly above \(k^2\), or \(+\infty\) if there are no pockets. Then at every \(\kappa>0\) a necessary condition is
\[
 b\ \ge\ \frac{\kappa^2(\Lambda-k^2)}
                 {(k^2+\kappa^2)(\Lambda+\kappa^2)} .
\]
For finite \(\Lambda\), at \(\kappa^2=k\sqrt{\Lambda}\) the right side is \((\sqrt{\Lambda}-k)/(\sqrt{\Lambda}+k)\). A capacity-only version may replace \(\|p_A-p_K\|_2\) by \(\sqrt{\operatorname{Cap}_\kappa(A)-\operatorname{Cap}_\kappa(K)}/\kappa\). [Normalization and capacity identity](335-capacity-gap.md)

There is a stronger estimate when the two candidate shapes have close screened potentials in energy. Write \(\Delta C=\operatorname{Cap}_\kappa(A)-\operatorname{Cap}_\kappa(K)\). One may also include \(c_{n,k}^2\Delta C/\kappa^2\) in the minimum defining \(b\). This is linear in the capacity increment. In fact the two required upward shifts share a single sum bound, as shown below.

## A resolvent estimate and the open lower endpoint

Let \(Q\) be the connected component of \(E_K\setminus\overline G\) meeting the chosen material ball of \(W\). This open set is bounded. At a match, the two real quadratures of \(K\)'s total field give independent Dirichlet eigenfunctions on \(Q\) at \(k^2\). Its positive simple ground state lies strictly below them. This works for irregular walls by variational restriction. Put \(P=Q\setminus W\). Every component of \(P\) is an entire bounded common-fluid component. Indeed an open common-fluid component other than \(G\) is disjoint from \(\overline G\), and lies in a single component of \(E_K\setminus\overline G\). The omitted part of \(Q\) contains an open ball. [Rough-wall discrepancy lemma](312-rough-recovery.md)

For any open \(V\subset Q\) use the resolvent \(R_V=(-\Delta^D_V+\kappa^2)^{-1}\), extended by zero on \(L^2(Q)\). The Green kernel of \(R_Q-R_P\) is nonnegative by Dirichlet comparison; equivalently, positive loads on \(Q\) have larger solutions on the larger domain. For the constant load the comparison gives
\[
          0\le (R_Q-R_P)1\le (p_A-p_K)/\kappa^2\quad\hbox{on }Q.    \tag{2}
\]
To see this, first compare \(\kappa^2R_Q1\) with \(1-p_K\) on \(Q\): both have constant load \(\kappa^2\), and the latter has nonnegative boundary values. Thus on \(Q\cap W\) the bound (2) holds quasi-everywhere, since \(p_A=1\) there. On \(P\) both differences in (2) solve the homogeneous screened equation. Testing their positive excess gives the comparison on \(P\). The test belongs to \(H^1_0(P)\) by zero extension, because the excess vanishes off \(Q\) and on \(W\) quasi-everywhere.

Set \(s=\|(p_W-p_K)_+\|_\infty\). The inequality \(p_K\ge1-s\) holds quasi-everywhere on \(W\), by applying the Sobolev positive-part test to the essential-supremum bound. On all of \(A\), \(p_K\ge(1-s)p_A\). The same inequality holds outside \(A\) by screened comparison. Consequently \(p_A-p_K\le s\) everywhere in the essential-supremum sense. By (2), the positive symmetric kernel \(R_Q-R_P\) has row and column integrals at most \(s/\kappa^2\). Schur's test proves its \(L^2\)-operator norm is at most \(s/\kappa^2\).

For the alternative \(L^2\) bound, let \(u\) belong to the \(Q\)-spectral subspace through \(k^2\). Then \(\|u\|_\infty\le c_{n,k}\|u\|_2\). Indeed the Dirichlet heat semigroup is dominated by the free heat kernel, so its \(L^2\)-to-\(L^\infty\) norm is at most \((8\pi t)^{-n/4}\); the inverse heat operator on this spectral subspace has norm at most \(e^{tk^2}\). Choose \(t=n/(4k^2)\). Positivity of the difference kernel and (2) now give
\[
         \|(R_Q-R_P)u\|_2
              \le \kappa^{-2}c_{n,k}\|p_A-p_K\|_2\|u\|_2 .
\]
For every \(i\) with \(\lambda_i(Q)\le k^2\), apply these two estimates on the span of the first \(i\) eigenfunctions of \(Q\). Min–max for the compact positive resolvents gives
\[
 \frac{1}{\lambda_i(P)+\kappa^2}\ \ge\
 \frac{1}{\lambda_i(Q)+\kappa^2}-\frac{b}{\kappa^2}.
\]
If \(P\) is empty, its extended resolvent is zero; in particular this case cannot occur at a match with \(\delta<1\).

For nonempty \(P\) the opposite comparison is *strict*: \(\lambda_i(P)>\lambda_i(Q)\) for every \(i\). Otherwise take a combination of the first \(i\) eigenfunctions of \(P\), extended by zero, orthogonal to the first \(i-1\) modes of \(Q\). Equality makes it a nonzero eigenfunction on all the connected set \(Q\). It vanishes on the removed open ball, contradicting unique continuation. Apply the two comparisons to the two slots with \(\lambda_i(Q)=k^2\). This proves (1) on \(P\). Its slots also belong to \(P_{\rm all}\) by the direct sum over whole pockets. The same proof needs one disjoint pair of slots for each disjoint component \(Q\) meeting protruding material.

## A sum bound on all the displaced levels

Write \(r_i(V)=1/(\kappa^2+\lambda_i(V))\), taking all these numbers to be zero when \(V\) is empty. For every \(m\le N_Q^\le(k^2)\),
\[
   \sum_{i=1}^m \big[r_i(Q)-r_i(P)\big]
        \ \le\ \frac{c_{n,k}^2}{\kappa^2}\int_Q (p_A-p_K)
        \ \le\ \frac{c_{n,k}^2}{\kappa^4}\Delta C .                  \tag{3}
\]
Indeed the first \(m\) orthonormal real modes \(f_i\) of \(Q\) satisfy
\(\sum_i f_i(x)^2\le c_{n,k}^2\) by the heat estimate on their whole span. Write \(T=R_Q-R_P\). Positivity gives
\(\big|\sum_i v_i T f_i\big|\le c_{n,k}T1\) for every constant real unit vector \(v\); use a countable dense set of vectors to bound the Euclidean norm pointwise. Thus
\(\sum_i f_i T f_i\le c_{n,k}^2 T1\). Ky Fan's variational principle bounds the left side of (3) by \(\sum_i\langle f_i,T f_i\rangle\). Integrate the pointwise estimate and use (2) and the capacity identity. Comparison makes every difference on the left nonnegative. Consequently (3) bounds the *sum* of the two required inverse-eigenvalue changes, and proves the claimed additional choice in \(b\). If several disjoint \(Q\)'s on the same side qualify, their versions of the first integral in (3) add to at most the very same global budget.

## A circular pocket resonating at the measurement frequency

Suppose the only bounded component of the common fluid in the plane is a disk of radius \(a=j_{1,1}/k\), and all the protruding material \(W\setminus K\) fits in a disk of radius \(1/(200k)\). Then the two far fields differ for every single incident direction at this \(k\). One can realize this geometry with two copies of a thin annulus of inner radius \(a\). Cut a narrow gate through each copy at opposite points. Each obstacle has connected exterior, while their union closes the circular pocket. The thickness and gate width can be chosen so the material filling either gate fits in the small disk.

The circular pocket already has two independent modes at \(k^2\). Strict domain comparison puts both required slots above these modes. The next disk level is \(\Lambda=(j_{2,1}/j_{1,1})^2 k^2>(16/9)k^2\), using \(j_{2,1}>5.12\) and \(j_{1,1}<3.84\). The root ordering and both signs can be checked with the rational Bessel bounds in the [disk spectrum verifier](334-disk-spectrum.py). Set \(\kappa=k\). At either index for which \(\lambda_i(Q)=k^2\), the drop \(r_i(Q)-r_i(P)\) is at least \(1/(2k^2)-1/(\Lambda+k^2)\). This also covers an empty \(P\). Adding the two drops in (3) gives
\[
        \Delta C\ \ge\ \frac{4\pi}{e}\frac{\Lambda-k^2}{\Lambda+k^2}
                   \ >\ \frac{28\pi}{25e}\ >\ 1.29 .
\]
On the other hand, \(K\cup W\subseteq K\cup\overline B_{1/(200k)}\). Capacity is subadditive by taking the maximum of two admissible potentials. Center a test function on this small disk. Take it equal to one on the disk, equal to \(\log(1/(kr))/\log 200\) out to radius \(1/k\), and zero beyond. Its gradient energy integrates to \(2\pi/\log 200\). Integrating its squared value against \(k^2\), using \(\int_0^1 t\log^2(1/t)\,dt=1/4\), gives
\[
        \Delta C\ \le\ \operatorname{Cap}_k(\overline B_{1/(200k)})
        \ \le\ \frac{2\pi}{\log 200}+\frac{\pi}{40000}
                 +\frac{\pi}{2\log^2 200}\ <\ 1.243 .
\]
This contradiction excludes the pair even at the exact double resonance.

## A limit of the spectral test

The universal tests can all pass for a distinguishable pair. Take concentric balls \(K\subsetneq W\) and choose \(k^2\) to be the first annular Dirichlet eigenvalue of angular order one. Its angular modes give at least two independent annular eigenfunctions, so the spectral estimates above hold for every \(\kappa\), with \(Q=W^\circ\setminus K\) and no common-fluid pocket. But the prescribed plane cannot give the same far field. Equality would force its total field for \(K\) to vanish on both spheres. On the annulus every sufficiently high angular mode must then vanish, since its centrifugal energy alone exceeds \(k^2\). Its radial equation continues that vanishing outside the outer sphere. The incident plane has nonzero partial waves at arbitrarily high angular orders, each with an incoming radial part that the scattered outgoing wave cannot cancel. Thus a geometrically possible resonant chamber can pass the tests while failing the single-plane boundary condition.
