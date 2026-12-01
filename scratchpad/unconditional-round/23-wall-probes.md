# What wall dipole powers determine about the two orientations

For any pair of distinct sound-soft solids, the exact minimum angular correction in [the relative cost formula](22-relative-angular-cost.md) can be obtained from point monopoles and normal dipoles on any one exposed wall patch. The relevant power is the power radiated by the difference of the two probe fields. The difference of their separate powers can have either sign on genuine concentric walls at an exact first shell doublet. Both signs persist on arbitrarily short source arcs after setting both radiation patterns to zero at any prescribed finite list of receivers.

## An exact local formula for the correction

Assume the stated one-sided \(C^2\) walls and connected exteriors in dimension \(n\ge2\). Let \(G\) be the unbounded common exterior. Choose any relatively open patch \(P\) of one wall, contained in the other native exterior and bounding \(G\) locally on its exterior side. Fix a continuous unit normal \(\nu\) on \(P\). Write \(g_i(\theta,y)\) for the outgoing total Green far coefficient for obstacle \(i\) and an exterior source \(y\). At points \(p\) on a native wall, use the exterior limit in \(y\). Mixed reciprocity gives \(g_i(\theta,y)=c_{n,k}U_i(y,-\theta)\) with the same nonzero constant for both obstacles. This identity and its first derivatives extend to the patch by exterior boundary regularity. [Green-function normalization and reciprocity](05-reciprocity.md)

Let \(\mathcal B_P\) be the complex span of the following angular functions as \(p\) ranges over \(P\),

\[
  c_{n,k}^{-1}(g_1-g_2)(\cdot,p),\qquad
  c_{n,k}^{-1}\partial_{\nu(p),y}(g_1-g_2)(\cdot,p).
\]

Use probability sphere measure for the angular norms. For the incident measure \(\alpha\delta_d+\beta\delta_{-d}+h\,d\sigma\), the infimum of \(\|h\|_2\) over exact matches is

\[
 \boxed{\quad \sup_{0\ne v\in\mathcal B_P}
      \frac{|\alpha v(-d)+\beta v(d)|}{\|v\|_2} .\quad}                 \tag{1}
\]

An empty correction class has cost \(+\infty\). For a bounded functional the minimum is attained. To prove this, a correction \(h\) matches exactly when

\[
  \alpha v(-d)+\beta v(d)+\int v(-\omega)h(\omega)\,d\sigma(\omega)=0
  \qquad(v\in\mathcal B_P).
\]

Indeed the equations give zero Cauchy data on \(P\) for the difference of the native totals. Zero extension of the local difference across the patch and unique continuation give equality throughout \(G\). Conversely equal far fields imply these equations by Rellich's lemma. If the supremum in (1) is finite, extend its complex linear evaluation functional continuously to the \(L^2\) closure and set it to zero on the orthogonal complement. Riesz representation, reflection, and complex conjugation supply a correcting \(h\) with exactly the displayed norm. Every correction bounds the supremum by Cauchy–Schwarz. A countable dense set of pole positions already suffices by the continuous dependence of the two kernels on \(p\), uniformly in direction.

Each trial uses the far coefficient of a *single coherent difference* of two outgoing probe fields. On any enclosing sphere the imaginary part of its outward Green flux gives its angular norm squared up to the fixed positive flux normalization. Thus finite wall probes yield monotonically improving lower bounds as their span grows. A pure match at \(d\) means exactly that every such difference pattern vanishes at \(-d\). Its full radiated power can still be positive.

There is a different phenomenon for the dipoles of just **one** native wall. Their span on any open patch is dense in \(C^\infty(S^{n-1})\). Indeed an angular distribution annihilating that span yields, by mixed reciprocity, a native total with zero conormal on the patch. Its native zero Dirichlet trace gives zero total throughout its exterior. The associated entire incident field is therefore outgoing and vanishes, so Fourier uniqueness gives zero angular distribution. Duality proves density. Consequently any prescribed finite collection of angular jets at distinct points can be attained with arbitrarily small total radiated power, provided the source strengths are unrestricted. Choose smooth angular bumps with the desired jets and supports shrinking to those points, so their \(L^2\) norms tend to zero. Approximate them in the required \(C^m\) norms by physical dipole sums. The image of jet evaluation on the span is all the finite jet space by density. A fixed finite-dimensional right inverse corrects the approximation errors exactly with power tending to zero. This applies to complex coherent source strengths. Conjugation gives the corresponding statements for incoming Green probes.

## Indefinite relative powers on physical walls

Fix finitely many receiver jets (ordinary values suffice) and any integer \(s\ge1\). There are concentric planar Dirichlet disks with
\(\lambda_1(C)<\lambda_2(C)=\lambda_3(C)=k^2<\lambda_4(C)\) on their annular shell \(C\) such that the following holds on **every** nonempty open arc of the outer circle. Use the same finite sum of outward radial source dipoles on that arc for each obstacle. Write \(w_a,w_b\) for the two resulting far patterns, with the source approaching the outer wall from the common exterior. On the subspace where all the specified jets of **both** patterns are zero, the Hermitian form

\[
                       \|w_a\|_2^2-\|w_b\|_2^2                         \tag{2}
\]

has at least \(s\) positive directions and infinitely many negative directions (arbitrarily large negative definite subspaces). In particular the two opposite receivers can be exactly blind to either sign. The circles themselves distinguish every plane.

Scale \(k=1\). Write \(H_m=H_m^{(1)}\) and \(\gamma_m=\arg H_m\) with continuous phase on \(r>0\). Its derivative \(2/(\pi r|H_m(r)|^2)\) is positive. Choose a large inner radius \(a\), and the unique \(b>a\) with \(\gamma_1(b)-\gamma_1(a)=\pi\). Then \(b-a=\pi+O(a^{-2})\). The order-one radial solution with zeros at \(a,b\) has no intermediate zero, by phase monotonicity. Thus one is its first Dirichlet eigenvalue. The first radial level increases strictly with angular order, by the potential \((m^2-1/4)/r^2\) after conjugation by \(\sqrt r\). The order-zero second radial eigenvalue is at least \(4\pi^2/(b-a)^2-1/(4a^2)>1\) for large \(a\). The annular eigenvalue one is precisely the first doublet. [Hankel Wronskian](https://dlmf.nist.gov/10.5)

First use arbitrary dipole densities on the entire reporting circle. In angular order \(m\ge0\), the ratio of the two powers is

\[
 t_m=\left|
 \frac{J_m'(b)-[J_m(a)/H_m(a)]H_m'(b)}
      {J_m'(b)-[J_m(b)/H_m(b)]H_m'(b)}\right|^2 .
\]

Indeed mixed reciprocity differentiates the radial part of the usual native total at the source radius \(b\). Rotational symmetry removes the other orders for a pure harmonic source, and the Wronskian makes the denominator nonzero. Put \(A_m=(\log|H_m|)'(b)/\gamma_m'(b)\) and \(\Delta_m=\gamma_m(b)-\gamma_m(a)\). The native radial total at \(r\) is \(-i e^{-i\gamma_m(a)} |H_m(r)|\sin(\gamma_m(r)-\gamma_m(a))\). Differentiation at \(b\) therefore gives \(t_m=(\cos\Delta_m+A_m\sin\Delta_m)^2\).

For each fixed \(m\), the Hankel expansions and their derivatives give
\(\gamma_m'(r)=1-(4m^2-1)/(8r^2)+O(r^{-4})\) and \(A_m=-1/(2b)+O(b^{-3})\). Subtract the phase integral for \(m=1\), whose value is exactly \(\pi\). This yields

\[
 \Delta_m-\pi=-\frac{(m^2-1)\pi}{2a^2}+O_m(a^{-3}),\qquad
 t_m=1+\frac{(m^2-1)\pi}{2a^3}+O_m(a^{-4}).                       \tag{3}
\]

In particular any prescribed finite number of the orders \(m\ge2\) all have positive sign in (2) once \(a\) is sufficiently large. Order one has identical complex patterns for the two disks. At fixed \(a,b\), as \(m\to\infty\), \(J'_m(b)\sim (m/b)J_m(b)\) and \(H'_m(b)/H_m(b)\sim-m/b\). The inner disk correction \([J_m(a)/H_m(a)]H'_m(b)\) is \(O((a/b)^{2m}|J_m'(b)|)\), so \(t_m\to1/4\). Infinitely many mutually orthogonal orders give negative sign. The same high orders have different scattering coefficients for the two radii, proving the assertion for uncorrected planes. [Fixed-order expansions](https://dlmf.nist.gov/10.17) · [Large-order expansions](https://dlmf.nist.gov/10.19)

To impose the chosen jets, count their total number of complex scalar constraints on the pair of patterns as \(q\). Take at least \(s+q\) distinct positive orders in (3). Intersect their span with the kernel of the evaluations to retain at least \(s\) positive directions. Arbitrarily large negative subspaces survive these same constraints. Orthogonality of distinct Fourier orders makes both sign assertions definite on the indicated subspaces.

Finally the closure of pairs of patterns generated by point dipoles on any open arc contains all the pairs from full-circle dipole densities, in \(C^\infty(S^1)^2\). A continuous linear functional on the pair space, evaluated on the response to a single dipole at angle \(\varphi\), is real analytic in \(\varphi\). Indeed the disk multipliers above decay factorially at large \(m\), also after any fixed number of receiver derivatives. If the functional vanishes on an arc, it vanishes on the circle, then on all its density integrals. Hahn–Banach proves the closure assertion. On the finite-dimensional image of jet evaluation of the arc span, choose a fixed linear right inverse taking values in that span. It subtracts every approximant's jet error exactly and tends to zero when those errors tend to zero. Approximate bases of the selected positive and negative subspaces this way. Their finite Gram matrices converge, preserving strict definiteness.

Each individual obstacle satisfies its full positive radiation identity. Even the entire family of arc sources provides no sign ordering for (2) in this example. Equation (1) still requires a nonzero evaluation of a **relative** Cauchy probe to exclude the uncorrected orientation for a general pair. Indefiniteness of (2) does not decide that requirement.
