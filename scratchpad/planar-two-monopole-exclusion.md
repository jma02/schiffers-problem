# Two planar monopoles cannot produce the scattered field of a soft wall

Let \(k>0\), let \(p_1,p_2\) be distinct real points in the plane, and let \(c_1,c_2\) be nonzero complex numbers. The field
\[
 e^{ikd\cdot x}+\tfrac i4\sum_{j=1}^2 c_j H^{(1)}_0(k|x-p_j|)
\]
has no real \(C^1\) zero arc away from the two points. In particular, a plane-wave column of a nonempty bounded sound-soft obstacle cannot have the far field of two such monopoles. Equality of the far fields would first imply equality of the scattered waves near infinity and then up to a wall patch by unique continuation in the physical exterior with two points deleted.

Translate \(p_1\) to zero, rotate \(d\) to the first axis, scale to \(k=1\), and normalize the incident amplitude to one. Write \(x=(t,u)\), \(p_2=(a,b)\), and set
\[
 t^2+u^2=\rho^2,\qquad
 w^2=\rho^2-2at-2bu+a^2+b^2 .
\]
Near a real zero arc use the positive physical radii \(\rho,w\). Complexify both the total field and its real-space conjugate. With \(h_+(z)=iH_0^{(1)}(z)/4,\ h_-(z)=-iH_0^{(2)}(z)/4\) the two equations are
\[
 U_\pm=e^{\pm it}+C_\pm(\rho)+c_2^\pm h_{\pm,m}(w)=0,\qquad
 C_\pm=c_1^\pm h_\pm(\rho),\qquad c_j^+=c_j,\ c_j^-=\bar c_j .
 \tag{1}
\]
We use a single physical determination at the first site on \(\Re\rho>0\). At the second site the two kernels are continued along the same path in \(w^2\ne0\). Compared with a reference square root \(\Re w\ge0\), the half-turn index \(m\) can be any integer. The continuation formulas and the identity \(h_+-h_-=iJ_0/2\) give
\[
 h_{+,m}=(1-m)h_++m h_-,
 \qquad h_{-,m}=-m h_++(1+m)h_-.
 \tag{2}
\]
In particular their difference is independent of the sheet. Choose \(\alpha=e^{i\phi}\) such that \(\alpha c_2\) is purely imaginary. The combination \((\alpha U_++\bar\alpha U_-)/2\) gives
\[
 V=\cos(t+\phi)+B(\rho)+qJ_0(w)=0,\qquad
 B=(\alpha C_++\bar\alpha C_-)/2,\qquad 0\ne q\in\mathbb R.
 \tag{3}
\]
As \(J_0\) is even, this equation is single-valued in \(w^2\). On the right half-plane, including the two imaginary rays, the large-argument expansions are
\[
 h_\pm(w)=A_\pm w^{-1/2}e^{\pm iw}(1+O(|w|^{-1})),
 \quad A_-=\overline{A_+}\ne0 .
 \tag{4}
\]
Also \(|J_0(w)|\le e^{|\Im w|}\) by its circle integral. At zero \(h_\pm(w)/J_0(w)=-(2\pi)^{-1}\log w+O(1)\) on the reference determination. The continued quotient differs by \(-im/2\), so its real part tends to positive infinity uniformly over the sheets. [DLMF on analytic continuation](https://dlmf.nist.gov/10.11) [Asymptotics](https://dlmf.nist.gov/10.17) [Series at zero](https://dlmf.nist.gov/10.8)

## Continuing a common zero over a radial path

Parametrize a fixed nonzero \(\rho\)-fiber by \(s=t+iu\in\mathbb C^*\), so \(t=(s+\rho^2/s)/2,\ u=(s-\rho^2/s)/(2i)\). The holomorphic function \(V(\rho,s)\) is nonzero as a function of \(s\) on every fiber. Indeed take \(t=iT\) with \(T\to+\infty\) and either \(u^2=\rho^2-t^2\). Then \(w=O(\sqrt T)\) while the cosine grows like \(e^T/2\). Thus the zero fibers of \(V\) are discrete. On an alleged real zero arc of (1), a smaller arc lies on a complex analytic common-zero curve. For example restrict to a regular point of the reduced local curve \(V=0\), whose singularities are isolated, and apply the identity theorem on its smooth branch. Its projection to \(\rho\) is nonconstant by the discrete-fiber property. The arc therefore supplies a seed above some positive \(\rho_0\).

Start at \(\rho_0\), follow the positive real axis to a sufficiently large number \(L\), move vertically to \(L+i\), and then follow the ray \(\rho=R+i,\ R\ge L\). Both \(C_\pm\) are nonzero on this path. For positive real radii the Wronskian excludes a common zero of \(J_0,Y_0\), and (4) covers the vertical segment and horizontal tail once \(L\) is large. We show that a common-zero branch starting at the seed admits a continuous lift over the whole path, allowing ramification and all sheets at the second source. [Wronskian](https://dlmf.nist.gov/10.5)

Fix any finite base point \(\rho_*\) on this path. In a compact neighborhood where \(\rho,C_+,C_-\) stay nonzero, (3) gives
\[
 |\Im t|\le C+|\Im w|,\qquad |w|\le C\sqrt{1+|t|}.
 \tag{5}
\]
Consider a sequence of joint roots with \(|t|\to\infty\) in this neighborhood. Then \(t/|t|\) approaches one of the real unit signs along a subsequence, \(u/t\to\pm i\), and \(w^2/t\to-2(a\pm ib)\). If \(b\ne0\), or if \(b=0\) and \(w^2/|t|\) tends to a negative number, then \(|\Im w|\asymp\sqrt{|t|}\). One term of (4) grows exponentially and the other decays. Thus \(|J_0(w)|\to\infty\) and (3) forces \(|\Im t|\to\infty\). In the equation (1) with the decaying incident term, the last term must have magnitude bounded above and away from zero, since \(C_\pm\) have these bounds. This is impossible by (2). When the coefficient of the growing Hankel term is nonzero it has integer magnitude at least one and the other coefficient has at most twice its magnitude. When it vanishes the remaining coefficient equals one.

The only possible escape is therefore \(b=0,\ w^2/|t|\to 2|a|>0\). Here
\[
 |\Im w|\le C(1+|\Im t|)/\sqrt{|t|}
\]
from the imaginary part of \(w^2=\rho^2-2at+a^2\) and \(\Re w\asymp\sqrt{|t|}\). Equation (5) bounds \(|\Im t|\), and (4) yields \(J_0(w)\to0\). Consequently \(\cos(t+\phi)+B(\rho)\to0\) along any such escape. This provides barriers of arbitrarily large \(|\Re t|\) uniform near \(\rho_*\). In detail, \(|\Im t|\) on an escaping sequence has a uniform bound \(M\) by the preceding estimates. Choose a real phase \(\theta\) such that \(\cos(\theta+\phi+iv)\ne-B(\rho_*)\) for every \(|v|\le M\). Such a phase exists since the complex solutions of the cosine equation have finitely many real parts modulo \(2\pi\). The minimum separation is positive. Shrink the neighborhood so that \(B(\rho)\) varies by less than half this separation. For all sufficiently large positive and negative integers \(j\), there is no joint root in this neighborhood on \(\Re t=2\pi j+\theta\). Otherwise the preceding escape estimates and compactness contradict the separation. In the nonescaping cases all large cuts work. Thus a continuous branch over a path ending at any finite \(\rho_*\) stays between two finite cuts near that endpoint: choose cuts beyond its value on first entering a sufficiently small terminal neighborhood. By (5) this bounds \(t\), and hence \(s\) stays in a compact subset of \(\mathbb C^*\).

For completeness, these bounds also control logarithmic ramification at a finite endpoint. After the cuts, the cluster set of \(s\) of the continuous branch is connected, compact, and contained in the discrete zero fiber \(V(\rho_*,s)=0\). Thus \(s\) has a single limit. There \(w^2\ne0\), since at \(w=0\) the uniform logarithmic divergence established after (4) contradicts (1) with bounded \(t\). Near the limit, one local logarithm suffices and the reached sheet stays fixed. The common-zero germ there contains the branch and has finite projection locally: no one-dimensional component is vertical by (3), and local Weierstrass preparation or a Puiseux parameter gives continuations over the next portion of the base path. This proves the lifting assertion. Formally take a maximal extension of a continuous lift on a half-open path interval, ordered by extension; a chain has its union as an upper bound. The endpoint argument extends any lift ending before the prescribed path ends. The same argument starts a lift at a ramified seed via its local Puiseux parameter.

## Escape on the displaced radial ray

On the tail \(\rho=R+i\), (4) gives \(|C_\pm|\asymp R^{-1/2}\) and \(B=O(R^{-1/2})\). All joint roots obey \(|w|\ge c\sqrt R\) for large \(R\). In fact if \(b\ne0\) and \(|w|/R\to0\), the equation for \(w^2\) implies \(|t|\gtrsim R^2\), \(u/t\to\pm i\), and \((a\pm ib)t/R^2\to1/2\). Here \(|\Im t|\gtrsim R^2\), contradicting (3) and \(|\Im t|\le C+|\Im w|\). If \(b=0\) and \(|w|/\sqrt R\to0\), then \(t=(\rho^2+a^2-w^2)/(2a)\) has \(|\Im t|\asymp R\), again excluded by the same inequality. These arguments cover every line of centers.

We record two alternatives for arbitrary sequences of joint roots on this ray.

* If \(|\Im t|\) stays bounded, the distance of \(\Re t\) to the fixed lattice \(\arg(c_2)+(\pi/2)\mathbb Z\) tends to zero. In (1) the two terms \(c_2^\pm h_{\pm,m}\) then have magnitudes bounded above and below, and their ratio differs by \(o(1)\) from \(e^{2it}\). When \(|\Im w|\) stays bounded, both reference Hankel terms are \(o(1)\), so by (2) the difference \(h_{+,m}-h_{-,m}=o(1)\) and their ratio tends to one. If \(|\Im w|\to\infty\), one reference term dominates the other in ratio. Its coefficients in both expressions (2) must be nonzero since the other term alone would tend to zero. Their ratio is a nonzero real number of absolute value between \(1/2\) and \(2\), up to an \(o(1)\) error uniform in \(m\). Multiplication by \(c_2/\bar c_2\) gives exactly the lattice assertion. The alternatives for \(\Im w\) exhaust every subsequence by extraction.

* If \(|\Im t|\to\infty\), then
\[
 |\Im t|=\tfrac12\log R+O(1),\qquad
 \operatorname{dist}(\Re t-R,\ \arg(-c_1 A_+)+2\pi\mathbb Z)\longrightarrow0.
 \tag{6}
\]
Indeed (3) gives \(|J_0(w)|\asymp e^{|\Im t|}\), so \(|\Im w|\to\infty\). If the coefficient of the dominant reference Hankel were nonzero in both expressions (2), the ratio of their magnitudes would stay between fixed positive constants. This contradicts (1), since one incident exponential grows while the other and both \(C_\pm\) tend to zero. The coefficient therefore vanishes precisely in the equation with weak incident \(E=e^{\epsilon it}\), \(\epsilon\in\{+1,-1\}\). Its reference Hankel term is the small one with coefficient one. Its magnitude is \(O(e^{-|\Im t|}/|w|)\), by the product estimate from (4) and the comparability of the large reference term to \(J_0(w)\). Hence \(C_\epsilon/E\to-1\). Applying (4) at \(\rho=R+i\) proves both assertions of (6); the phases for the two possible signs agree after multiplying their arguments by \(\epsilon\).

Along our continuous lift for all sufficiently large \(R\), the value \(|\Im t|=\frac14\log R\) never occurs by (6). Thus the lift stays strictly on one side of this threshold. Below it, \(|\Im t|\) stays bounded, since any unbounded subsequence contradicts (6). Above it (6) applies everywhere. In the first case continuity and separation of the fixed lattice give \(\Re t=O(1)\); in the second they give \(\Re t-R=O(1)\). In both cases \(|t|=O(R)\), whence also \(u=O(R)\) and
\[
 w^2=R^2+O(R).
\]
The reference root \(w=R+O(1)\) now stays in the right half-plane and the continued sheet has one fixed index on the whole remaining ray. Both \(h_{\pm,m}=O(R^{-1/2})\) there by (2) and (4). Both \(C_\pm\) also tend to zero, whereas at least one of the incident exponentials in (1) has modulus at least one. This contradiction proves the assertion.

The proof uses the scalar equation (3), obtained by removing the logarithmic part at one of exactly two monopoles. For three sites of arbitrary independent phases that cancellation still leaves an additional angular logarithm.

## Two monopoles in every even dimension

Let \(n=2\nu+2\) with integer \(\nu\ge1\), and retain \(k=1\) by rescaling. The physical and conjugate radial kernels and their regular difference are constant multiples of
\[
 h_\pm(w)=\pm i c_\nu w^{-\nu}H_\nu^{(1,2)}(w),
 \qquad j_\nu(w)=w^{-\nu}J_\nu(w),\qquad c_\nu>0 ,
\]
where the first and second Hankel functions correspond to the plus and minus signs respectively. Here \(j_\nu\) is even entire, \(j_\nu(0)\ne0\), and is a real constant times the sphere average of a plane wave, so \(|j_\nu(w)|\le C e^{|\Im w|}\). Formula (2) holds unchanged because the parity factors of the integer-order Hankel functions cancel with that of the radial prefactor. In (3) use \(qj_\nu(w)\). Formula (4) holds with \(w^{-p}\) in place of \(w^{-1/2}\), \(p=\nu+1/2\). These facts follow from the same continuation and asymptotic formulas linked above.

Take a fixed two-plane parallel to \(d\) and to \(p_2-p_1\), choosing an arbitrary second perpendicular direction if these vectors are parallel. On any affine translate write \(x-p_1=(t,u,z_0)\) with constant normal offset \(z_0\), and \(\eta=|z_0|\). Then \(t^2+u^2=\rho^2-\eta^2\), while \(w^2=\rho^2-2at-2bu+a^2+b^2\) still holds. In the fiber coordinate \(s=t+iu\) replace \(\rho^2/s\) by \((\rho^2-\eta^2)/s\). A nontrivial zero arc in that plane has a seed with \(\rho_0>\eta\), since \(\rho=\eta\) occurs only at the origin of the real coordinate plane. The radial path can thus avoid both fiber degeneracies \(\rho=\pm\eta\). All bounded-base escape estimates in (5) and at the collinear barriers apply verbatim with these kernels. If \(|\Im w|\asymp\sqrt{|t|}\), one Hankel still grows exponentially relative to any power of \(w\).

At a bounded endpoint there is one change. For \(w^2\to0\), set \(D=w^2\). The real part of the quotient by \(j_\nu(w)\) on every sheet satisfies
\[
 \Re\,\frac{h_{\pm,m}(w)}{j_\nu(w)}
 =K_\nu\Re(D^{-\nu})+
 O\!\left(|D|^{1-\nu}+|\log|D||+1\right),
 \qquad K_\nu\in\mathbb R\setminus\{0\}.
\]
Indeed the Laurent polynomial and logarithm in the integer-order expansion of \(Y_\nu\) have real coefficients in this quotient, and the sheet shift is a purely imaginary constant. If a continuous bounded joint branch approached \(D=0\), (1) and \(j_\nu(0)\ne0\) would bound this real part. Hence \(\cos(\nu\arg D)\to0\). The continuous arguments of \(D\) on the circle are eventually trapped in one of finitely many disjoint narrow arcs. Thus their continuous lift to real arguments stays bounded and a single local determination in this sector applies for the remainder of the approach. Its pole of order \(\nu\) in \(D\) now contradicts boundedness. This proves continuation at every finite base endpoint with the same compactness and discrete-fiber argument.

On \(\rho=R+i\) the geometric proof \(|w|\gtrsim\sqrt R\) is unchanged. In the high-imaginary-part alternative the small Hankel kernel is \(O(e^{-|\Im t|}|w|^{-2p})\), by its product with the large one. Thus \(|\Im t|=p\log R+O(1)\), with the same phase lattice in (6). The threshold \((p/2)\log R\) yields \(|t|=O(R)\) exactly as before. Both kernels now decay as \(O(R^{-p})\) on the eventual fixed sheet, an impossibility.

Every open \(C^1\) hypersurface patch would yield a prohibited arc on one such affine plane. If at some patch point the normal has nonzero projection on the fixed two-plane, use the transverse intersection. Otherwise \(d\) is tangent throughout the patch, so it contains a short real segment parallel to \(d\) by a local graph parametrization. Hence the zero set has no open real hypersurface patch in any even dimension. In odd dimensions arbitrary finite point multipoles are already excluded. [Odd-dimensional multipole theorem](finite-point-source-exclusion.md)

## What a single measured column implies about point singularities

For a nonempty physical obstacle with connected exterior in any \(n\ge2\), its measured far field in an individual direction can never be a sum of at most two functions \(\gamma_j e^{-ik\theta\cdot p_j}\) with real sites \(p_j\). Two nonzero distinct sites are covered above and by the odd-dimensional theorem. At a single site, a suitable real phase of the scattered wave is the regular imaginary fundamental solution times a real coefficient. The zero-length carrier theorem therefore excludes it even in even dimensions. The empty sum is ruled out by Rellich uniqueness and the nonvanishing incident trace. [Single-site and zero-length carrier argument](finite-point-source-exclusion.md)

In particular any single-valued continuation of a physical scattered column to the complement of at most two real points must have, at some puncture \(p_j\),
\[
 \limsup_{r\downarrow0}r^{\,n-1}\max_{|x-p_j|=r}|u^s(x)|>0 .
\]
Otherwise the singular spherical harmonic coefficient of each degree \(\ell\ge1\) vanishes at each puncture: its irregular radial branch has leading size \(r^{2-n-\ell}\), including \(r^{-\ell}\) in dimension two, whereas the assumed bound is \(o(r^{1-n})\). After subtraction of the degree-zero fundamental singularities all radial coefficients are regular, giving removable singularities. For example extend the regular spherical expansion from a sufficiently small fixed sphere; its Dirichlet solution in that ball agrees in the punctured ball by equality of every radial coefficient (choose the sphere below the first Dirichlet eigenfrequency). The outgoing entire remainder vanishes. This would be precisely a field of at most two monopoles, which was excluded. This restriction applies to a possible single-column collision as well; arbitrary obstacles supply no general continuation across their walls to such a two-point complement.

## Arbitrary finite-order multipoles at one site

In every dimension \(n\ge2\) the scattered column cannot be the outgoing field of a finite-order point distribution at a single real site, regardless of the phases of its coefficients. Subtract point-supported contact terms invisible in the exterior field and use the harmonic decomposition of its differential operator. In coordinates centered on the site the exterior scattered field is
\[
 W_+(x)=\sum_{\ell=0}^L P_\ell(x)
        (\rho^{-1}\partial_\rho)^\ell h_+(\rho),
 \qquad \rho^2=x\cdot x ,
\]
where \(P_\ell\) are homogeneous harmonic polynomials of degree \(\ell\), \(P_L\ne0\), and \(h_+\) is the outgoing radial kernel in the dimension at issue. For \(W_-\) use the conjugate polynomials and incoming radial kernel. The formula follows by contraction of radial derivatives with the trace-free coefficient tensors of \(P_\ell\). The case of zero exterior scattered field is immediate by the incident trace. Work at \(k=1\).

Take a real transverse unit \(e\perp d\). For \(n\ge3\) choose it so that \(P_L(d+ie)\) and \(P_L(d-ie)\) are both nonzero. Indeed the real unit sphere in \(d^\perp\) is a maximal totally real uniqueness set in the complex unit quadric. If one restriction vanished identically there, homogeneity would imply vanishing of \(P_L\) on the complex null cone by parametrizing its open set where the \(d\)-coordinate is nonzero. The irreducible quadric \(x\cdot x\) would divide \(P_L\), violating the harmonic decomposition. For \(n=2\), at least one of \(P_L(d+ie),P_L(d-ie)\) is nonzero by the two linear factors of the null cone and the same harmonic decomposition. Thus at *either* sign at least one of \(P_L,\bar P_L\) is nonzero, which suffices below.

In affine planes parallel to \(d,e\), retain \(x=td+ue+z_0\), \(\eta=|z_0|\), and \(s=t+iu\). A wall patch would again give a nontrivial real arc in some such plane. On \(\rho>\eta\), the expressions for \(W_\pm\) in these coordinates are finite Laurent polynomials in \(s\) with holomorphic coefficients in \(\rho\), since \(t=(s+(\rho^2-\eta^2)/s)/2\) and \(u=(s-(\rho^2-\eta^2)/s)/(2i)\). The multiplication of the two wall equations gives the Laurent polynomial equation
\[
 Q(\rho,s)=W_+(\rho,s)W_-(\rho,s)-1=0 .
\]
It is not identically zero as a polynomial over radial functions: evaluate it at large real \(\rho\) and \(u=0,\ t=\sqrt{\rho^2-\eta^2}\), where both scattered fields decay. A possible real arc with constant \(\rho>\eta\) is also excluded, even on exceptional fibers where \(Q\) vanishes identically. Namely \(e^{it}=-W_+(\rho,s)\) cannot hold throughout the punctured complex \(s\)-plane since one side has an essential singularity at infinity and the other is Laurent polynomial. We may therefore take a seed on a nonvertical complex common-zero branch, by the identity theorem on a regular germ of the complex equations. More explicitly start at a regular point of the reduced zero set of \(e^{it}+W_+\) in the slice, then apply the identity theorem to its conjugate field as in the two-monopole proof.

Continue this branch over the real radial path \(\rho\in[\rho_0,\infty)\). Here one may use a projective polynomial curve in \(s\in\mathbb P^1\) near each finite base point \(\rho_*>\eta\). Clear Laurent powers in \(Q\), homogenize, and remove any power of \(\rho-\rho_*\) common to all coefficients. The curve then has finite fibers locally, and its branches have Puiseux parametrizations, including at \(s=0,\infty\). If a common-zero branch approached such an angular endpoint, \(t\) would have a pole in the Puiseux parameter since \(\rho_*^2-\eta^2\ne0\). On the punctured germ \(e^{it}\) equals the meromorphic function \(-W_+\), which precludes such a pole. Thus every reached angular endpoint is ordinary. Both wall equations persist by analyticity across each finite ramification. The local path lifting argument above now gives a continuous joint root for all real \(\rho=R\ge\rho_0\).

Write \(p=(n-1)/2\). On the real ray the radial derivatives have leading form
\[
 (\rho^{-1}\partial_\rho)^\ell h_\epsilon(R)
  =A_\epsilon(\epsilon i)^\ell R^{-p-\ell}
     e^{\epsilon iR}(1+O(R^{-1})),\qquad \epsilon=\pm1 .
\]
This follows from the fixed-order Hankel derivative recurrence, or directly from the odd-dimensional radial expression. In particular \(|W_\pm|\le C R^{-p}(1+|t|/R)^L\) since \(|u|\le R+|t|\). From the two wall equations, one of the incident exponentials has modulus at least one. Thus \(L=0\) is impossible directly, and for \(L>0\) we must have \(|t|/R\to\infty\). The same estimate bounds \(|\Im t|\le C+L\log(1+|t|/R)\), so \(t/|t|\) approaches the two real signs and \(u/t\) approaches the two values \(\pm i\). By continuity on the full ray both signs eventually have fixed limits.

For this limiting sign of \(u/t\), choose \(\epsilon\) so that the corresponding top polynomial \(P_L^\epsilon\), equal to \(P_L\) or \(\bar P_L\), does not vanish at \(d+( \lim u/t)e\). Then
\[
 W_\epsilon
 =K_\epsilon\,R^{-p}(t/R)^L e^{\epsilon iR}(1+o(1)),
 \qquad K_\epsilon\ne0.
\]
The top polynomial evaluated on \(x/t\) tends to its stated nonzero value; every term of smaller degree loses a factor \(O(R/|t|)\). The phase of \(t^L\) has a limit. Therefore \(e^{\epsilon i(t-R)}\), after division by its magnitude, tends to a nonzero constant on the unit circle. Continuity confines \(\Re t-R\) to one bounded interval about a fixed phase congruence, giving \(\Re t=R+O(1)\). This is incompatible with \(|t|/R\to\infty\) and \(t/|t|\to\pm1\). It proves the one-site theorem. In particular a scattered wave continuing off a *single* real puncture must have superalgebraic growth along some sequence approaching that puncture; finite-power growth implies a finite-order distributional extension and hence a point multipole representation as in the [odd-dimensional argument](finite-point-source-exclusion.md).

## Strict data distance from every pair of monopoles

Let \(A\) be the measured physical far field for one plane incidence and any admissible nonempty sound-soft obstacle, and put \(\psi_x(\theta)=e^{-ik\theta\cdot x}\). In every dimension \(n\ge2\),
\[
 \inf_{p,q\in\mathbb R^n,\ a,b\in\mathbb C}
       \|A-a\psi_p-b\psi_q\|_{L^2(S^{n-1})}>0.
\]
No bounds on the putative strengths, site separation or site locations are required. To see this, take any strongly converging sequence of such sums and pass to subsequences. Use normalized sphere measure. When \(|p-q|\ge\delta>0\), the two normalized probes have a uniformly positive least Gram eigenvalue: their correlation has modulus strictly less than one for each nonzero displacement by strictness in the triangle inequality, tends to zero at infinity by spherical Fourier decay, and depends continuously on displacement. Thus the strengths are bounded. A site escaping to infinity has probe converging weakly to zero by the same Fourier decay for \(L^1\) spherical densities. Taking subsequential limits, every strong limit in this case is a sum of at most two probes at bounded limiting sites.

If \(r=|q-p|\to0\) with \(r>0\), take a subsequence with \((q-p)/r\to v\) of unit length. Factor out \(\psi_p\) and use the basis \(1,(\psi_{q-p}-1)/r\); its second member converges uniformly to \(-ik\,\theta\cdot v\). These limiting functions are independent, so the two new coefficients remain bounded. If \(p\) escapes, the weak limit is zero by uniform convergence of this basis and weak convergence of the modulated limiting functions. At a bounded limiting \(p\), the strong limit is \(\psi_p(a+b\,\theta\cdot v)\) for constants \(a,b\). Coincident sites at infinitely many indices reduce to the one-probe case. Thus all possible limits are two monopoles, one point monopole plus a directional dipole, or zero. Each is excluded for \(A\) by the preceding results. The positive distance depends on the measured column.
