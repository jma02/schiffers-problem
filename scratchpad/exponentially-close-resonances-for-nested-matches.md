# Fixed nested matches require exponentially close exterior resonances

Fix a bounded smooth sound-soft obstacle \(K\) with connected exterior in \(\mathbb R^n,\ n\ge2\). Let \(D\) be a fixed bounded \(C^1\) obstacle with connected exterior and \(K\Subset D^\circ\). Denote by \(\operatorname{Res}(K)\) its **inner obstacle's** outgoing Dirichlet scattering resonances in the physical continuation below the positive real wavenumber axis, counted with algebraic multiplicity.

For every \(m\ge1\) and every positive angular separation \(\sigma\), there are \(c>0\) and \(k_0<\infty\) such that the following holds. If the two obstacles have the same full complex far fields for \(m\) individual plane waves at one \(k\ge k_0\), with mutually \(\sigma\)-separated real incident directions, then
\[
 k^2\in\operatorname{spec}(-\Delta^D_{D^\circ\setminus K}),\qquad
 \#\{\lambda\in\operatorname{Res}(K):|\lambda-k|<e^{-ck}\}\ \ge m .
\]
The first inclusion has shell multiplicity at least \(m\). For \(m=1\) the direction can be arbitrary. No trapping or resolvent assumption on either obstacle enters this assertion.

In particular, if the exterior of \(K\) has no resonances in \(0\ge\operatorname{Im}\lambda\ge-e^{-\varepsilon\operatorname{Re}\lambda}\) for all sufficiently large \(\operatorname{Re}\lambda\), for each \(\varepsilon>0\), then only finitely many pairs of wavenumber and direction distinguish neither obstacle. The same finiteness follows when the physical plane-wave conormal on \(K\) grows subexponentially, uniformly in direction. If isolated exponentially long-lived resonances occur, \(m\) separated illuminations still exclude a high-frequency match unless at least \(m\) resonances occur in the same exponentially small disk. All constants can depend on the fixed pair, \(m\) and \(\sigma\).

## A complex evaluation on the real outer zero wall

If the pair never matches, the implication is vacuous. Otherwise, one matching wave at any frequency makes the total field of \(K\) vanish on \(\partial D\), by uniqueness in the common exterior. For any reference direction \(d_*\), choose \(e\perp d_*\) and a maximizer \(x_*\) of \(e\cdot x\) on \(D\). Here \(\nu_D=e\) and \(d_*\) is tangent. For all \(y\in K\), the unit vectors \(v=(x_*-y)/|x_*-y|\) satisfy \(v\cdot e\ge c_0>0\), by the strict transverse support gap. Consequently \(d_*\cdot v<1-c_1\). A regular real-analytic open wall patch can be chosen as close to \(x_*\) as desired. Indeed a nontrivial real quadrature of the one matching total is real analytic in the exterior of \(K\), vanishes on \(\partial D\), and cannot have zero gradient on a whole relatively open wall patch by boundary Cauchy uniqueness. Near a regular zero the wall is its analytic implicit graph. [Real support-gap proof and the \(C^1\) wall argument](transverse-support-gap-for-fixed-enclosures.md)

Choose an analytic curve \(x(s)\) within this patch, \(s\) real near zero, whose unit tangent \(w=x'(0)\) is arbitrarily close to \(d_*\). For a sufficiently short fixed \(\tau>0\) set \(z=x(-i\tau)\). For the analytic distance
\[
     r_y(z)=\sqrt{(z-y)\cdot(z-y)}
\]
use the branch positive at \(x(0)\). It exists on a common complex chart for all \(y\in\partial K\), has real part bounded below, and lies in a fixed sector about the positive real axis. Taylor expansion gives \(-\operatorname{Im} z=\tau w+O(\tau^2)\) and \(-\operatorname{Im}r_y(z)=\tau w\cdot(x(0)-y)/|x(0)-y|+O(\tau^2)\), uniformly in \(y\).

For a tuple of distinct limiting directions \(d_1^*,\ldots,d_m^*\), make this construction separately with \(d_*=d_i^*\). By first choosing the patch sufficiently close to the support point, and then \(\tau_i\) small, there are \(z_i\) and positive \(\eta\) such that for nearby tuples \(d_1,\ldots,d_m\),
\[
  -\operatorname{Im}(d_i\cdot z_i)\ \ge\
        -\operatorname{Im}r_y(z_i)+\eta\quad(y\in\partial K),
 \qquad
  -\operatorname{Im}(d_i\cdot z_i)\ \ge\
        -\operatorname{Im}(d_\ell\cdot z_i)+\eta\quad(\ell\ne i).
\]
The latter inequalities use \(d_i^*\cdot d_\ell^*<1\). The first inequalities are exactly the transverse support gap. A finite covering of the compact \(\sigma\)-separated tuple set gives uniform constants in estimates below.

For a simultaneous match let \(Q_a=\sum_\ell a_\ell\partial_\nu U_K(\cdot;k,d_\ell)\), with \(a\in\mathbb C^m\). The outgoing single-layer representation and the zero wall give on every chosen curve, also after analytic continuation,
\[
 \sum_{\ell}a_\ell e^{ik d_\ell\cdot z_i}
       =\int_{\partial K}\Phi_k^+(r_y(z_i))Q_a(y)\,dS_y .
\]
For each fixed \(k\), the layer integral is holomorphic in the curve parameter on a common disk. The distances stay away from zero and their real parts stay positive throughout the disk, so the Hankel branch is single-valued and the integrands have a uniform bound on every smaller closed disk. The identity theorem continues the real zero-wall identity there. On the selected compact sector the fixed-order Hankel expansion gives \(|\Phi_k^+(r)|\le C k^{(n-3)/2}e^{-k\operatorname{Im}r}\) for large \(k\). [Outgoing Hankel expansion, DLMF 10.17.5](https://dlmf.nist.gov/10.17.E5)

Choose \(i\) with \(|a_i|=\|a\|_\infty\). The sum of the magnitudes of the other terms is at most \((m-1)e^{-\eta k}\) times the magnitude of the \(i\)th term. The first phase inequality bounds the layer by \(C k^{(n-3)/2}e^{-k\operatorname{Im}(d_i\cdot z_i)-k\eta}\|Q_a\|_2\). Dividing both sides by the dominant exponential gives, after decreasing \(c>0\),
\[
                   \|Q_a\|_{L^2(\partial K)}\ge e^{ck}\|a\|_2 .
\]
This conclusion concerns the whole span of the measured columns. It follows for \(m=1\) from the same calculation without off-diagonal terms.

## From conormal growth to a cluster of poles

Let \(P\) be the self-adjoint exterior Dirichlet Laplacian, \(h=1/k\), \(R(z,h)=(h^2P-z)^{-1}\) continued with the outgoing convention near \(z=1\). Take \(\zeta,\chi\) smooth cutoffs, \(\zeta=1\) near \(K\), \(\chi=1\) on the support of \(\zeta\) and on a fixed collar, and \(0\le\chi\le1\). For the incident sum \(I_a=\sum a_j e^{ikd_j\cdot x}\) the outgoing function \(v_a=U_a-(1-\zeta)I_a\) has zero Dirichlet data and \(v_a=R(1+i0,h)f_a\), where \(f_a\) is supported on the transition of \(\zeta\) and \(\|f_a\|_2\le C h\|a\|_2\). On the fixed collar \(v_a=U_a\) solves the homogeneous Helmholtz equation. Fixed smooth Dirichlet boundary estimates there and the trace theorem give \(\|Q_a\|_2\le C(1+k)^M\|\chi v_a\|_2\), for example by the local \(H^2\) estimate on a smaller collar. Thus, reducing \(c\), the map \(a\mapsto\chi R(1+i0,h)\chi f_a\) is bounded below by \(e^{c/h}\|a\|_2\).

Here is the pole count with the exponential scale kept explicit. Write \(r=e^{-\gamma/h}\), for a fixed \(0<\gamma<c\), and suppose there are fewer than \(m\) resonances, with algebraic multiplicity, in the energy disk \(|z-1|<4r\). Use exterior complex scaling outside the support of \(\chi\) with a fixed small positive angle. Near energy 1 the cutoff scaled resolvent agrees with the meromorphic continuation of the physical cutoff resolvent. For a pole \(z_0\) let \(E_0\) be the range of the scaled Riesz projection. On \(E_0\) the scaled operator is \(z_0 I+N_0\) with \(N_0\) nilpotent, and the resolvent on the complementary spectral subspace is holomorphic at \(z_0\). Every negative Laurent coefficient of the cutoff resolvent at \(z_0\) thus takes its values in \(\chi E_0\), whose dimension is at most the algebraic multiplicity. Let \(\Pi\) be the orthogonal projection in the physical \(L^2\) space onto the span of these cutoff subspaces for the poles in the disk. Its rank is less than \(m\), and
\[
                T(z)=(I-\Pi)\chi R(z,h)\chi
\]
is holomorphic in this disk. The projection is fixed while \(z\) varies. It may depend on \(h\), since the maximum principle used below is applied separately at each \(h\). The local analytic change \(\lambda=h^{-1}\sqrt z\) preserves algebraic multiplicity. [Nedelec, resonance multiplicity via complex scaling](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/multiplicity-of-resonances-in-black-box-scattering/665016FF95B7B59046CFB1CD95E9EEF6)

There is a circle centered at 1 of radius between \(r\) and \(2r\) at distance at least \(g=r/(4m+4)\) from every pole. Each of the at most \(m-1\) poles in \(4r\) rules out an interval of radii of length at most \(2g\). Poles outside are farther away. Lafontaine–Spence–Wunsch, Lemma 2.1, gives the black-box Weyl exponent \(n^\#=n\) for the exterior Dirichlet Laplacian. Their Theorem 3.2 allows any positive exclusion scale \(g(h)\) and on this circle gives \(C\exp(C h^{-n}\log(1/g))\le\exp(C' h^{-L})\) with \(L=n+1\). The orthogonal projection has norm at most one, so the holomorphic compression \(T\) obeys the same bound inside by the maximum principle for scalar matrix elements. Self-adjointness on the physical upper half-plane gives \(\|T(z)\|\le1/\operatorname{Im}z\) there.

Apply their Theorem 3.1 on the box of horizontal half-width \(2a\), \(a=r/4\), and vertical heights \(-h^{-L}\delta,\delta\), where \(\delta=r h^{2L}\). This box is strictly inside the circle for small \(h\), and \(a^2/(h^{-3L}\delta^2)=h^{-L}/16\to\infty\). Its conclusion is \(\|T(1)\|\le C''/\delta\). Since \(\operatorname{rank}\Pi<m\), choose a unit \(a'\in\mathbb C^m\) with \(\Pi\chi R(1+i0,h)\chi f_{a'}=0\). Then
\[
      e^{c/h}\le\|T(1) f_{a'}\|_2
      \le C h^{1-2L}e^{\gamma/h},
\]
which is impossible for small \(h\). Thus at least \(m\) resonances occur in \(|z-1|<4r\). Returning to outgoing wavenumber \(\lambda=h^{-1}\sqrt z\) and absorbing the factor \(O(h^{-1})\) into a smaller exponent proves the claim. [Lafontaine, Spence and Wunsch, Lemma 2.1 and Theorems 3.1 and 3.2](https://www.math.univ-toulouse.fr/~dlafonta/papers/CPAM_LSW20.pdf)

The shell restrictions of the measured totals are independent Dirichlet eigenfunctions by exterior unique continuation and independence of the incoming plane-wave atoms at infinity. Below any fixed threshold there are only finitely many possible frequencies and at each one at most the shell multiplicity many directions. Exponentially accurate trapped quasimodes can occur for some smooth obstacles, so the pole condition alone does not exclude all nested matches. [Quasimodes, strong trapping and elliptic cavities](https://discovery.ucl.ac.uk/id/eprint/10088265/1/Smyshlyaev_18m1234916.pdf)

## The resonance count for an entire list, including crossing obstacles

Fix \(L\ge2\) pairwise distinct smooth solids \(K_1,\ldots,K_L\), each with connected wall and exterior. The solids may cross. If they all give the same far fields for the \(m\) separated incident directions at sufficiently large \(k\), there are nonnegative integers \(r_1,\ldots,r_L\) with \(\sum_jr_j=m\) such that
\[
   \#\{\lambda\in\operatorname{Res}(K_j):|\lambda-k|<e^{-ck}\}
      \ \ge\ m-r_j\qquad(1\le j\le L).
\]
The constants depend on this fixed set of candidate walls, \(m\), and the angular separation. Consequently the sum of the near-real resonance multiplicities over the candidates is at least \((L-1)m\). For one incident direction, at most one candidate can lack an exponentially close resonance. For a strict nested chain one assigns all \(m\) to the largest obstacle, so every other candidate requires at least \(m\) such resonances.

To prove the general assertion, for a limiting incident direction \(d_i^*\) select an \(e_i\perp d_i^*\). In the union of the \(L\) obstacles maximize \(x\cdot e_i\), and among maximizers minimize \(x\cdot d_i^*\). Choose a point \(x_i\) attaining both extrema. If two matching candidates contain \(x_i\), their boundary tangent planes agree, their outward normals are \(e_i\), and their exterior sides above the graphs belong to their unbounded common exterior. The same-side contact theorem identifies their whole connected walls, contradicting distinctness. Thus exactly one candidate can own \(x_i\); count this direction toward its \(r_j\). The compactness argument here may assume at least one common matching wave exists, since otherwise the implication is empty. [Exposed same-side contact](../Schiffer_Ansh/scratchpad/contact-audit.md) · [Two-obstacle extreme-point argument](upstream-support-point-for-arbitrary-fixed-pairs.md)

Every other candidate \(K_j\) is a positive distance from \(x_i\). The backwards ray \(x_i-\ell d_i^*\), \(\ell>0\), cannot meet its material, since all its points have maximal \(e_i\)-height and a strictly smaller \(d_i^*\)-coordinate. Thus
\[
   \max_{y\in K_j}d_i^*\cdot (x_i-y)/|x_i-y|<1 .
\]
There are only finitely many nonowners. The tangent near \(d_i^*\) and complex point \(z_i\) may therefore be chosen with a single strict decay margin for **all** of them. Indeed near \(x_i\) the owner's exterior in direction \(e_i\) exits above the global support height before leaving the neighborhood from which every nonowner is absent. Under a match, the total field of each nonowner vanishes on this owner patch. At least one such field supplies an open real-analytic subpatch as above.

For a fixed nonowner index \(j\), restrict incident coefficient vectors to the directions it did not own. The same analytic evaluations give an exponential lower bound on its entire \(m-r_j\) dimensional input space. The pole-count proof applies separately to its exterior Dirichlet resolvent. Construct the ownership choices at each limiting tuple, then keep the resulting fixed patches throughout a small open neighborhood of that tuple. Every transverse comparison used in evaluating the complex waves is strict there. A finite cover of the separated configuration space supplies uniform \(c,k_0\), though the \(r_j\) can depend on the chosen neighborhood.

Different supporting planes can strengthen the count for the same illumination. At a reference direction \(d_i^*\), suppose two choices of transverse supporting normal and upstream point have different owners. For each candidate \(j\) one can then choose a point owned by someone else. Direction \(i\) contributes a large column to **every** candidate. For other directions choose just one owner as before. Use one complex evaluation per contributing direction for each fixed candidate. The same diagonal estimate proves a lower bound equal to the number of such directions for that candidate. All the chosen strict margins persist locally. If \(b\) of the reference directions have two different owners, the sum of the lower bounds on this neighborhood is \((L-1)m+b\). For a pair and one reference direction this applies whenever neither projected convex hull in \(d^\perp\) contains the other. The two strict support inequalities then give the two owners.

## A scale restriction for three or more arbitrarily trapping obstacles

Fix \(L\ge3\) smooth obstacle templates \(A_1,\ldots,A_L\) with connected walls and exteriors. Write a configuration as \(K_j=t_j+s_j O_j A_j\), with \(s_j>0\), an orthogonal map \(O_j\), and a translation \(t_j\). Normalize the relative sizes by \(s_L\). There is a subset of \((0,\infty)^{L-1}\) of Hausdorff dimension at most one, depending only on the templates, with the following property. For relative sizes outside it, **each fixed configuration of pairwise distinct candidates has only finitely many common matching pairs \((k,d)\)**. The direction can vary freely with frequency. The same exceptional size set works for every choice of fixed rigid motions. The frequency bound can depend on the motions.

Suppose there were unbounded matching frequencies. By the list theorem for one direction, pass to a subsequence on which the same \(L-1\) obstacles have resonances within \(e^{-ck}\) of the common wavenumber \(k\). Denote that index set by \(J\) and choose \(p\in J\). The exterior resonance set for \(K_i\) is \(s_i^{-1}\operatorname{Res}(A_i)\) by the change of spatial variables. Thus there are poles \(\lambda_i\in\operatorname{Res}(A_i)\) with \(|\lambda_i-s_i k|<s_i e^{-ck}\) for every \(i\in J\). In a dyadic band \(R\le\operatorname{Re}\lambda_p<2R\), all these poles lie in a fixed sector about the positive axis with real parts comparable to \(R\). For a positive integer \(q\) sufficiently large for these fixed scales and \(c\), and for all large bands containing such matches,
\[
  \max_{i\in J\setminus\{p\}}
   \left|\frac{s_i}{s_p}
          -\frac{\operatorname{Re}\lambda_i}{\operatorname{Re}\lambda_p}\right|
       < e^{-R/q}.
\]
Indeed subtraction in the numerator before division by \(\operatorname{Re}\lambda_p\) gives \(O(e^{-ck})\), and \(k\) is comparable to \(R\). Take a countable exhaustion of the ratio space by compact boxes so the comparison of pole magnitudes is uniform within each box.

On a fixed box each template has \(O(R^n)\) poles in this enlarged band and sector by the black-box resonance counting upper bound. The number of candidate ratio vectors of real parts is at most \(C R^{n(L-1)}\). For each \(q\) the corresponding limsup of balls of radius \(C_L e^{-R/q}\) in \(L-2\) ratio coordinates has Hausdorff dimension zero. Its \(u\)-dimensional Hausdorff covering sum over dyadic \(R\ge R_0\) is at most \(C\sum_R R^{n(L-1)}e^{-uR/q}\to0\) as \(R_0\to\infty\), for every \(u>0\). Taking the countable union over \(q\) and boxes preserves dimension zero. [Lafontaine, Spence and Wunsch, (2.5) and Lemma 2.1](https://www.math.univ-toulouse.fr/~dlafonta/papers/CPAM_LSW20.pdf)

The one scale outside \(J\) is free. On a compact interval its product with the zero-dimensional exceptional set has dimension at most one. Indeed a ball of radius \(\epsilon\) covering the first factor extends to a cylinder covered by \(O(1/\epsilon)\) balls of comparable radius. Changing from ratios based at \(p\) to ratios based at \(L\) is smooth and locally bi-Lipschitz. A finite union over \(J\) proves the dimension bound. Having excluded unbounded frequencies, the fixed comparison-domain argument for any two distinct list members gives finitely many \((k,d)\) in the remaining band. [Stefanov and Uhlmann, proof of Proposition 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)

For a finite catalogue of independently scaled templates, almost every scale choice avoids exponentially close simultaneous poles for every pair, by the same ratio estimate in a single coordinate. Consider any fixed choice of rigid motions producing distinct candidates, and take the minimum positive pole exponent over its finitely many pairs. At every sufficiently large \(k\), **all one-wave ambiguities in the catalogue must involve one and the same candidate**, even as the incidence varies. Indeed, at most one candidate has a pole in the required disk, and every matching pair contains such a candidate. At each \((k,d)\) there can therefore be at most one tied pair and all other entries are distinguished. For \(m\) separated directions the sole possible resonant candidate in any tied pair must supply the full \(m\) poles.

There is also a pair result on a restricted angular set. Outside a set of relative scales of Hausdorff dimension zero, a fixed pair has only finitely many matches with directions in any compact set on which neither projected convex hull contains the other. Each limit direction there supplies both required poles.
