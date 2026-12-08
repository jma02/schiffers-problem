# How many large pressure loops can be hidden inside a measured sphere?

Let \(U\) be the total field of one physical candidate. Fix two concentric balls \(B_R\Subset B_b=B\), with the candidate strictly inside \(B_R\). The far field at its prescribed incidence determines \(U\) outside \(B_R\), including both spheres. A chamber \(C\) is a bounded component of the nonzero set of \(U\). Its trace on the outer sphere is \(f_C=\mathbf1_C U\). Distinct chambers of this one field occupy disjoint portions of the sphere. The estimates use that fact even when the chambers wind at different pressure phases. [Chamber traces](311-chamber-traces.md)

Fix \(\ell>k^2\) and write \(N=N_B^{<}(\ell)\) for the number of Dirichlet eigenvalues of the empty outer ball strictly below \(\ell\), with multiplicity. Suppose each of \(h\) disjoint chambers contains a closed path inside \(B_R\) on which the complex pressure winds around zero and stays at modulus at least \(r>0\). Then
\[
 (2h-N)_+ r^2\ \le\ T^2\sum_C
       \frac12\left(\int_{\partial B}|f_C|^2-
                          \left|\int_{\partial B}f_C^2\right|\right)
 \ \le\ \frac{T^2}{2}\left(\int_{\Sigma}|U|^2-
                                     \left|\int_{\Sigma}U^2\right|\right). \tag{1}
\]
Surface integrals use ordinary surface measure. For \(\Sigma\) one can take the whole sphere or just the points on it whose nonzero component in the *known* region \(\{|x|>R\}\) is bounded. Every selected chamber's rim points have this property. The constant \(T=T(k,R,b,\ell,n)\) is given below. The middle term retains how nearly the pressure on each chamber's part of the sphere lies on one line in the complex plane.

For a planar disk with \(kb<j_{1,1}=3.83170597\ldots\), take \(\ell=\lambda_2(B)=j_{1,1}^2/b^2\), so \(N=1\). An entirely hidden winding loop then needs \(r^2\le T^2\min_\alpha\|\Re(e^{-i\alpha}f_C)\|_2^2\), even after the first disk resonance \(kb=j_{0,1}\). In particular, if the rim values of the assigned chamber lie on one line through zero, it cannot hide such a loop of *any* positive floor. For arbitrary assignments the observed union \(\Sigma\) supplies a sufficient exclusion by using the same projection across all masks. A loop can still visit the known exterior.

## A local bound for a sign of the pressure

Write \(q=\sigma\Re(e^{-i\alpha}U)\), \(\sigma=\pm1\), and \(P=C\cap B\cap\{q>0\}\). Multiple connected components of \(P\) may be treated together. Let \(H\) be the nonnegative ordinary harmonic extension in the empty ball of \(g=(\sigma\Re(e^{-i\alpha} f_C))_+\) on \(\partial B\). If \(\lambda_1(P)\ge\ell\), then, for every \(x\in P\),
\[
 q(x)\ \le\ \inf_{s>0} e^{k^2s}
       \left[ H(x)+\frac{k^2\|H\|_{L^2(B)}
                      \sqrt{K_B(2s;x,x)}}{\ell-k^2}\right].             \tag{2}
\]
Here \(K_B\) is the ordinary Dirichlet heat kernel of the empty ball. Both the location of a proposed peak and the distribution of the measured trace enter this bound.

Indeed, \(q\) vanishes on the interior sign and chamber frontiers and is bounded above by \(H\) on the outer sphere. Write \(A_P\) for the positive Dirichlet Laplacian of \(P\). The function \(H+k^2(A_P-k^2)^{-1}(H|_P)\) solves the same equation as \(q\) in \(P\). Its boundary values majorize those of \(q\). For genuine chamber traces the masked native field belongs to \(H^1(B)\), is continuous and vanishes on its interior frontier. Its positive trace on the smooth sphere belongs to \(H^{1/2}\) and is continuous, so \(H\) also belongs to \(H^1(B)\) and is continuous up to the sphere. The positive part of \(q-H\) on \(P\) belongs to \(H^1_0(P)\) by truncating above positive levels. Subtracting the nonnegative zero-trace resolvent correction preserves this property. Testing the equation for the difference and using \(\lambda_1(P)>k^2\) proves comparison.

In the positive heat representation of the resolvent, \(e^{-tA_P}H\le H\) by harmonicity and absorption at the boundary. Up to time \(s\), the integral times \(k^2\) is at most \((e^{k^2s}-1)H(x)\). For \(t\ge s\), split the heat flow at \(s\). The \(L^2\) norm of the heat row at \(x\) is \(\sqrt{K_P(2s;x,x)}\le\sqrt{K_B(2s;x,x)}\), and the remaining \(L^2\) operator norm is at most \(e^{-\ell(t-s)}\). Integration gives (2). These comparisons hold on arbitrary open sign sets. [Dirichlet heat domination, Vogt](https://arxiv.org/abs/1410.1816)

## Paying for the two signs

Let \(\mathcal P_b(x,y)\) denote the ordinary Poisson kernel with respect to surface measure on \(\partial B\) and set \(P_*=\sup_{|x|\le R}\|\mathcal P_b(x,\cdot)\|_{L^2(\partial B)}\). By Cauchy–Schwarz, \(H(x)\le P_*\|g\|_2\) in the inner ball. Jensen's inequality on spheres and integration in radius give \(\|H\|_{L^2(B)}\le\sqrt{b/n}\|g\|_{L^2(\partial B)}\). Using \(K_B(2s;x,x)\le(8\pi s)^{-n/2}\) in (2) permits
\[
 T=\inf_{s>0}e^{k^2 s}\left[
 P_*+\frac{k^2\sqrt{b/n}(8\pi s)^{-n/4}}{\ell-k^2}\right].
 \qquad
 P_*^2=\frac{1+(R/b)^2}{2\pi b[1-(R/b)^2]}\quad(n=2).
\]
The planar formula follows by squaring the Fourier series of the Poisson kernel. The positive margin \(b-R\) matters for this \(L^2\) trace bound.

There is also a shorter direct bound for this constant. Put
\(\delta=\min(b-R,j_{n/2-1,1}/k)\), and let \(\Phi_n(k|z|)\) be the radial Helmholtz solution regular at zero and equal to one there. One may use the smaller of the previous \(T\) and
\[
 \frac{\ell\sqrt{b/n}}{\ell-k^2}
        \left(\int_{B_\delta}\Phi_n(k|z|)^2\,dz\right)^{-1/2}.
\]
In fact comparison with the resolvent above already gives \(\|q\|_{L^2(P)}\le \ell\|H\|_{L^2(B)}/(\ell-k^2)\). Extend the positive sign on \(P\) by zero. Inside \(B\) it satisfies \((\Delta+k^2)q\ge0\) in distributions, as follows by testing its equation against a nonnegative smooth test times \(\min(q/\varepsilon,1)\) and passing to the limit. For \(x\in B_R\) its spherical mean about \(x\) is at least \(q(x)\Phi_n(kt)\) up to radius \(\delta\). Indeed the derivative of \(t^{n-1}(\Phi m'-m\Phi')\) is nonnegative there, with \(m\) the mean and \(\Phi=\Phi_n(kt)\); equivalently apply this argument to smooth nonnegative mollifications on slightly smaller balls. Integrating the squared mean and using Jensen proves the bound.

For each chamber choose the angle \(\alpha_C\) minimizing the squared \(L^2\) norm of its projected trace. Expanding the square gives the middle summand in (1). On its loop, each of the two target rays \(\pm e^{i\alpha_C}\) is reached, so both real signs have a point of value at least \(r\) in the inner ball. The resulting \(2h\) sign sets are pairwise disjoint. At most \(N\) can have first eigenvalue strictly below \(\ell\), by extending their ground states by zero into \(B\) and applying min–max. Each remaining sign must satisfy \(r^2\le T^2\|g\|_2^2\). The positive and negative parts of one projected trace have disjoint supports, as do the masks for different chambers. For the last inequality use the same clock angle on all masks, chosen to minimize the projected squared trace over \(\Sigma\). The integral over the unassigned remainder of \(\Sigma\) is nonnegative. This gives (1) using only the two integrals on a known part of the sphere.

A version checks loops allowed to leave \(B_R\). For each proposed assignment, extend its mask over the corresponding known exterior nonzero components. Fix one angle for each chamber and count a sign when the supremum of that signed pressure on its assigned exterior \(\{|x|\ge R\}\) is strictly less than its stipulated winding floor \(r\). Such a sign requires a witness in \(B_R\) wherever its loop runs. Replace \(2h\) above by the number of signs counted and use the squared trace norms at the chosen angles. A rejection based on all exterior components still eligible for the chamber is valid without resolving which components belong to it.

For a smaller computable upper bound directly from the union \(\Sigma\), let \(\mathcal H\) denote ordinary harmonic lifting on the ball. Define \(A=\ell/[(\ell-k^2)\|\Phi_n(k|\cdot|)\|_{L^2(B_\delta)}]\) and put \(z_\alpha=\mathbf1_\Sigma\Re(e^{-i\alpha}U)\). The spherical-mean proof gives the alternative
\[
 (2h-N)_+r^2 \ \le\ A^2\min_\alpha
 \left(\|\mathcal H[(z_\alpha)_+]\|_{L^2(B)}^2+
       \|\mathcal H[(-z_\alpha)_+]\|_{L^2(B)}^2\right).
\]
Each individual sign lift is nonnegative. For a common clock, the sum of its squared lift norms over the disjoint masks is at most the squared norm of the sum, which positivity bounds by the lift of the full eligible trace of that sign. This expression is at most the last side of (1) with the spherical-mean choice of \(T\). In a spherical-harmonic basis orthonormal on the rim, its evaluation weights the squared coefficients of degree \(m\) by \(b/(2m+n)\). Even a rough overestimate of the eligible set can be used in this last step by positivity.

If the full chamber's nonzero phase windings are the subgroup \(g_C\mathbb Z\) with \(g_C\ge1\), \(U/|U|\) there has a continuous \(g_C\)-th root by the lifting criterion for the circle cover. For a fixed clock the preimages under that root of the \(2g_C\) successive open sign arcs are disjoint, with zero signed quadrature on their internal boundaries. The root winds nontrivially on the stipulated loop and visits the midpoint of every arc, giving \(2g_C\) distinct sign tests. Thus \(2\sum_C g_C\) may replace \(2h\) for the entirely hidden loops above. A single loop making multiple turns does not by itself establish a larger subgroup index.

## When the phase root exists only above a positive floor

Suppose instead that disjoint components of \(\{|U|>\varepsilon\}\) contain the stipulated hidden loops of floor \(r\), with winding subgroups \(g_j\mathbb Z\) on those components. Choose \(\varepsilon\le a<r\). Cut each rooted phase into the same \(2g_j\) sectors and within each take only \(\sigma\Re(e^{-i\alpha}U)>a\). The union \(P\) in one sector inside the reporting ball carries the positive excess \(z=\sigma\Re(e^{-i\alpha}U)-a\). It vanishes at every internal frontier, including the frontier of the original positive-floor component. Different sectors give disjoint sets even if their continuations at low pressure would meet.

Let \(S=\|\Phi_n(k|\cdot|)\|_{L^2(B_\delta)}\), \(D=(2\sum_jg_j-N)_+\), and \(H_P\) be the ordinary harmonic lift to \(B\) of each excess extended by zero on the rest of the rim. Then
\[
 \sqrt D\left(r-\frac{a\sqrt{|B_\delta|}}{S}\right)_+
 \ \le\ \frac{\ell\,(\sum_P\|H_P\|_2^2)^{1/2}
                   + k^2a\sqrt{|B|}}{(\ell-k^2)S}.
\]
Indeed on a set with \(\lambda_1(P)\ge\ell\), the equation for \(z\) has source \(k^2a\). Resolvent comparison with \(H_P\) as above gives
\(\|z\|_2\le[\ell\|H_P\|_2+k^2a\sqrt{|P|}]/(\ell-k^2)\).
After extending \(z\) by zero, \(z+a\) satisfies \((\Delta+k^2)(z+a)\ge0\) inside \(B\), by the same truncation test. At a peak in \(B_R\) it is at least \(r\), so the spherical-mean inequality gives \(rS\le\|z\|_2+a\sqrt{|B_\delta|}\). Take the Euclidean norm over the high-eigenvalue sets and use \(\sum|P|\le |B|\). With one common clock their lift terms are bounded by the sum of the squared lift norms of the two eligible rim traces \(\mathbf1_\Sigma(\pm\Re(e^{-i\alpha}U)-a)_+\). The eligible set must include the assigned rim pieces, for example the whole sphere. This gives an explicit cost for two or more winding sectors that persist only at positive pressure.

## Endpoint and numerical checks

The need for two modes is visible already in the local disk equation. At \(kb=j_{1,1}\), \(J_1(k|x|)e^{i\arg x}\) has zero rim trace while its pressure on an interior circle winds once with positive modulus. Scaling makes both signs arbitrarily large. This is an exact interior solution. A physical counterexample would also have to match the incident and outgoing fields in the exterior. For a physical candidate, each bounded chamber has a winding loop, but its floor and position can depend on the field. At \(kR\le2.367\) a last rival supplies a uniform positive floor whose value is still unknown. The present bound resolves neither the actual rim size for every assignment nor the exterior alternative. [Uniform floor](314-superlevel-winding.md) · [One large scattered-pressure peak](317-scattered-peak.md) · [Directional peak bounds](318-peak-upper.md)

For a numerical check, prescribe the rim value \(e^{i\theta}\) at \(k=1\). The exact interior solution \(J_1(|x|)e^{i\theta}/J_1(b)\) winds on the circle of radius \(1.8\). At \(b=3.600\) its floor is \(6.091\) and the bound using the two harmonic lifts is \(14.828\). At \(b=3.829\) they are \(533.385\) and \(1281.518\). The ratio stays finite as both grow near the second eigenvalue. A separate check uses the physical exterior field of a unit sound-soft disk with \(b=3.6\) and \(R=2\). Over 48 clock angles the largest sampled two-sign peak divided by its ceiling was \(0.05339\). The first calculation tests the resonance scaling and the second checks the inequality for a physical field. [Numerical checks](318-hidden-loops.py)
