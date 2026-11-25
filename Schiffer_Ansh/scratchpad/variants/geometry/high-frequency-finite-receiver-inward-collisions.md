# Strictly nested obstacles with equal finite receiver data at high frequency

Fix a smooth strictly convex sound-soft solid \(D\) of positive principal curvatures in dimension two or three, one incident direction \(d\), and finitely many distinct receiver directions \(\omega_1,\ldots,\omega_m\). For **every sufficiently large real \(k\)** there is a strictly nested smooth chain through \(D\) on which every complex value \(F(\omega_j,d;k)\) is exactly constant, **including the exact forward direction** if it is in the list. The deformations may be real analytic if \(D\) is real analytic. The chain depends on \(k\). Since all individual inputs to a finite receiver sum agree, this includes all finite directional Gaussian sums on the same angles, with arbitrary waist, width or weights.

## Positive span of the physical shape derivatives

First omit the exact forward receiver. The normalized Hadamard densities, up to a common nonzero factor, are \(q_d q_{-\omega_j}\), where \(q_b\) is the total soft-wall conormal for incident plane \(e^{ikb\cdot x}\). For any fixed finite set of directions the corrected Kirchhoff estimate gives
\[
 k^{-1}q_b=2i\min(\nu\cdot b,0)e^{ikb\cdot x}+O(k^{-1/3})
\]
uniformly on the wall. The theorem only needs uniform \(o(1)\) here, or boundedness and the usual illuminated/shadow limits on compact subarcs away from glancing. See the [corrected Kirchhoff approximation, §5](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2018/04/diffscat.pdf#page=18) and [Ecevit–Eruslu, Theorem 1](https://arxiv.org/pdf/1609.02216).

Write \(\xi_j=d-\omega_j\) and \(a_j(x)=-4\min(\nu\cdot d,0)\min(-\nu\cdot\omega_j,0)\). For nonforward \(j\), the continuous real amplitude \(a_j\) is nonzero on an open wall arc. For instance the normal \((\omega_j-d)/|\omega_j-d|\) makes both factors strictly negative. The forward amplitude is identically zero. For each unit \(\beta\in\mathbb C^m\) define the real projection
\[
 f_{k,\beta}=\Re\sum_j\beta_j k^{-2}q_d q_{-\omega_j}.
\]
The \(L^\infty\) norms are uniformly bounded. For every fixed continuous \(a\) on the wall and \(v\ne0\), \(\int_{\partial D}a(x)e^{ikv\cdot x}\,ds\to0\). There are just two stationary points of the linear phase; excise small neighborhoods of them and use integration by parts on smooth approximations of \(a\) elsewhere. Since all lists of phases are finite, the resulting errors below are uniform for unit \(\beta\). In particular
\[
 \int f_{k,\beta}\,ds=o(1),\qquad
 \int f_{k,\beta}^2\,ds
 =\tfrac12\sum_j|\beta_j|^2\int a_j^2\,ds+o(1).
\tag{1}
\]
In the second identity, unequal difference phases \(\xi_j-\xi_l\) are nonzero by distinctness. The sum phase \(\xi_j+\xi_l\) can vanish only if \(\omega_j+\omega_l=2d\), which forces both receivers forward by equality in the triangle inequality. Thus (1) has a uniform strictly positive right-hand lower bound. Dividing by the uniform \(L^\infty\) bound gives a positive \(L^1\) lower bound. The small mean then forces uniform positive lower bounds on the integrals of the positive and negative parts.

Consequently the real \(2m\)-dimensional vectors \(k^{-2}(q_dq_{-\omega_j}(x))_{j=1}^m\) have a convex hull containing a ball around zero of radius independent of large \(k\). Every unit real linear functional is a real projection as above and takes a positive value bounded away from zero. The support-function characterization of compact convex sets gives the ball assertion.

## Producing exact nested matches

Fix such a \(k\). Finitely many sufficiently narrow nonnegative smooth bumps \(h_\ell\) give integrated Hadamard vectors \(V_\ell\) whose convex hull still contains an origin neighborhood. Indeed choose finitely many wall points by compactness and approximate their vector values by normalized bumps. For an analytic wall one can use positive analytic approximate identities, for instance the restrictions of normalized \(\exp(-N|x-x_\ell|^2)\). The matrix with columns \(V_\ell\) has real rank \(2m\) and a strictly positive vector in its kernel. To see the latter represent the negative of each column as a nonnegative linear combination of the columns and add the resulting nonnegative kernel vectors; each specified coordinate has positive contribution.

Start with a uniform inward speed and add the \(h_\ell\) as independent inward normal displacements. Their positive cone is the full space, so the derivative of the uniform displacement can be canceled by a strictly positive combination of the bumps. Fix the surplus parameters proportional to the displacement and use \(2m\) independent columns for the implicit function theorem, exactly as in the [finite-frequency benchmark proof](../../gaussian-benchmark-inward-cone.md). This gives an interval of strictly increasing inward normal graphs on which the entire prescribed finite complex receiver bank is fixed. The obstacle, its smoothness and the known illumination enter this argument; no second physical illumination is measured.

## Adding the exact forward value

Choose a fixed smooth nonnegative weight on the wall supported away from the grazing sets of all the finitely many dually used incident directions. Make it positive on some open patch of the strict joint illuminated set of each nonforward receiver. Such patches exist by the preceding normal argument and the empty interior of the finite union of other grazing sets. The proof of (1) also applies with this weight in every integral. Thus on its fixed compact support every nonforward real projection of unit coefficient norm attains a negative value bounded above by \(-c k^2\) for the unscaled physical derivatives. There \(q_d q_{-d}\) is rapidly decaying in \(k\): at each point one of \(d,-d\) is in the strict shadow, uniformly away from tangency.

Suppose a real supporting functional on all receiver components were nonnegative everywhere. Label the forward coefficient \(\beta_0\) and all remaining coefficients \(\beta'\). On the support just chosen one obtains for each \(N\)
\[
 ck^2\|\beta'\|\le C_N|\beta_0| k^{-N}.
\tag{2}
\]
If there are no other receivers, \(\beta'\) is empty. Otherwise a nonzero supporting functional must have \(\beta_0\ne0\). Normalize \(|\beta_0|=1\). Its nonforward contribution on the entire wall is now \(O(k^{-N})\) for every \(N\), since the finitely many individual currents are \(O(k)\).

Fix a grazing point \(p\) with \(\nu(p)\cdot d=0\). Take a smooth wall path \(x(s)\), \(x(0)=p\), transverse to the grazing set, pointing into the illuminated side for \(d\). Positive curvature gives a nonzero derivative of \(\nu(x(s))\cdot d\) there. The signed transition coordinates \(Z_+,Z_-\) for incidence \(d,-d\) vanish to first order at grazing, with respective signed derivatives \(a>0,-b<0\). The leading corrected Kirchhoff formulas therefore give, for each fixed \(u>0\),
\[
 k^{-4/3}(q_dq_{-d})(x(k^{-1/3}u))
 \longrightarrow B\,\Psi(au)\Psi(-bu),\qquad B\ne0.
\tag{3}
\]
The incident factors cancel exactly. Both leading symbols at grazing are nonzero: on the illuminated side their product with the first-order vanishing \(Z\) and the nonzero constant leading the positive-\(\tau\) asymptotic of \(\Psi\) equals \(2i\nu\cdot(\pm d)\). Taking the transverse limit proves nonvanishing at the common point. The terms following the \(k^{2/3}\)-term are lower order for each incident wave on this fixed scaled window. These physical-conormal expansions, including uniform remainders and the deep shadow estimate used in (2), are stated in Theorem 2.1 of both the [two-dimensional paper, Eq. (2.13)](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_137.pdf#page=7) and the [three-dimensional paper, Eq. (2.13)](https://webdoc.sub.gwdg.de/ebook/serien/e/MPI_Math_Nat/preprint2006_147.pdf#page=6). They concern the unique physical field, which is continuous in positive \(k\) also at eigenvalues of the solid's interior.

The cited asymptotics are \(\Psi(v)\sim c_+v\) and \(\Psi(-v)\sim c_-e^{iv^3/3+iv\lambda}\) as \(v\to+\infty\), for nonzero constants \(c_\pm\) and fixed complex \(\lambda\). Thus the argument of the right side in (3) agrees, up to \(o(1)\), with a constant plus \(b^3u^3/3+bu\Re\lambda\). Take three sufficiently large but **fixed** values of \(u\) where these phases are separated by \(2\pi/3\) modulo \(2\pi\). Their nonzero limiting complex values have zero strictly inside their triangle. In particular for each unit \(\beta_0\), one of these three forward readings has real projection below \(-c' k^{4/3}\) for all sufficiently large \(k\), uniformly in the phase of \(\beta_0\). The nonforward remainder permitted by (2) cannot compensate. This rules out a supporting halfspace for the full vector. Its compact convex hull contains the origin in its interior, and the preceding finite-bump argument now includes the forward measurement as well.

An extra direction can be specified in advance to distinguish the competitors. Include it as the \((m+1)\)st column in the theorem. Given any fixed complex \(\zeta\ne0\), demand a target path in finite data space with the first \(m\) readings fixed and the last reading equal to its original value plus \(t\zeta\). The full positive span allows a strictly inward tangent realizing this derivative even after a constant inward recession is imposed. The same full-rank implicit construction realizes the prescribed data path for small \(t\). In particular these competitors have different full columns in a direction chosen before the construction.

**What worked.** Different receivers leave distinct linear phases on the true wall. Their oscillatory means vanish but their squared real projections retain strictly positive energy on common illuminated arcs. Positivity of the allowed inward perturbation can therefore coexist with exact cancellation at all the selected receivers.

**What failed.** The geometric-optics product is zero in the exact forward direction at every normal, and a direct order-\(k^2\) rank argument cannot include it. Its transition-scale product in (3) supplies the missing two real components. The constructed perturbations may shrink as \(k\) increases, consistent with high-frequency separation of two fixed distinct obstacles. This theorem matches only finitely many readings of a single far-field column.
