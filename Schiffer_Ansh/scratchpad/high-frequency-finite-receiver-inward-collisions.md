# Strictly nested obstacles with equal finite receiver data at high frequency

Fix a smooth positively curved planar sound-soft Jordan solid \(D\), one incident direction \(d\), and distinct receiver directions \(\omega_1,\ldots,\omega_m\), each different from \(d\). For **every sufficiently large real \(k\)** there is a strictly nested smooth chain through \(D\) on which every complex value \(F(\omega_j,d;k)\) is exactly constant. The deformations may be real analytic if \(D\) is real analytic. The chain depends on \(k\). A fixed finite Gaussian scalar can include the exact forward direction as well, provided it retains a nonforward coefficient bounded away from zero after normalization. In particular this covers a fixed positive-width discrete Gaussian with a fixed number of angles and any waist phases \(e^{ikp\cdot\omega_j}\).

## Positive span of the physical shape derivatives

The normalized Hadamard densities, up to a common nonzero factor, are \(q_d q_{-\omega_j}\), where \(q_b\) is the total soft-wall conormal for incident plane \(e^{ikb\cdot x}\). For any fixed finite set of directions the corrected Kirchhoff estimate gives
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

Fix such a \(k\). Finitely many sufficiently narrow nonnegative smooth bumps \(h_\ell\) give integrated Hadamard vectors \(V_\ell\) whose convex hull still contains an origin neighborhood. Indeed choose finitely many wall points by compactness and approximate their vector values by normalized bumps. For an analytic wall one can use positive analytic approximate identities, for instance powers of a raised cosine in a periodic analytic parameter. The matrix with columns \(V_\ell\) has real rank \(2m\) and a strictly positive vector in its kernel. To see the latter choose, for each column, a positive linear combination of all columns representing its negative and add the resulting nonnegative kernel vectors; each specified coordinate has positive contribution.

Start with a uniform inward speed and add the \(h_\ell\) as independent inward normal displacements. Their positive cone is the full space, so the derivative of the uniform displacement can be canceled by a strictly positive combination of the bumps. Fix the surplus parameters proportional to the displacement and use \(2m\) independent columns for the implicit function theorem, exactly as in the [finite-frequency benchmark proof](gaussian-benchmark-inward-cone.md). This gives an interval of strictly increasing inward normal graphs on which the entire prescribed finite complex receiver bank is fixed. The obstacle, its smoothness and the known illumination enter this argument; no second physical illumination is measured.

## Receiver sums including the forward value

More generally let the bank consist of \(s\) complex linear combinations of finitely many directions, possibly forward. Suppose the matrices of coefficients are uniformly bounded and their restriction to the nonforward columns has all \(s\) singular values uniformly bounded below. In each real supporting functional, the nonforward effective coefficient vector then has norm bounded below. The forward derivative contributes only \(o(k^2)\) because its light/shadow product \(a_{\rm forward}\) vanishes identically. Formula (1) gives the same positive-span and exact matching argument in dimension \(2s\). For one scalar, it suffices that the norm of its nonforward weights stays bounded below while its total coefficient norm stays bounded. This also covers a receiver translated separately at each \(k\).

**What worked.** Different receivers leave distinct linear phases on the true wall. Their oscillatory means vanish but their squared real projections retain strictly positive energy on common illuminated arcs. Positivity of the allowed inward perturbation can therefore coexist with exact cancellation at all the selected receivers.

**What failed.** The leading argument carries no information for a supporting functional consisting solely of the exact forward reading. It also loses uniformity if the bank becomes increasingly concentrated exclusively on forward as \(k\) increases. The constructed perturbations may shrink as \(k\) increases, consistent with high-frequency separation of two fixed distinct obstacles. This theorem matches only finitely many readings of a single far-field column.
