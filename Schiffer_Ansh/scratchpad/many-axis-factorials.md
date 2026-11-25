# Quantitative decay from several distinct candidate axes

In the three-dimensional [axis identification argument](no-skew-axes.md), suppose the same physical column has \(m\ge2\) distinct nonaxial candidate axis directions, with some body of revolution generating it for each direction. All those axes contain the same point \(c\). Let \(H_l\) denote the degree-\(l\) round harmonic block of the column translated to \(c\), extended as its homogeneous harmonic polynomial. Then

\[
 \|H_l\|_{L^2(S^2)}\le C_m^{l+1}/(l!)^{\,2-1/m}.
\]

No coplanarity of the incident direction and candidate directions is required. In particular a third direction raises the necessary exponent from \(3/2\) to \(5/3\). The exponential constant can depend on the candidate axes, including their angular separation.

## 1. Small jets at each axis's two characteristic directions

For one of the unit axes \(a\), write \(x=a\cdot\omega,\ z=d\cdot\omega\). The common centered column is an entire function \(f_a(x,z)=\sum c_{ij}x^iz^j\) with the one-axis growth bound \(\log^+|f_a|\le C(1+|x|+\sqrt{|z|})\). Two-radius Cauchy gives \(|c_{ij}|\le C^{i+j+1}/[i! (j!)^2]\).

On \(\mathbb C^3\) write \(p=(a\cdot X)^i(d\cdot X)^j\), of degree \(n=i+j\). If \(n=l+2h\), the restriction to the complex null cone \(v\cdot v=0\) of its degree-\(l\) spherical harmonic projection is a scalar multiple of \((\Delta^h p)(v)\). Indeed write the Fischer decomposition \(p=\sum_s(X\cdot X)^s H_{n-2s}\). The \(s<h\) terms are annihilated by \(\Delta^h\), the \(s>h\) terms are still divisible by \(X\cdot X\), and the \(s=h\) term becomes a nonzero scalar times \(H_l\). The constant is immaterial for vanishing orders. The degree-\(l\) part is zero when \(n<l\) or the parity is wrong.

When \(l-j>0\), each term in \(\Delta^h p\) still contains \((a\cdot v)^{l-j}\), because at most \(2h=n-l\) linear factors can be differentiated. In projective space the conic \(v\cdot v=0\) has exactly two simple points with \(a\cdot v=0\), as \(a\) is real and nonzero. The pairs for nonparallel real \(a,b\) are disjoint: a nonzero vector orthogonal to both would be a complex multiple of \(a\times b\), which has positive real squared length.

Choose a rational parametrization of that conic with all the \(2m\) marked points finite. One such formula after a real rotation is

\[
 v(t)=((1-t^2)/2,\ (1+t^2)/(2i),\ t),\qquad \|v(t)\|=(1+|t|^2)/\sqrt2.
\]

Let \(P_l(t)=H_l(v(t))\), of degree at most \(2l\). In any fixed disk about each of the \(2m\) parameters, the harmonic projection of a single monomial evaluated at \(v(t)\) is bounded by \(C^{l+1}\), uniformly in \(i,j\). Its real-sphere \(L^2\) norm is at most \(\sqrt{4\pi}\) by projection and \(|a\cdot\omega|,|d\cdot\omega|\le1\) there. The spherical addition estimate on the real sphere and polarization of the homogeneous harmonic polynomial yield the claimed exponential cost on the fixed complex compact. Cauchy on disks of fixed radius controls all normalized derivatives of orders \(\le l\) by a further constant to power \(l+1\).

At a marked point for \(a\), the normalized jets through order \(r\le l\) therefore only receive monomials with \(j\ge l-r\). Summing their absolute contributions gives

\[
 \max_{0\le j'\le r}|P_l^{(j')}(t_a)|/j'!
   \ \le\ \frac{C^{l+1}}{l!(l-r)!}.
\]

Indeed \(1/(i!j!)\le 2^{i+j}/(i+j)!\). For \(n=i+j\ge l\) there are at most \(n+1\) choices, and the other \(j!\) is at least \((l-r)!\). Summing the exponential-over-factorial tail yields the result. Projection and termwise differentiation at each fixed \(l\) are justified by these absolutely convergent majorants.

## 2. Hermite interpolation recovers the full block

Let \(p_1,\ldots,p_{2m}\) be the distinct parameters. Choose \(L=\lceil(2l+1)/(2m)\rceil\), so \(r=L-1\le l/m\). A polynomial of degree \(2l<2mL\) is determined by its jets through \(L-1\) at all these nodes. The condition number in this interpolation costs at most \(C_m^{l+1}\), as follows from an explicit formula. Put

\[
 A_\alpha(t)=\prod_{\beta\ne\alpha}
        \left(\frac{t-p_\beta}{p_\alpha-p_\beta}\right)^L .
\]

Sum over \(\alpha\) the product of \(A_\alpha(t)\) and the degree-\((L-1)\) Taylor polynomial at \(p_\alpha\) of \(P_l/A_\alpha\). The result matches every prescribed jet and has degree below \(2mL\), hence equals \(P_l\). On disks of fixed radius less than a third of the node separation, \(1/A_\alpha\) and its normalized Taylor coefficients through \(L-1\) are bounded by \(C_m^{l+1}\), by Cauchy. The value of \(A_\alpha\) on \(|t|\le1\) has the same bound. Substitution of the preceding jet estimate proves \(\sup_{|t|\le1}|P_l(t)|\le C_m^{l+1}/[l!(l-r)!]\). The reversed polynomial \(t^{2l}P_l(1/t)\) gives the same control for \(|P_l(t)|/|t|^{2l}\) outside that disk. The formula for \(\|v(t)\|\) then bounds \(\sup_{v\cdot v=0,\|v\|=1}|H_l(v)|\) with the same factorials.

For clarity, recovering the real-sphere norm from these null values costs at most exponentially in \(l\). For a fixed real orthonormal pair \(e_1,e_2\) take \(v=(e_1+ie_2)/\sqrt2\). The evaluation functional at \(v\) on real-sphere-normalized degree-\(l\) complex harmonic polynomials has norm at least \((\sqrt2)^l/\sqrt{4\pi}\), by testing \(((e_1-ie_2)\cdot X)^l\). Schur orthogonality of the irreducible degree-\(l\) representation of \(SO(3)\) gives the mean of \(|H_l(Rv)|^2\) as that squared functional norm times \(\|H_l\|_2^2/(2l+1)\). This proves the desired real block bound. Finally \(r\le l/m\) and Stirling imply \(l!(l-r)!\ge C_m^{-l-1}(l!)^{2-1/m}\).

**What worked.** High angular derivatives in the projected monomial remove at most \(n-l\) axial factors. Its jet at an axial null direction therefore retains the factorial from incident-coordinate degree at least \(l-r\). With \(m\) axes there are \(2m\) independent jet nodes, sufficient to reconstruct the whole binary form at order \(r\sim l/m\).

## 3. A data bound on the number of axes

Define the measured exponent \(\beta_*=\liminf_{l\to\infty}-\log\|H_l\|_2/(l\log l)\) at the identified puncture, with a zero block contributing \(+\infty\). If \(\beta_*<2\), the number of distinct nonaxial candidate directions is at most \(\lfloor1/(2-\beta_*)\rfloor\) whenever there are at least two. For example \(\beta_*<5/3\) allows at most two, and \(\beta_*<3/2\) excludes two. The exact factorial bound with its exponential base is stronger than its liminf-exponent corollary. The [common-axis uniqueness theorem](hard-nonaxial-common-axis.md) converts the line count to a count of sound-hard bodies of revolution for nonaxial incidence. A common-axis count for soft obstacles also follows by applying the usual disagreement-domain Dirichlet eigenvalue argument to infinitely many distinct illuminations obtained by rotations.

There is an endpoint statement if the candidate poles on the projective null conic contain a compact set of positive logarithmic capacity. Restrict to an ordinary bounded affine chart having such a subset. At a marked pole the order-zero estimate from Experiment 1 yields \(|P_l(t)|\le C_t^{l+1}/(l!)^2\) for all \(l\). For each fixed \(M\) the subset where these estimates hold with \(M\) in place of \(C_t\) is closed. A compact positive-capacity set carries a probability measure with finite logarithmic energy. Its points are covered by the countably many such closed sets, so some bound \(M\) holds on a compact subset with positive measure, which still has positive capacity by restricting and normalizing the measure.

Here is an elementary exponential-cost polynomial bound from this uniform compact subset \(E\). Restrict its finite-energy probability \(\mu\) to a further compact positive-mass subset \(E'\) where \(\int\log^+(1/|t-w|)\,d\mu(t)\) is bounded for \(w\in E'\), and renormalize. Such a subset exists by integrability in \(w\) and lower semicontinuity. The logarithmic positive potential of the restriction is now uniformly bounded even at arbitrary \(w\in\mathbb C\): for a nearest \(w'\in E'\), \(|t-w'|\le2|t-w|\) for \(t\in E'\). Thus \(\int\log|t-w|\,d\mu'(t)\ge\log(1+|w|)-C_E\) globally, using also \(|t-w|\asymp|w|\) for \(w\) outside a sufficiently large disk. Factor any polynomial \(P(t)=c\prod(t-w_j)\). Averaging its logarithmic modulus over \(E'\) bounds \(\sup_{|t|\le1}|P(t)|\le e^{C_E\deg P}\sup_E|P|\). Applying this at degree \(2l\) proves the exact double-factorial estimate \(\|H_l\|_2\le C^{l+1}/(l!)^2\). For a sound-soft obstacle this gives a centered ball by [the round data characterization](angular-decay-characterizes-ball.md).

**Where it stops.** The positive-capacity step uses substantially more than an infinite sequence of possible directions. Constants in finite-node interpolation can deteriorate with the node separation, so the endpoint exponent with a single exponential base does not follow simply by taking \(m\to\infty\).
