# Ordered spectral costs for the one-plane list, and infinitely many independent walls for a smooth incident density

## A volume charge for each ordered chamber

Fix the prescribed traveling plane and its attainable full column. Write \(V=|H_F|\), \(v=v_k\), and let \(G\) be a bounded open set containing all possible bounded nonzero chambers. One can use \(G=\operatorname{int}H_F\), or a reporting open set containing it. Write \(\lambda_j(G)\) for its Dirichlet eigenvalues. Let \(W_{n,k}\) be the minimum possible volume of a set with third Dirichlet eigenvalue at most \(k^2\). Define

\[
 D_n(a)=1+(1+576a/\pi^2)^{-n/2}+(1+1728a/\pi^2)^{-n/2}.
\]

If \(L>2^{h-1}\), or if \(L_c>h\), then \(\lambda_{3h}(G)\le k^2\), \(\lambda_h(G)<k^2\), and

\[
 V>\sum_{j=1}^h \max\!\left\{W_{n,k},
           vD_n\!\left(2[1-\lambda_j(G)/k^2]\right)\right\}.       \tag{1}
\]

Thus the largest allowable \(h\), with zero included, bounds the binary exponent and the connected list minus one. This refinement uses the ordered spectrum of a known comparison domain. It needs no upper bound on the physical current in an unknown chamber.

Indeed the witness theorem gives one candidate with at least \(h\) disjoint bounded chambers. Choose \(h\) and order them by their ground energies \(\mu_1\le\cdots\le\mu_h<k^2\). The zero extensions of the first \(j\) ground states give \(\lambda_j(G)\le\mu_j\). In each chamber orthonormalize the two physical real phases to \(u,v'\), and put \(\rho=|u+iv'|\). Its squared norm is two. If \(T\) is the integrated phase energy of that normalized pair, the amplitude identity gives \(\int|\nabla\rho|^2=2k^2-T\). As \(\rho\in H^1_0(C_j)\), \(T\le2(k^2-\mu_j)\). The phase partition bound gives \(|C_j|\ge v D_n(T/k^2)\), and \(D_n\) is decreasing. Each chamber also contributes at least \(W_{n,k}\) and a three-dimensional trial space of Rayleigh quotients at most \(k^2\). Their disjoint union misses the carrier's open material in \(H_F\), giving the strict volume inequality. The same ordered charges can be used separately in known disjoint rooms when the numbers of witnesses in each are treated as integer occupancies. [Single-carrier witness theorem](../../finite_list_short.tex) · [Phase partition inequality and its three-ball limit](../phase-energy-below-three-resonant-ball-volumes.md) · [Third eigenvalue volume](../third-dirichlet-eigenvalue-finite-list.md)

The added charge tends to \(3v\) when the corresponding comparison eigenvalue approaches \(k^2\) from below. In dimension two \(W_{2,k}\le (j_{1,1}/j_{0,1})^2v<2.54v\) by the disk, whereas \(D_2(0.001)>2.79\). Thus an index with \(\lambda_j(G)\ge0.9995k^2\) costs more than \(2.79v\). This compares individual charges. It does not assume the simultaneous spectral and volume inputs occur for an ambiguous traveling-plane datum.

## One fixed smooth Herglotz wave has an infinite physical fiber

There is already a simple infinite **chain** of examples after changing the illumination. In three dimensions set \(Y(\omega)=\omega_1+i\omega_2\). For real \(\epsilon\ne0\), use the smooth Herglotz incident field \((1+i\epsilon)j_1(kr)Y\) and the nonzero outgoing field \(-i\epsilon h_1^{(1)}(kr)Y\). Their sum is \((j_1(kr)+\epsilon y_1(kr))Y\). The real radial factor has infinitely many positive zeros by its sine and cosine asymptotics. The balls at those radii all give the same far field. The construction below gives a different feature: the component choices are independent, so \(q\) possible sites produce \(2^q\) distinct obstacles in a bounded region containing those sites. [Spherical Bessel and Hankel formulas](https://dlmf.nist.gov/10.49) · [Large-radius asymptotics](https://dlmf.nist.gov/10.52)

At every fixed \(k>0\) in \(\mathbb R^3\) there are one smooth Herglotz incident density, one fixed nonzero outgoing dipole, a bounded strictly convex real-analytic host \(K\), and infinitely many pairwise disjoint strictly convex real-analytic solids \(B_j\) disjoint from \(K\), with the following properties.

* For every finite set \(I\) of indices, \(K\cup\bigcup_{j\in I}B_j\) is a physical sound-soft obstacle for the same incident wave and the same outgoing dipole.
* When \(B_j\) is fluid, its interior contains exactly one connected component of the nonzero set of the native complex total. Both real quadratures are independent on every open part of that chamber.
* Every two different obstacles in this family have different far fields for **each** individual traveling plane at this same \(k\).

The component centers tend to infinity, and each candidate is bounded with connected exterior. Selecting \(q\) optional components gives a \(2^q\)-member Boolean family. The forward solutions, radiated pattern and illumination are fixed even as \(q\) increases. This realizes independent, one-chamber decisions for actual exterior Dirichlet scattering. The construction counts the single chamber inside each switched wall. The exterior can have additional chambers, and here the host has infinitely many. The finite bound in terms of all native chambers relies on the traveling incident wave.

### The radiating host and cancellation near one axis

Use cylindrical coordinates \(\rho=(x_1^2+x_2^2)^{1/2},z=x_3\), and write \(\Phi=e^{ik|x|}/(4\pi |x|)\). We will build a real axisymmetric entire Herglotz wave \(G\). The total, incident, and scattered fields are

\[
\begin{split}
 U&=(\partial_1+i\partial_2)(G+\Re\Phi)=(x_1+ix_2)\,H,
       \qquad H=\rho^{-1}\partial_\rho(G+\Re\Phi),\\
 p&=(\partial_1+i\partial_2)(G-i\Im\Phi),\qquad
 w=(\partial_1+i\partial_2)\Phi .
\end{split}
\]

Here \(\Im\Phi=\sin(k|x|)/(4\pi|x|)\) is an entire smooth-density Herglotz wave. The far coefficient of \(w\) is \(ik(\omega_1+i\omega_2)/(4\pi)\). For a regular real axial scalar the quotient defining \(H\) extends real analytically across the axis by its even radial Taylor series. In an axial ball its \(C^2\) norm is bounded by a constant times the \(C^4\) norm of the scalar on the ball. Indeed for an axial scalar \(f\) one has \(\rho^{-1}\partial_\rho f(x)=\int_0^1 t\,\Delta_{x_1,x_2}f(t x_1,t x_2,z)\,dt\), also at the axis by continuity. Thus a regular zero sphere of \(H\) persists as a nearby strictly convex analytic sphere under sufficiently small \(C^4\) scalar perturbations. Its poles are ordinary points of that wall, and both quadratures vanish there as everywhere else on \(H=0\).

With normalized surface measure \(d\sigma\), write \(Hg(x)=\int e^{ik\omega\cdot x}g(\omega)d\sigma(\omega)\) for the Herglotz transform in the following construction. Choose an axisymmetric smooth density \(g_0\) supported in two narrow polar caps, identically \(-ik/(4\pi)\) near the north pole and \(+ik/(4\pi)\) near the south pole, with \(g_0(-\omega)=\overline{g_0(\omega)}\). Then \(Hg_0\) is real and can be made arbitrarily small in \(C^4\) on every fixed ball by shrinking the caps. Near the positive axial direction, \(Hg_0+\Re\Phi\) decays faster than every inverse power of \(|x|\). Indeed average \(g_0\) along latitudes perpendicular to \(\hat x\). The resulting integral is \(\tfrac12\int_{-1}^1 e^{ik|x|t}a_{\hat x}(t)\,dt\). On uniform intervals near the ends \(a_{\hat x}\) is constant. Integration by parts yields the endpoint term

\[
  \frac{g_0(\hat x)e^{ik|x|}-g_0(-\hat x)e^{-ik|x|}}{2ik|x|}
                 =-\frac{\cos(k|x|)}{4\pi|x|}.
\]

The remaining integral is rapidly decreasing uniformly in a fixed smaller cone, by repeated integration by parts. The same argument with zero endpoint values applies to every smooth density supported in a fixed equatorial band. Interior elliptic estimates give the same rapid decay in \(C^4\) on fixed-radius balls whose centers recede on the positive axis. Only smoothness of the *angular density* is used. The associated spatial field is entire, and the radiation coefficient of \(w\) remains the indicated nonzero analytic function.

When \(G\) is small in a fixed ball around the origin, the first zero of \(\partial_r\Re\Phi\) gives the host wall. The equation for its dimensionless radius is \(t\sin t+\cos t=0\), which has a simple root in \((\pi/2,\pi)\). Thus \((\partial_r\Re\Phi)/r\) has a regular radial zero there. The perturbed strictly convex zero wall bounds a solid \(K\) containing the singularity at the origin.

### Infinitely many independent chambers

Fix a ball of radius just larger than \(r_*=t_*/k\), where \(t_*\) is the first positive zero of the spherical Bessel function \(j_1\). It is convenient to take the ball slightly larger still when measuring approximation errors. Take a smooth real even axial density \(a\) between zero and one, equal to one outside two very small polar caps and zero in smaller caps about the two poles. It is supported in a closed equatorial band strictly avoiding the poles. Its wave \(P=Ha\) approximates \(j_0(k|x|)\) as closely as desired in \(C^4\) on the ball. Indeed the full constant density gives exactly \(j_0\), and the uniform norms of all derivatives through order four of the difference are bounded by \(\max(1,k^4)\) times the normalized area of the two caps. Fix this single band and template for all the translated balls.

The quotient \(\rho^{-1}\partial_\rho j_0(k|x|)=-k j_1(k|x|)/|x|\) is strictly negative on \(0\le |x|<r_*\) and has a simple radial zero at \(r_*\). Choose the approximation and a tolerance \(\delta>0\) so that every real axial scalar within \(2\delta\) of \(P\) in \(C^4\) has a strictly convex regular zero wall of its quotient near that sphere, with the quotient strictly negative throughout the wall's interior. This follows from a fixed radial derivative bound in a collar and the strict interior sign off that collar.

Choose increasing centers \(R_j e_3\), put \(\epsilon_j=R_j^{-j}\), and set

\[
         G=Hg_0+\sum_{j\ge1}\epsilon_j P(x-R_j e_3).
\]

The partial scalar \(Hg_0+\Re\Phi+\sum_{\ell<j}\epsilon_\ell P(x-R_\ell e_3)\) has rapidly decreasing \(C^4\) norm on fixed balls translated along the positive axis, since each translated density is still smooth and supported in the same equatorial band. We can therefore take \(R_j\ge2^j\) far enough that this partial scalar has \(C^4\) norm \(<\delta\epsilon_j\) on the \(j\)-th translated ball. Choose the balls disjoint from each other and the host ball. Also require \(\epsilon_j\|P\|_{C^4(\mathbb R^3)}<2^{-j}\delta\min_{\ell<j}\epsilon_\ell\) for \(j\ge2\), and make the entire perturbation sufficiently small on the host ball by decreasing \(\epsilon_1\) and the subsequent bounds. Thus after division by \(\epsilon_j\) the final scalar lies within \(2\delta\) of the translated \(P\) in that ball. The angular series converges in \(C^\infty\): the \(s\)-th derivative of its \(j\)-th density is bounded by \(C_s\epsilon_j(1+kR_j)^s\). Its sum has Hermitian symmetry and axial invariance. Differentiating \(G-i\Im\Phi\) multiplies the density by \(ik(\omega_1+i\omega_2)\), proving the asserted regularity for the original incident field.

Let \(B_j\) be the solid bounded by the resulting zero wall. In its interior \(H\) has strict sign. Its nonzero set there is precisely the filled interior with the axial line segment deleted, which is connected in three dimensions. The enclosing zero wall traps the entire chamber, and \(x_1H,x_2H\) are independent on every open subset. The exterior of any finite selection of these solids and \(K\) is connected. The displayed \(U\) solves Helmholtz there, has zero trace on every selected wall, and has the fixed outgoing part \(w\). Uniqueness of the exterior Dirichlet problem proves physical equality of the complete columns.

Finally suppose a traveling plane matched two different selections. Their joint exterior is connected. In the ball-like solid installed in only one selection, the other native total supplies Dirichlet eigenfunctions at \(k^2\). For nonaxial incidence, rotating about the common axis gives a whole circle of distinct incident directions matching the same pair. Any number of their native totals restrict independently to this fixed solid: a linear dependence continues into the entire connected native exterior, and a finite sum of distinct incident planes cannot be outgoing unless its coefficients vanish (equivalently average its squared magnitude over expanding balls). This contradicts the finite eigenspace. For an axial plane the native quadratures are two independent axisymmetric eigenfunctions. The axisymmetric Dirichlet spectrum of the round ball of radius \(r_*\) has precisely one eigenfunction at \(k^2\), namely the degree-one zonal mode. Degree zero has radial roots at integer multiples of \(\pi\), higher degrees have strictly larger first roots, and the second degree-one root is larger. Isolate this eigenvalue in an interval. An arbitrarily small axisymmetric \(C^2\) normal graph preserves the count of eigenvalues in the interval in the axisymmetric subspace, by the min–max principle under an equivariant near-identity diffeomorphism. We chose the template tolerance small enough for this property at every \(B_j\). This excludes the axial plane as well.

The construction tests an argument based on local chamber witnesses, smooth walls, two independent quadratures, connected exterior and a genuine radiating source. It supplies no lower bound on the size of a fiber for a traveling plane. Equations (1) and the short paper's single-carrier theorem apply to that prescribed illumination.
