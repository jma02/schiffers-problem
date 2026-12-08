# The angular channels used by a returning prescribed plane

Let \(K\subsetneq H\) be compact regular closed sound-soft solids with connected exteriors, at any \(k>0\) in dimension \(n\ge2\). Fix the actual incident plane \(e^{ikd\cdot x}\). A regular closed fiber containing exactly two solids has this nested form, even if their walls touch. The candidate test below uses the angular far field of this **one fixed input** along an auxiliary positive interpolation. It bounds how much of its angular velocity may occupy independent receiver modes if the endpoint columns agree. The interpolation can be formed on one enclosing ball for every such pair. [One-chamber reduction](../one-chamber-nested-reduction.md)

## The inequality

Use the free-identity normalization \(S_t=I+F_t\) on \(\mathcal H=L^2(S^{n-1},d\omega)\), with usual surface measure, so \(f_t=F_t\delta_d\) is the normalized scattered column. Inner products are conjugate linear in the first argument. Suppose the positive generator \(P_t=iS_t^*\dot S_t\) has smooth angular kernel, and set
\[
 b_t=P_t(d,d)=-\Im\langle\delta_d+f_t,\dot f_t\rangle,\qquad
 E=\int b_t\,dt,\qquad L=\int\frac{\|\dot f_t\|^2}{b_t}\,dt.
\]
The projection interpolation below gives \(0<E,L<\infty\), with \(b_t,\|\dot f_t\|>0\) at finite \(t\). A smooth outward path with positive speed on some open wall patch at each time also suffices. Define the positive trace-one operator
\[
 T=\frac1E\int b_t\,\frac{\dot f_t\otimes\dot f_t}{\|\dot f_t\|^2}\,dt,
 \qquad (\xi\otimes\xi)v=\xi\langle\xi,v\rangle.
\]
Write \(p_1\ge p_2\ge\cdots\ge0\) for its eigenvalues, with zeros appended for finite rank. Equality of the endpoint columns at \(d\) requires
\[
 \boxed{\qquad L\sum_{j\ge1}\frac{p_j}{j}\ \ge\ 2\pi. \qquad} \tag{1}
\]
Everything in (1) is invariant under increasing reparametrization. For a finite-dimensional receiver projection \(Q\), let \(r_1\ge\cdots\ge r_m\) be the eigenvalues of \(QTQ\) on its range. One may also restrict the integral for this compression to any time subinterval, retaining the full \(E\) in the denominator. Min–max gives \(r_j\le p_j\), so the candidate pair is excluded whenever
\[
 L\left[1-\sum_{j=2}^m(1-1/j)r_j\right]<2\pi. \tag{2}
\]
Thus two receiver modes already give the explicit correction \(r_2/2\). Computing \(L,E\) still uses the full column power and the candidate interpolation. A second incoming angle is unnecessary.

### Proof

Put \(z=f_t-f_0\). At a return the linear terms in the integrated formula for \(b_t\) vanish, giving \(E=-\Im\int\langle z,\dot z\rangle\,dt\). The point evaluation on \(\delta_d\) is taken against a smooth kernel throughout. Change variable to \(s\) with \(ds/dt=\|\dot f_t\|^2/b_t\). Then \(0<s<L\), \(\int_0^L\|z_s\|^2ds=E\), and \(z\) is a periodic \(H^1\) curve. Use orthonormal Fourier coefficients \(c_m\in\mathcal H\) for \(z_s\) on \([0,L]\), with temporal factors \(e^{2\pi ims/L}/\sqrt L\). Its mean is zero. Integration of the nonconstant modes of \(z_s\) gives
\[
 \sum_{m\ne0}\|c_m\|^2=E,\qquad
 T=E^{-1}\sum_{m\ne0}c_m\otimes c_m,\qquad
 \frac{2\pi E}{L}=\sum_{m\ne0}-\frac{\|c_m\|^2}{m}.
\]
For every \(h\ge1\), the sum of the squared norms of \(c_{-1},\ldots,c_{-h}\) is at most \(E\sum_{j\le h}p_j\). Indeed their positive outer products are dominated by \(ET\), and their span has dimension at most \(h\). Discard the terms for \(m>0\) from the last identity and sum the partial-sum inequalities with weights \(1/h-1/(h+1)\). This proves (1). The factor \(1/j\) is sharp for Hilbert-space loops with the given velocity spectrum. Assign \(c_{-j}=\sqrt{Ep_j}\,e_j\) to orthogonal unit receiver modes and set all other coefficients to zero, choosing \(L=2\pi/\sum_j p_j/j\). This is a sharpness statement for the Fourier inequality.

## An interpolation for every nested last pair

Choose a ball \(B\) with \(H\Subset B\). On \(X_K=\{u\in H^1(B):u=0\ \text{quasi-everywhere on }K\}\) use the \(H^1(B)\) inner product. Define \(X_H\subset X_K\) in the same way and let \(\Pi\) be orthogonal projection onto \(X_K\ominus X_H\). Add
\[
             t\,\langle\Pi v,\Pi u\rangle_{H^1(B)},\qquad 0\le t<\infty ,
\]
to the truncated outgoing Dirichlet form with test function \(v\), trial function \(u\), and the exact exterior Dirichlet-to-Neumann map on \(\partial B\). Keep the incident boundary load fixed. The endpoint at zero is the physical \(K\) problem. The penalty is an auxiliary selfadjoint form determined by the two candidates. This choice enforces the variational Dirichlet condition even at a rough wall of positive capacity.

For finite \(t\) the form satisfies the usual Gårding bound with the additional nonnegative term. It is Fredholm of index zero by coercivity after a compact mass shift. A homogeneous outgoing solution vanishes off \(H\) by the imaginary flux identity, Rellich and continuation. Tests supported off \(H\) belong to \(X_H\), so the equation is free there, including across the reporting sphere with its exact exterior boundary condition. For such a solution \(u\), Sobolev locality gives \(u\perp_{H^1}X_H\): \(u,\nabla u\) vanish almost everywhere off \(H\), and \(v,\nabla v\) vanish almost everywhere on \(H\) for \(v\in X_H\). Hence \(\Pi u=u\). Testing in the interior of \(B\setminus K\) now gives
\[
                   -(1+t)\Delta u+(t-k^2)u=0 .
\]
The zero exterior continuation and unique continuation in the connected exterior of \(K\) give \(u=0\). This proves invertibility. The same argument applies with the incoming exterior boundary condition. Flux conservation gives a unitary \(S_t\) (equivalently its isometry and its index zero as identity plus smoothing).

As \(t\to\infty\), the solutions for bounded incident loads stay bounded in \(H^1(B)\). Otherwise normalize a diverging sequence. The Gårding bound yields bounded \(t\|\Pi u\|^2\) on the normalized sequence. Its weak limits belong to \(X_H\) and solve the homogeneous outgoing problem there by testing against \(X_H\). Uniqueness makes every limit zero. Compactness in \(L^2(B)\) and the Gårding estimate then contradict unit norm. The same limit argument with a fixed load identifies the weak limit as the physical \(H\) solution. Angular derivatives of the incident plane have smooth boundary loads of all orders. The output far field and each of its receiver derivatives are bounded smooth linear functionals of the reporting-sphere traces and the known incident wave. Applying the uniform bound to incidence derivatives and using compactness of the angular spheres gives convergence \(S_t-I\to S_H-I\) in smooth kernel topology. In particular there is trace-norm convergence, by expanding smooth kernels in spherical harmonics.

For smooth incoming densities the differentiated variational equation and exterior Green identity give
\[
 \langle g,P_t g\rangle
   =\frac{\|\Pi U_{t,g}\|_{H^1(B)}^2}{2k|C_n|^2},
 \qquad C_n=(2\pi/k)^{(n-1)/2}e^{-i\pi(n-1)/4}.
\]
Here \(U_{t,g}\) has incident field \(\int e^{ik\omega\cdot x}g(\omega)\,d\omega\), whose outgoing amplitude is \(C_ng\). The derivative has zero incident amplitude. Polarization and smooth angular approximation give the kernel identity at \(\delta_d\). If \(b_t=0\), then \(U_t\in X_H\) and its penalty vanishes against every test, so \(U_t\) is the physical solution for \(K\). That solution cannot vanish on the nonempty fluid open subset in \(H\setminus K\), by continuation and its nonzero incident wave. Thus \(b_t>0\), and the same identity implies \(\dot f_t\ne0\). [Fixed-input Green identity and normalization](../../Schiffer_Ansh/scratchpad/monotone-scattering-path.md)

For completeness the full half-line causes no divergent angular energy. Local trace-norm differentiability follows from differentiating the bounded variational inverse and the smooth kernels. The logarithmic derivative of the unitary Fredholm determinant is \(-i\operatorname{tr}P_t\). Since the determinant converges to the nonzero determinant of \(S_H\), its continuous argument has a finite limit: the terminal values lie in one open arc. Consequently \(M=\int_0^\infty\operatorname{tr}P_t\,dt<\infty\). Positivity gives \(\|\dot f_t\|^2=\|P_t\delta_d\|^2\le\|P_t\|b_t\), first for smooth approximants. Thus \(L\le M\). For \(E_T=\int_0^T b_t\,dt\), integration of the point-evaluation term in \(b_t\), boundedness of the columns in smooth angular norms, and Cauchy–Schwarz give \(E_T\le C+C\int_0^T\|\dot f_t\|dt\le C+C\sqrt{ME_T}\). This bounds \(E_T\) uniformly and proves \(E<\infty\). Under a return, the convergence of the endpoint columns also holds at the actual point \(d\), allowing the cancellation used in (1). [Fredholm determinant continuity and differentiation, Appendix B.5](https://math.mit.edu/~dyatlov/res/res_final.pdf#page=509)

## Strict improvement on physical endpoints

For a smooth increasing path of concentric balls in three dimensions, take its radius \(r\) as the parameter and fix any inner radius \(a>0\). The older single-column path test excludes \(L\le 2\pi\). There are outer radii \(b\) at which \(L>2\pi\) and (1) still excludes the pair. This works for every chosen incident direction. [Earlier path test and spherical generator](../../Schiffer_Ansh/scratchpad/monotone-scattering-path.md)

Indeed the scattering eigenvalue in angular degree \(\ell\) moves with clockwise speed \(2k q_\ell(kr)\), where \(q_\ell(x)=[x^2|h_\ell^{(1)}(x)|^2]^{-1}\). The addition theorem gives
\[
 \frac{d L}{d b}=2k\,
 \frac{\sum_{\ell\ge0}(2\ell+1)q_\ell(kb)^2}
      {\sum_{\ell\ge0}(2\ell+1)q_\ell(kb)}>0.
\]
This is bounded below by a positive multiple of \(k\) for large \(kb\): \(q_\ell(x)\ge1/2\) for \(\ell\le x/2\) and large \(x\), while the squared-Hankel polynomial gives \(q_\ell(x)\le\min(1,C(x/\ell)^4)\) for \(\ell\ge2\). Both sums are therefore comparable to \(x^2\). Hence \(L=2\pi\) at some finite \(b_0>a\). On any positive radius interval, \(\dot f_r\) spans at least two angular dimensions. Its nonzero degree-zero and degree-one projections have a modulus ratio varying with \(r\), since \(q_0(x)=1\) and \(q_1(x)=x^2/(1+x^2)\). At \(b_0\) the compression to the two directions of those projections has \(r_2>0\). Continuity of \(L\) and this finite compression now yields (2) for an open interval \(b>b_0\) where the scalar \(2\pi\) test no longer excludes the endpoints. [Squared-Hankel recurrence and joint large-radius estimates](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md)

The construction supplies an all-size necessary condition on each candidate pair. An arbitrary pair can have a large \(L\). No uniform strict reverse of (1), no numerical aperture-independent margin, and no exclusion of the final unrestricted pair follows from the condition alone.

## How many full turns must the entire scattering operator make?

For the projection interpolation let \(M(K,H)=\int_0^\infty\operatorname{tr}P_t\,dt\), \(W_t=S_t^*S_K\), and \(W_\infty=S_H^*S_K\). Its generator \(Q_t=-iW_t^*\dot W_t=W_t^*P_tW_t\) is positive, so the relative eigenangles travel counterclockwise. Write \(\alpha_j\in(0,2\pi)\) for the arguments of all the nonunit eigenvalues of \(W_\infty\), with multiplicities. If \(r\) independent angular distributions satisfy \(W_\infty g=g\), then
\[
  M(K,H)\ \ge\ 2\pi r+\sum_j\alpha_j
      \ \ge\ 2\pi r+\|S_H-S_K\|_1 .                                 \tag{3}
\]
For the prescribed traveling plane, a coincidence supplies \(r\ge2\). Its incoming measures \(\delta_d\) and \(JS_K\delta_d\), where \(Jg(\theta)=\overline{g(-\theta)}\), generate the common total and its complex conjugate. The second has a single atom at \(-d\) and a smooth tail. The trace-norm remainder is strictly positive for distinct regular closed solids by all-incidence uniqueness. [Returning measures](22-relative-angular-cost.md) · [Variational all-incidence uniqueness](../finite-waves-for-arbitrary-regular-closed-solids.md)

Here is the argument at individual cuts. For \(0<a<2\pi\) with \(\zeta=e^{ia}\notin\sigma(W_\infty)\), let \(N(a)\) be the total multiplicity of the encounters of \(W_t\) with \(\zeta\). They all occur in a compact \(t\)-interval because \(W_t\to W_\infty\) in norm. At finite time \(W_t-I\) is smoothing and real analytic in \(t\). Its generator is strictly positive on every nonzero angular distribution: if the tested penalty vanished, the unpenalized native total would vanish on an open subset of \(H\setminus K\). Unique continuation, uniqueness of the entire-incident-plus-outgoing decomposition, and injectivity of the angular Fourier representation exclude this. The smooth eigenvectors at a cut therefore have strictly positive angular speed. Analytic finite-cluster reduction gives finitely many crossings, with only simple poles of the cut resolvent, including at multiple crossings.

If \(N(a)<r\), choose a nonzero returning \(g\) annihilating all crossing eigenvectors. Off the poles put \(C_t=i(\zeta+W_t)(\zeta-W_t)^{-1}\). Its derivative is \(2(\zeta-W_t)^{-*}Q_t(\zeta-W_t)^{-1}\). The scalar obtained by testing the smoothing difference \(C_t-C_0\) on \(g,g\) thus increases strictly from zero. It continues through every pole: a smooth analytic crossing eigenvector pairs to zero with \(g\) at the crossing, and its squared pairing vanishes to order at least two. On the terminal interval \(C_t-C_0\) converges in smooth kernel topology. Indeed the cut inverse is a scalar identity plus smoothing, by the resolvent identity and uniform invertibility; sandwiching the bounded inverse between smooth kernel factors gives convergence in every smooth seminorm. Since \(W_\infty g=g\), the terminal scalar is zero. This contradiction proves \(N(a)\ge r\). This argument extends the earlier smooth-motion cut proof to touching compact regular closed endpoints. [Earlier spectral-cut proof](../../Schiffer_Ansh/scratchpad/nested-one-wave-finite-jet-and-phase.md)

For two regular cuts \(a<b\), conservation of the finite spectral dimension on the arc \((a,b)\) gives \(N(a)-N(b)=\#\{j:a<\alpha_j<b\}\). The path starts at the identity, and every crossing of the lower or upper endpoint enters or leaves that arc respectively. Counting first on finite time intervals and integrating the speeds of orthonormal crossing branches over any angular interval away from \(1\) gives \(\int_0^{2\pi}N(a)\,da\le M(K,H)\) by monotone convergence. Taking \(b\uparrow2\pi\) outside the endpoint spectrum yields \(N(a)\ge r+\#\{j:\alpha_j>a\}\). Angular integration proves (3), including convergence of the positive angle sum. In particular the full endpoint correction includes the count of every occupied angular arc. Also \((M(K,H)-\sum_j\alpha_j)/(2\pi)\) is an integer: the two phases exponentiate to the same Fredholm determinant \(\det W_\infty\). Independent tests at multiple cuts do not require disjoint sets of eigenbranches. In a finite-dimensional space the strictly positive diagonal evolution with speeds \(2\pi\) on \(r\) basis vectors and \(\alpha_j\) on the other vectors, for time one, attains equality in (3)'s first bound for any such endpoint angles. Thus no larger correction depending only on positive unitary motion, \(r\), and the endpoint spectrum works in general. This example concerns ordinary Hilbert modes. It does not realize a prescribed-plane coincidence of obstacles.

In fact the integer is exactly \(N(a)-\#\{j:\alpha_j>a\}\) for every regular cut. For the branch \(\operatorname{Arg}_a\in(a-2\pi,a)\) with \(\operatorname{Arg}_a(1)=0\), the trace of \(\operatorname{Arg}_a W_t\) differentiates to \(\operatorname{tr}Q_t\) off the crossings. This follows from the trace derivative of the local analytic logarithm and cyclicity, first on finite spectral clusters and on the cut-free complement by holomorphic functional calculus for identity plus trace class. Its jump is \(-2\pi\) per upward crossing. Trace-norm convergence and the open terminal cut pass the identity to infinity, giving \(M(K,H)=2\pi N(a)+\operatorname{tr}\operatorname{Arg}_a W_\infty\).

## Three modes per buried chamber, including at resonance

Let \(C_i\) be any disjoint open subsets of \(H^\circ\setminus K\). Write \(m=\sum_iN_{C_i}^{\le}(k^2)\) with the Dirichlet count and multiplicities. Then
\[
                M(K,H)\ \ge\ 2\pi m+\sum_j\alpha_j.                  \tag{4}
\]
For a regular-closed last pair one can take its bounded complex-nonzero chamber \(C\). The native real and imaginary quadratures on \(C\) are independent eigenfunctions at \(k^2\) by continuation to the incident traveling plane. The positive simple ground state lies strictly below \(k^2\). Thus \(m\ge3\) and the single-plane coincidence requires \(M(K,H)\ge6\pi+\sum_j\alpha_j>6\pi\).

To see (4), use the standing boundary condition on the smooth reporting sphere, with incoming and outgoing amplitudes \(u_{\rm in},u_{\rm out}\) related by
\[
                  u_{\rm out}=\bar\zeta\,S_K u_{\rm in}.
\]
At finite \(t\) it is exactly the cut under consideration: \(W_tg=\zeta g\) if and only if \(S_t g=\bar\zeta S_K g\). The standing boundary operator is a selfadjoint Dirichlet-to-Neumann graph with negative first-order principal symbol, apart from countably many cuts. To recall its construction, use the diagonal incoming and outgoing free Hankel traces \(H_-,H_+\) in unitary angular coordinates. Away from the free comparison cuts, \(T_0=H_-+\bar\zeta H_+\) has an inverse from the sphere trace space to factorially decreasing angular coefficients. For the relative graph the actual trace equals \([I+\bar\zeta H_+(S_K-I)T_0^{-1}]\) times the free tentative trace. The correction is smoothing: \(H_+(S_K-I)\) is the scattered trace of \(K\) at the smooth sphere. Invertibility fails only at comparison eigenvalues where a channel also gives zero trace on the reporting sphere. The analogous radial derivative yields a smoothing perturbation of the free standing graph. The Hankel flux identity and unitarity give its symmetry. A kernel vector of the resulting truncated problem reconstructs the unique channel by this trace inverse, and joining the standing exterior recovers the scattering solution with that input. Zero Cauchy data on the reporting sphere would give a compactly supported homogeneous outgoing solution, which finite-time invertibility already excludes. The same construction applies at the two physical endpoints. All sphere operations are outside \(H\). [Standing-sphere construction and the smooth separated-wall phase formula, sections 2–3](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md)

Let \(a_0\) be the resulting initial Hermitian form on \(X_K\), \(a_\infty=a_0|_{X_H}\), and \(a_t=a_0+t\|\Pi\,\cdot\|^2\). At the regular cuts just obtained both endpoint forms are nondegenerate because the corresponding scattering endpoints avoid the cut. Their negative indices are finite by the Gårding bound and compact mass embedding. The total crossing count is
\[
                  N(a)=\operatorname{ind}_-a_0-\operatorname{ind}_-a_\infty .
\]
Indeed the derivative of the form on any kernel of \(a_t\) is positive definite; a zero penalty there would give a kernel of \(a_0\). The index decreases by precisely its kernel dimension. The terminal index stabilizes to that of \(a_\infty\). The lower bound follows by testing its negative space. For the upper bound, excess nonpositive eigenvectors could be chosen of unit \(L^2(B)\) norm and orthogonal to the negative space of \(a_\infty\) by taking combinations. The uniform Gårding bound gives bounded \(H^1\) norm and bounded \(t\|\Pi u\|^2\); a subsequence has a unit strong \(L^2\) limit in \(X_H\). Weak lower semicontinuity after a compact mass shift gives a nonpositive value of \(a_\infty\) on that orthogonal complement, contradicting nondegeneracy.

The negative eigenvectors of \(a_\infty\) and the zero extensions of all the indicated chamber modes span an \(a_0\)-nonpositive space of dimension \(\operatorname{ind}_-a_\infty+m\). Their gradients and values have disjoint supports up to null sets, and the chamber modes have zero trace on the reporting sphere. In a nondegenerate form with finite negative index, the projection of any nonpositive subspace onto the negative spectral space is injective. Hence \(N(a)\ge m\), including the chamber eigenvalues exactly at \(k^2\). For infinitely many pieces first take finite subsums. The exceptional comparison cuts are countable, so the arc count and integral proof of (3) yield (4). This gives the required lower bound for rough, touching walls without constructing an eigenconormal on either wall. The earlier smooth separated-wall identity computes the complete shell count.

Finally suppose a smooth fixed-data list contains \(L_{\rm list}\ge2\) candidates, of which \(L_c\) are connected, and let \(H\) denote their common **greatest regular closed** generator from the chamber graph. For each smooth member \(K\), all \(b(K)\) bounded native complex-nonzero chambers are disjoint open subsets of \(H^\circ\setminus K\). Each contributes the three modes above. Choose an inclusion-minimal smooth witness with \(b(K)\ge\lceil\log_2 L_{\rm list}\rceil\). Then
\[
 M(K,H)\ \ge\ 6\pi b(K)+\sum_j\alpha_j(K,H)
          \ \ge\ 6\pi\lceil\log_2 L_{\rm list}\rceil+\sum_j\alpha_j(K,H).
\]
If \(L_c\ge2\), there is also a connected smooth witness \(K_c\) with the corresponding lower bound \(6\pi(L_c-1)+\sum_j\alpha_j(K_c,H)\). The two witnesses may differ, and the hull may have a rough wall. These are bounds on the projected scattering path from a selected candidate to its hull. [Finite-list witness theorem](../../finite_list_short.tex#L161) · [Graph classification and greatest regular closed generator](../one-chamber-nested-reduction.md)

The negative-space comparison also works for an **absolute** cut and an arbitrary containing guard \(Q\). Take \(K\subset Q\), both with connected exteriors, and \(C_i\subset Q^\circ\setminus K\) as above. Use the same scalar standing condition \(u_{\rm out}=z u_{\rm in}\) on a sphere strictly enclosing \(Q\). For a regular cut, let \(N_D^{\rm abs}(z)\) count clockwise encounters of \(S_t\) with \(z\) along the projection path from the empty obstacle to \(D\). Exclude \(1\), the free sphere graph exceptions, and the spectra of \(S_K,S_Q\). Writing \(a_{D,z}\) for that standing form on \(X_D\), its index loss from the empty obstacle gives
\[
 N_Q^{\rm abs}(z)-N_K^{\rm abs}(z)
 =\operatorname{ind}_-a_{K,z}-\operatorname{ind}_-a_{Q,z}
 \ \ge\ \sum_i N_{C_i}^{\le}(k^2).
\]
Here the regularity of the cut makes the initial form \(a_{K,z}\) nondegenerate. The same disjoint nonpositive trial space proves the inequality, including the endpoint energy of each chamber. Thus if \(Q\) contains the hull of the witness, the difference is at least \(3b(K)\) at every such absolute cut.

## Exact winding integer for the variational space supported in the difference

For the relative projection path above there is an exact identification for arbitrary nested compact regular closed \(K\subsetneq H\) with connected exteriors:
\[
 \begin{split}
 Z&=\{u\in X_K:u=0\ \text{a.e. in }B\setminus H\},\\
 N_Z^{\le}(k^2)
  &=\#\{\text{eigenvalues at most }k^2\text{ of }\|\nabla u\|_2^2
       \text{ on }Z\text{ in its }L^2\text{ closure}\},\\
 M(K,H)&=2\pi N_Z^{\le}(k^2)+\sum_j\alpha_j .                       \tag{5}
 \end{split}
\]
The use of the actual variational space \(Z\) permits rough positive-capacity interfaces. Its mass embedding is compact. Formula (4) follows as well by embedding each of its chamber trial spaces in \(Z\).

Here are the compression and sign details of (5). Identify \(X=X_K\) and its dual by the \(H^1(B)\) inner product, put \(Y=X\ominus X_H\), and denote its projection by \(\Pi\). Let \(A_+,A_-=A_+^*\) be the invertible initial outgoing and incoming form operators on \(X\). For \(y\in Y\) the forcing represented by \(y\) annihilates \(X_H\), so is supported in \(H\), away from the reporting sphere. Define
\[
 T_+=\Pi A_+^{-1}|_Y=R+iI,\qquad R=R^*,\quad I=I^* .
\]
The outgoing flux identity gives \(\langle y,Iy\rangle=c\|u^\infty_+\|^2\), \(c>0\), for \(u_+=A_+^{-1}y\). Indeed \(\langle y,A_+^{-1}y\rangle\) is the conjugate of the outgoing form tested on \(u_+,u_+\); its imaginary part is the outward radiated power. Thus \(I\ge0\) is compact. The source-to-radiation map is compact since its solutions are uniformly bounded in \(H^1(B)\) for unit forcings and the free exterior trace-to-far-field map on a sphere separated from \(H\) is smoothing.

For regular \(a\) use \(z=e^{-ia}\) and the relative standing condition \(u_{\rm out}=zS_Ku_{\rm in}\) as above. If \(A_z\) is the standing form operator on \(X\), then
\[
                  \Pi A_z^{-1}|_Y=R+cI,\qquad
                     c=\cot(\arg(z)/2),\quad 0<\arg(z)<2\pi .
\]
For the same forcing let \(u_+,u_-\) be the outgoing and incoming solutions. Their difference is homogeneous, so its outgoing coefficient equals \(S_K\) applied to its incoming coefficient. It follows that \((z u_+-u_-)/(z-1)\) satisfies the standing condition and has the same unit forcing coefficient. Compression and \(A_-^{-1}=(A_+^{-1})^*\) give the formula. In particular \(c\to+\infty\) for the counterclockwise cuts \(a\uparrow2\pi\).

Both \(A_z\) and its form restriction to \(X_H\) are invertible at the regular cuts. Hence \(X\) splits as \(X_H\) and its \(a_{0,z}\)-orthogonal complement \(A_z^{-1}Y\): one solves on \(X_H\) to subtract the first component. On the complement the form, pulled back by \(A_z^{-1}:Y\to A_z^{-1}Y\), is exactly the compression \(R+cI\). Consequently \(R+cI\) is nondegenerate and \(\operatorname{ind}_-(R+cI)=N(a)\). Also \(R\) is coercive modulo compact operators. At any one regular cut \(A_z^{-1}\) is bounded, selfadjoint, invertible and has only finitely many negative directions; it is uniformly positive modulo finite rank. Compressing this bound to \(Y\) and subtracting the compact operator \(cI\) proves the assertion.

Let \(E_0=\ker I\). The outgoing solution map is an isomorphism \(E_0\to Z\) in the indicated \(H^1\) norms. A zero far field gives a solution vanishing off \(H\) by Rellich and continuation. Conversely \(u\in Z\) produces \(y=A_+u\in Y\) by Sobolev locality on \(H\) and its complement; its solution has zero far field. The two maps are bounded inverses. For this pair, \(\langle y,Ry\rangle=\|\nabla u\|_2^2-k^2\|u\|_2^2\); the sphere term vanishes because \(u\) is supported away from it. Hence the spectral subspace of the compression \(R|_{E_0}\) for values at most zero has dimension \(m_0=N_Z^\le(k^2)\); equivalently both are the maximal dimension of a nonpositive subspace in congruent forms. Write \(E_-\) for this finite-dimensional subspace.

For sufficiently large \(c>0\), \(R+cI\) is uniformly positive on \(E_-^\perp\) in \(Y\). Otherwise choose \(c_j\to\infty\) and unit \(y_j\in E_-^\perp\) with upper limit of their quadratic forms at most zero. Boundedness of \(R\) gives \(\|I^{1/2}y_j\|\to0\). A weak limit \(y\) lies in \(E_0\cap E_-^\perp\), on which \(R\) has a positive lower bound \(\delta\) because its compression remains coercive modulo compact operators. If the bound in the full Gårding inequality is \(\delta_0>0\), its application to \(y_j-y\) gives
\[
 \liminf_j\langle y_j,Ry_j\rangle
       \ge\delta\|y\|^2+\delta_0(1-\|y\|^2)>0,
\]
which contradicts \(I\ge0\). Thus \(N(a)\le m_0\) for large regular \(c\). The reverse inequality holds because \(E_-\) is nonpositive also for \(R+cI\), which is nondegenerate at a regular cut. Finally \(\sum_j\alpha_j<\infty\), so all nonunit endpoint angles stay below some \(a_*<2\pi\). Taking a regular \(a>a_*\) sufficiently near \(2\pi\) in the exact lift identity gives (5). For smoothly separated walls \(Z\) is the ordinary Dirichlet shell space and (5) recovers the earlier smooth formula with the projection-path phase lift. [Smooth separated-wall comparison](../../Schiffer_Ansh/scratchpad/soft-nested-relative-phase-index.md)
