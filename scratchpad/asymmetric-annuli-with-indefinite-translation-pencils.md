# Asymmetric nested ovals with arbitrarily many exact shell doublets

For every integer \(M\ge1\) there are strictly nested planar strictly convex real-analytic obstacles \(K\Subset D^\circ\), each having trivial Euclidean symmetry group, with the following properties. Write \(C=D^\circ\setminus K\) and list its Dirichlet eigenvalues with multiplicity. The first eigenvalue is simple. Each of the next \(M\) distinct levels is an exact doublet,
\[
 \lambda_{2m}(C)=\lambda_{2m+1}(C),\qquad
 \lambda_{2m-1}(C)<\lambda_{2m}(C)<\lambda_{2m+2}(C)
 \quad(1\le m\le M).
\]
For **every** \(0<k^2<\lambda_{2M+2}(C)\) and **every** single incident direction, \(K\) and \(D\) give different full complex sound-soft far fields. In particular the spectral multiplicity required of the two real phases is attained exactly at arbitrarily many frequencies in one and the same pair. The distinction at each such frequency comes from the signs of the two first-order eigenvalue shifts under inner translations.

For an independent real basis \(\phi_1,\phi_2\) at a doublet and the solid outward normal \(\nu\) on \(\partial K\), put
\[
 H(v)_{ij}=\int_{\partial K}(v\cdot\nu)\,
                    \partial_\nu\phi_i\,\partial_\nu\phi_j\,ds .
\]
The shapes constructed below have \(\det H(v)<0\) for every nonzero \(v\) at each of the \(M\) doublets. Recall why this excludes a collision. A matching wave would give the real eigenbasis \(\Re U,\Im U\) of the inner physical total in the shell. For any translation \(v\) perpendicular to its incident direction \(d\), the physical bilinear pressure identity gives \(\int_{\partial K}(v\cdot\nu)(\partial_\nu U)^2=0\). Thus \(H(v)\) in that basis is scalar and has nonnegative determinant. Under real basis change its determinant is multiplied by a positive factor. This argument includes zero backscatter. At all simple eigenvalues, or off the spectrum, the two independent real phases already exclude matching. [Translation test and physical pressure identity](transverse-translation-at-a-shell-doublet.md)

## The annulus and the controls for all doublets

Start from a circular annulus \(a<r<R\) with \(a>0\) and \(R-a\) sufficiently small with respect to \(a,M\). Separate the angular orders \(j\). The radial problem after multiplication by \(\sqrt r\) is the Dirichlet operator \(-\partial_r^2+(j^2-1/4)/r^2\). The first radial eigenvalue strictly increases with \(j\) by min–max. The second radial energy at \(j=0\) exceeds the first radial energy at \(j=M+1\) when the annulus is thin, by comparison with \((2\pi/(R-a))^2\) and \((\pi/(R-a))^2\) plus bounded potential errors. Hence the required first \(M\) doublets are isolated, with orthonormal bases
\[
        f_m(r)\cos m\theta,\qquad f_m(r)\sin m\theta .
\]
The two endpoint derivatives of \(f_m\) are nonzero by ODE uniqueness.

Specify each convex curve by its support function in the outward normal angle \(\theta\). A small analytic perturbation of a positive constant gives a strictly convex analytic Jordan curve since \(h+h''>0\). At a reference circle the first variation of \(h\) is precisely the normal velocity. Choose an integer \(p>2M+1\) and a real \(\alpha\) with \(\alpha/\pi\) irrational. Write \(P(\theta)=\cos p\theta+\cos((p+1)\theta+\alpha)\). For a real parameter \(T>0\) fixed below, use the support functions
\[
\begin{split}
 h_D&=R+\epsilon\sum_{j=1}^M T^j\cos((2j+1)\theta)+\epsilon^2P(\theta),\\
 h_K&=a+\sum_{j=1}^M\big(s_j\cos(2j\theta)+t_j\sin(2j\theta)\big)
              +\epsilon^2P(\theta).
\end{split}
\]
In a neighborhood of zero each isolated two-dimensional shell spectral projection has a real-analytic orthonormal frame after pullback to the reference annulus. One may extend the boundary parametrizations to a diffeomorphism using disjoint radial collars, pull back the mass and stiffness forms and use the Riesz projection followed by orthonormalization of the projected reference basis. The two equations setting the diagonal difference and the off-diagonal entry of the reduced real symmetric matrix to zero preserve that doublet. At the baseline its first variation is the ordinary Dirichlet Hadamard matrix. Changes of orthonormal frame produce no extra terms at a scalar matrix. [Repeated-level Hadamard formula](local-deformations-at-an-actual-shell-doublet.md)

For the inner controls the diagonal difference and twice the off-diagonal entry in the \(m\)-th cluster are proportional with the same nonzero factor to the integrals of the normal speed against \(\cos(2m\theta)\) and \(\sin(2m\theta)\), respectively. This follows by squaring the two reference conormals and taking their product. The sign is positive for a displacement of the inner wall into the shell. Consequently the Jacobian of the \(2M\) equations in the \(2M\) inner controls is block diagonal and invertible. Every linear-in-\(\epsilon\) outer perturbation has odd Fourier order and has zero Hadamard matrix at each of the clusters. The implicit function theorem supplies \(s_j,t_j=O(\epsilon^2)\) preserving all \(M\) doublets exactly, with possibly shifted eigenvalues. The isolated gaps persist.

At \(\epsilon\ne0\), the support functions of both bodies have nonzero harmonics \(p,p+1\) with exactly the two phases displayed. A translation adds only first harmonics. A rotation preserving either body would have period common to the two consecutive harmonics and hence would be the identity rotation. Reflection about any line of angle \(\varphi\) would require \(p\varphi\in\pi\mathbb Z\) and \((p+1)\varphi+\alpha\in\pi\mathbb Z\), which is impossible. A bounded body is preserved by no nonzero translation. Thus both wall asymmetries persist independently of all \(2M\) correction coefficients.

## Translation derivatives at the deformed clusters

At \(\epsilon=0\) the matrix \(H_m(v)\) vanishes for every \(m\ge1\), by the angular orders of the normal and the two reference modes. We compute its first derivative with the inner circle stationary to first order. Begin with the sole outer normal speed \(\cos((2m+1)\theta)\). The Eulerian derivative of either eigenfunction solves the same Helmholtz equation since the first-order eigenvalue shift is zero. Its inner trace is zero. Its outer trace is minus that normal speed times the old outer conormal. In angular order \(m+1\) the resulting inner conormal derivatives of the two basis functions are
\[
                  B_m\cos((m+1)\theta),\qquad
                 -B_m\sin((m+1)\theta),
\qquad B_m=-\tfrac12 f_m'(R)V_{m+1}'(a)\ne0 .
\]
Here \(V_{m+1}\) is the solution of the radial angular-order \(m+1\) equation at the base \(m\)-th frequency, with \(V_{m+1}(a)=0,\ V_{m+1}(R)=1\). This frequency is strictly below the first radial level of order \(m+1\); uniqueness for the radial Cauchy problem gives \(V_{m+1}'(a)\ne0\). The other forced angular order is \(3m+1\) and its products with the original conormals have no order one. Eigenbasis derivatives can also contain angular order \(m\) in the original eigenspace; their products have orders \(0,2m\) and make no contribution.

Writing \(v=(v_1,v_2)\) and integrating against \(v_1\cos\theta+v_2\sin\theta\) gives the first derivative from this one outer harmonic,
\[
              c_m\begin{pmatrix}v_1&-v_2\\-v_2&-v_1\end{pmatrix},
     \qquad c_m=\pi a f_m'(a) B_m\ne0 .
\]
For an arbitrary outer speed of odd order \(l\ge3\), first-order mode products can have angular order one only if \(l=2m+1\) or \(l=2m-1\). This follows directly from the outer trace, which has angular orders \(|l-m|,l+m\). The \(2m-1\) contribution, when present, is bounded in matrix norm by \(C_m |v|\) for unit coefficient; isolation of the reference doublet makes the radial problems well posed off order \(m\). In the chosen sum its coefficient is \(T^{m-1}\), whereas the displayed matrix has coefficient \(T^m\). Choose a single finite \(T\) so large that \(C_m T^{m-1}<|c_m|T^m/2\) for every \(2\le m\le M\). There is no lower-order contribution for \(m=1\). For each \(m\) the leading matrix therefore has one positive and one negative eigenvalue uniformly on \(|v|=1\). The remaining \(O(\epsilon^2|v|)\) error in \(H_m(v)\) follows by smooth dependence of the projected eigenfunctions and conormals under the analytic boundary changes, using elliptic regularity on the pulled-back smooth annulus. Taking \(0<|\epsilon|\) sufficiently small proves simultaneous indefiniteness, strict nesting and the frequency-band assertion.

The distinction also holds between every pair in sufficiently small respective \(C^2\) neighborhoods of these two walls through any closed upper threshold \(k_+^2<\lambda_{2M+2}(C)\). Small wavenumbers are covered by a common positive lower bound on the shell ground energy by pullback to the reference domain. On the remaining compact frequency interval the two far fields have a strictly positive minimum \(L^2\) separation over the incident circle and wavenumbers. Continuity of the truncated exterior Dirichlet solution operators under the wall changes preserves this minimum up to a fixed factor. In particular the two neighborhoods can be chosen independently, so the assertion includes all sufficiently small relative translations and rotations. The band conclusion supplies no assertion of uniqueness against a third arbitrary obstacle and gives no criterion above the displayed band for this construction.
