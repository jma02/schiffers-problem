# One shrinking passage splits the spectrum of a fixed planar pocket

Let \(O\) be a fixed bounded connected smooth planar pocket, and fix the point \(p\in\partial O\) where the passage opens. A shell formed by adding an arbitrary region of vanishing area to \(O\) through a regular mouth at \(p\) has simple Dirichlet spectrum in every fixed bounded frequency band, once the mouth is sufficiently small. Consequently a strictly buried sound-soft rival of this type cannot reproduce a single traveling plane's far field. The outer gap and mouth width may shrink at completely unrelated rates. The argument also covers nonconvex smooth hosts and pocket eigenvalues of any fixed multiplicity.

## Geometry and branch estimates

Take bounded open sets \(O\subset\Omega_h\) in a fixed box, with \(h\downarrow0\), and assume

1. \(|\Omega_h\setminus O|\to0\).
2. In arclength \(s\) centered at \(p\), the old wall belongs to the complement of \(\Omega_h\) except in \(|s|<Ah\).
3. \(B_{b h}(p)\subset\Omega_h\), for fixed \(A,b>0\).

The assumptions concern one opening as seen from the fixed pocket. They permit very irregular geometry in the attached region away from the mouth. For an eigenvalue \(\lambda=\lambda_m(O)=\cdots=\lambda_{m+M-1}(O)\) of exact multiplicity \(M\), there are distinct nonnegative integers \(a_1<\cdots<a_M\) and constants \(0<c<C\) such that, simultaneously for \(1\le i\le M\),
\[
 c h^{2a_i+2}\ \le\ \lambda-\lambda_{m+i-1}(\Omega_h)
                  \ \le\ C h^{2a_i+2}.
 \tag{1}
\]
The integers are the successive orders of vanishing of the pocket eigenspace's normal derivatives at \(p\). In the common doublet with a nonzero conormal value, the lower branch shifts by order \(h^2\) and the upper branch by at most order \(h^4\). There is no exceptional fixed center in this smooth planar theorem.

For comparison, Abatangelo and Ognibene give sharp asymptotic coefficients for a locally flat mouth with an attached scaled cylindrical tube of fixed height, and also study shrinking Neumann windows. Here a crossing ball and a short interval on a curved wall suffice. No leading coefficient for an arbitrary attached shape is asserted. [Abatangelo and Ognibene, geometry and Theorem 1.6](https://arxiv.org/html/2301.11729v2)

### Finite conormal orders and spectral compactness

Write \(q_u=\partial_\nu u|_{\partial O}\) for a real Dirichlet eigenfunction. Its conormal cannot be flat at \(p\). If it were, the zero Dirichlet trace and recursion in the smooth Helmholtz equation in boundary normal coordinates would force all derivatives of \(u\) to vanish at \(p\). In these coordinates the divergence-form leading matrix is diagonal. Reflect it and the potential evenly, and reflect \(u\) oddly across the zero wall. The weak equation holds across the interface by odd reflection, with uniformly elliptic Lipschitz leading coefficients and bounded potential. Strong unique continuation rules out infinite-order vanishing. This also follows directly from boundary quantitative unique continuation. [Banerjee and Garofalo](https://arxiv.org/abs/1605.02363)

On the real eigenspace filter by the vanishing of the first \(a\) arclength Taylor coefficients of \(q_u\). Each additional coefficient is a scalar, so each strict drop loses exactly one dimension. The intersection is zero by the preceding argument, and finite dimensionality makes the filtration eventually zero. Take an orthonormal basis \(\phi_1,\ldots,\phi_M\) adapted to this flag in \(L^2(O)\). Thus \(q_{\phi_j}(s)=d_j s^{a_j}+O(|s|^{a_j+1})\), \(d_j\ne0\). An alternative justification uses the nonzero leading homogeneous harmonic polynomial at each wall point, whose nodal line is tangent to the wall. Its normal derivative has leading degree one lower. [Hoffmann-Ostenhof, Michor and Nadirashvili, Proposition 2.5](https://www.mat.univie.ac.at/~michor/eigenval.pdf#page=4)

Dirichlet eigenvalues on \(\Omega_h\) converge to those of \(O\), with multiplicity. For completeness, extend energy-bounded functions by zero to the box, obtaining weak \(H^1\) and strong \(L^2\) subsequences. The \(L^4\) bound makes their squared mass on \(\Omega_h\setminus O\) at most \(C|\Omega_h\setminus O|^{1/2}\). Their limits are supported in \(\overline O\) and belong to \(H_0^1(O)\) since \(O\) is smooth. Conversely all of \(H_0^1(O)\) extends into every shell. Applying the min–max principle to limits of orthonormal eigenvectors and to these fixed test spaces gives the claimed convergence. In particular a fixed small interval around \(\lambda\) eventually contains exactly the \(M\) eigenvalues in (1).

### The upper bound on each downward shift

On \(H_0^1(\Omega_h)\) write \(Q(u,v)=\int(\nabla u\cdot\nabla v-\lambda uv)\) and use the full \(H^1\) norm for its dual. For \(v\) in this space its trace \(g\) on the old wall is supported in \(|s|<Ah\), first for compactly supported smooth tests and then by continuity. The \(H^{1/2}(\partial O)\) seminorm bounds \(c h^{-1}\|g\|_2^2\). Indeed pair each point of the interval with an adjacent zero interval of length \(h\) in the squared-difference integral, where distances are bounded by \(C h\). The trace theorem gives \(\|g\|_2\le C\sqrt h\|v\|_{H^1(\Omega_h)}\).

For any unit \(\phi\in\mathrm{span}(\phi_i,\ldots,\phi_M)\), extended by zero, integration by parts gives
\[
 Q(\phi,\phi)=0,\qquad |Q(\phi,v)|=\left|\int_{|s|<Ah}q_\phi\,g\,ds\right|
       \le C h^{a_i+1}\|v\|_{H^1(\Omega_h)} .
\]
In a shell eigenbasis with eigenvalues \(\mu\) and coefficients \(c_\mu\) for \(\phi\) (including multiplicities), the squared dual residual is \(\sum_\mu(\mu-\lambda)^2|c_\mu|^2/(1+\mu)\). Off the fixed interval around \(\lambda\) this bounds a positive constant times \(\sum(1+|\mu-\lambda|)|c_\mu|^2\). If \(P_h\) is the projection onto the interval then \(\|P_h\phi\|_2^2\ge1-C h^{2a_i+2}\) and \(Q(P_h\phi,P_h\phi)\ge-C h^{2a_i+2}\). The latter uses the exact equality \(Q(\phi,\phi)=0\). The projected subspace has dimension \(M-i+1\). Its Rayleigh lower bound within the cluster, by max–min, proves the right side of (1).

### The lower bound on each downward shift

Fix \(i\) and \(u=\sum_{j\le i}\beta_j\phi_j\). Choose \(i\) smooth real bumps \(\psi_{\ell,h}\) supported in the crossing ball, with traces \(\chi(s/h)(s/h)^{a_\ell}\), where the same nonzero nonnegative smooth cutoff \(\chi\) is supported in a sufficiently short interval strictly inside \((0,b/2)\). Such bumps follow by a second smooth cutoff in normal distance divided by \(h\). They have uniformly bounded gradient norms and \(L^2\) norms \(O(h)\). Define \(B_{\ell j}=Q(\phi_j,\psi_{\ell,h})=\int q_{\phi_j}\psi_{\ell,h}\,ds\). After dividing column \(j\) by \(h^{a_j+1}\), the matrix tends to \((d_j\int \chi(t)t^{a_\ell+a_j}\,dt)_{\ell j}\). This is an invertible polynomial Gram matrix times a nonsingular diagonal matrix. In particular
\[
 |B\beta|^2\ \ge\ c\sum_{j\le i} h^{2a_j+2}|\beta_j|^2.
\]
For fixed sufficiently small \(\tau>0\) put \(w=u-\tau\sum_\ell (B\beta)_\ell\psi_{\ell,h}\). Expansion of \(Q(w,w)\) gives a negative term \(-2\tau|B\beta|^2\) and a quadratic correction bounded above by \(C\tau^2|B\beta|^2\). It follows that \(Q(w,w)\le-\tau|B\beta|^2\).

Include the entire lower pocket spectral subspace by adding its arbitrary zero-extended element \(z\) to \(w\). Its form satisfies \(Q(z,z)\le-\gamma\|z\|_2^2\) with a fixed gap \(\gamma>0\), and \(Q(z,u)=0\). Integration by parts for each lower eigenmode gives \(|Q(z,\psi_{\ell,h})|\le C h\|z\|_2\) from its bounded conormal, the short mouth, and the bump \(L^2\) estimate. Completing the square absorbs this cross term and gives
\[
 Q(z+w,z+w)\le-\tfrac{\gamma}{2}\|z\|_2^2
              -c h^{2a_i+2}|\beta|^2 .
\]
If there are no lower modes, omit \(z\). The trial map is injective by this negative bound and \(\|z+w\|_2\le C(\|z\|_2+|\beta|)\). Min–max on these \(m+i-1\) dimensions proves the left side of (1). Consecutive orders in (1) differ, so the whole cluster becomes simple. There are only finitely many limiting clusters relevant to a prescribed bounded band. Spectral convergence up to the first cluster above the band excludes other indices.

## Single-wave consequence on a fixed smooth host

Let \(D\) be a fixed smooth Jordan host, \(K_h\Subset D\) a strictly buried smooth rival with connected exterior, and \(\Omega_h=D\setminus K_h\) satisfy the three pocket hypotheses. Equality of the full far fields for one traveling plane implies by Rellich that the rival's total field agrees with the native total outside \(\overline D\). Its restriction to \(\Omega_h\) has zero trace on both walls, hence its real and imaginary parts are real Dirichlet eigenfunctions at \(k^2\). They are independent: a nonzero real projection vanishing on the shell would vanish throughout the connected exterior of \(K_h\) by unique continuation, contradicting the oscillatory incident projection plus a decaying radiating correction along the incidence ray. Thus equality requires a multiple shell eigenvalue. The above simplicity excludes it for every incident direction and every frequency in a prescribed compact positive band once \(h\) is sufficiently small.

For example, fix any smooth \(D\), a collar depth \(t\) below its tubular radius, the inner offset pocket \(O=D_t\), and a mouth center on its wall. In boundary normal coordinates place material in \(e_h\le r\le t\) except for a single passage of width comparable to \(h\). Keep \(O\) intact and round corners within \(o(\min(h,e_h))\) by removing material. The pocket's old wall lies in material except in an \(O(h)\) arc, a crossing ball of radius \(b h\) is free, and the added fluid has area \(O(e_h+h)\). Every choice \(e_h\to0\), including \(h=e_h\) or \(h=\exp(-1/e_h^2)\), satisfies the theorem. The previous propagation estimate required a relation between the two scales. [Pressure and passage estimate](marked-pocket-pressure-and-passage.md)

## A retuned single pocket can keep an exact doublet

Suppose a smooth Jordan host \(D\) contains a closed disk of radius \(j_{1,1}/k\) with positive clearance. There are one-passage shells in \(D\) with just this disk as their positive-area limiting pocket and an exact double Dirichlet eigenvalue at the prescribed \(k^2\). The pocket wall can converge smoothly back to the disk outside the opening. Here each pocket is allowed a small deformation supported away from the mouth. This follows from the three-parameter construction for a tuned core, applied directly to the disk's first dipole pair. [Tunable shell cluster and outer pressures, §2](single-passage-doublet-countermodel.md)

Indeed the disk conormals are proportional to \(\cos\theta,\sin\theta\) in an orthonormal dipole basis. The three Hadamard shape derivatives of the cluster matrix can span all real symmetric two-by-two matrices using normal speeds supported on any fixed arc away from the mouth. The functions \(\cos^2\theta,\sin\theta\cos\theta,\sin^2\theta\) are linearly independent on that arc, so integrating them against three suitable smooth speeds gives an invertible matrix. Choose small shape parameters \(t\in\mathbb R^3\) for these deformations. The two-level compressed Laplacian in a continuous orthonormal frame, minus \(k^2 I\), has a nonsingular derivative at \(t=0\), hence nonzero local degree there.

Attach the core to a vanishing-area collar of \(\partial D\) by one shrinking smooth passage along a simple arc, fixing these attachments during the deformations. Its fluid shell has a single strictly buried Jordan material complement as in the cited construction. The compressed matrices converge uniformly on a small closed parameter ball to the unconnected-core matrices. In detail, pull the deformations back by diffeomorphisms which are the identity near the mouth and the attachment. For any sequence \(t_h\to t\), compactness of zero extensions and the smooth-pocket approximants give convergence of the two eigenvalues and their joint spectral projection to those on the deformed disk. Normalize the projections of two fixed reference dipoles by their Gram matrix to obtain continuous orthonormal frames on the ball. The compressed matrix entries also converge: express them as the sum over the two eigenvalues times their matrix coefficients in any subsequentially convergent eigenbasis. Their value is independent of the basis in a repeated level. Sequential compactness on the parameter ball gives uniform convergence. Degree therefore supplies parameters \(t_h\to0\) with both eigenvalues exactly \(k^2\). The disk's isolated dipole cluster guarantees exactly two. This example passes the shell multiplicity test; reproducing the full measured pressure on the host is a separate condition.

**What worked.** Distinct orders of a scalar conormal at a point separate the different real mode combinations before their returning phases can form the double eigenvalue required by an exact match. The proof permits arbitrary shaping and bending of a small-area attachment beyond the mouth.

**Where the argument stops.** Changing the interior pocket itself can shift a repeated level on the same scales as the opening. The trial fields and exact Rayleigh identities above require the fixed pocket. A filled attachment with another positive-area limiting chamber can introduce other resonant levels. Two independent physical phases can persist inside a single-aperture scattering chamber by matching the value and tangential derivative of the native pressure. The Dirichlet eigenvalue condition on the closed outer host wall is essential here. [Single-aperture resonant jet experiment](../scratchpad/soft-single-aperture-resonant-jets.md)
