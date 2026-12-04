# A finite-certificate search for an unrestricted chamber gap

The endpoint theorem rules out a sequence of smooth connected chambers in the unit disk with two real modes at a common frequency tending to \(t=j_{1,2}\), if one phase has eight nodal domains and every phase has at least five. The method below gives a terminating search for a positive dyadic exclusion interval for these same chambers. It does not evaluate the dyadic interval numerically. In particular \(10^{-8}\) has only been surpassed in the separately computed complete-cut estimate. [Endpoint theorem](disk-dipole-endpoint.md) · [Computed complete-cut bound](quantitative-dipole-cuts.md)

## 1. Necessary constraints with a common torsion function

Use the fixed square \(S=(-1,1)^2\). All function variables lie in \(H^1_0(S)\) and are zero almost everywhere outside the unit disk \(B\). Restrict to \(0\le\lambda=k^2\le50\). Let \(w\) be the zero-extended chamber solution of \(-\Delta w=1\) with Dirichlet data. Domain comparison gives \(0\le w\le1/4\) and energy at most \(\pi/4\). In distributions \(-\Delta w\le1\) on \(B\). These conditions also make sense on arbitrary function variables.

Take an orthonormal family \(u_1,\ldots,u_9\), the first seven lower chamber eigenmodes and an orthonormal basis of the distinguished physical plane. Denote their eigenvalues by \(\lambda_j\le\lambda\), with \(\lambda_8=\lambda_9=\lambda\). The existence of seven strict lower modes for real chambers follows from the eight nodal domains, as in the endpoint proof. We only impose weak ordering in the relaxation.

Write \(h\) for the nonnegative normalized absolute value of the restriction of a phase to a single nodal domain, extended by zero. Each \(u_j,h\) has gradient norm at most \(\sqrt{50}\) and \(|u_j|,h\le200w\). Indeed for a Dirichlet \(L^2\)-unit eigenfunction at \(s\le50\), heat-kernel domination by the free kernel gives
\[
\|u\|_\infty\le e^{s\tau}(8\pi\tau)^{-1/2}
\le\sqrt{50e/(4\pi)}<4,\qquad \tau=1/(2s).
\]
The positive Dirichlet resolvent bounds \(|u|\le s\|u\|_\infty w\) by comparison. A normalized nodal piece solves the same eigenvalue equation on its individual nodal domain, whose torsion is bounded by the parent torsion.

For a real smooth \(\phi\) define
\[
L(w,v,\phi)=\int v\phi+\int(w\nabla v-v\nabla w)\cdot\nabla\phi,\qquad
D(w,\phi)=\int w\phi^2+\int w^2|\nabla\phi|^2.
\]
On an actual chamber, with the usual energy inner product \(Q\), testing the torsion identity against \(v\phi\) and \(w\phi^2\) gives
\[
L(w,v,\phi)=Q(v,w\phi),\qquad D(w,\phi)=Q(w\phi,w\phi).
\]
Require for every polynomial \(\phi\) with rational coefficients
\[
L(w,u_j,\phi)=\lambda_j\int u_jw\phi,\qquad
2L(w,h,\phi)-D(w,\phi)\le\lambda.
\]
The second inequality is necessary since \(Q(h,h)=\lambda\). It avoids proving a nodal-domain boundary inequality for a varying chamber.

Impose eight nonnegative unit \(h\)'s with pairwise disjoint nonzero sets in one family. Additionally, for each rationally parametrized point \((c,s)\) of a fixed dense subset of the unit circle, impose another family of five such pieces and five numbers \(d_i\in[-1,1]\), satisfying
\[
 h_i(cu_8+su_9-d_i h_i)=0\quad\text{a.e.}
\]
Each actual chamber supplies all these witnesses by restricting the corresponding normalized phase; \(d_i\) is the signed norm of its restriction to the chosen nodal domain. The eight-domain family only needs the disjointness and energy conditions. No coefficient matching between its members is required.

## 2. Why there is no feasible assignment at the endpoint

Each nonnegative \(w\in H^1_0(B)\) satisfying \(-\Delta w\le1\) is the torsion of a nonnegative capacitary measure \(\nu\) on \(B\), which may take infinite values. Let \(Q_\nu\) denote the relaxed Dirichlet form. Each variable bounded in absolute value by \(200w\) belongs to its form domain, since \(w\) belongs to it and the Sobolev domination holds quasi-everywhere. See the torsion-cone characterization in [Bucur, Buttazzo and Stefanelli, §3](https://ems.press/content/serial-article-files/36490?nt=1#page=10).

The energy identities for \(L,D\) still hold for \(Q_\nu\). The set of tests \(w\phi\) with polynomial \(\phi\) is form dense. Here is a proof. Resolvents \(z=R_\nu g\) with bounded right side span a dense subspace of the form domain by spectral calculus and \(L^2\) density; \(|z|\le\|g\|_\infty w\) by comparison. The functions \(wz/(w+\eta)\) tend to \(z\) in form norm by dominated convergence as \(\eta\downarrow0\). For the gradient of the error, the terms are \(\eta\nabla z/(w+\eta)\) and \(\eta z\nabla w/(w+\eta)^2\), bounded by \(|\nabla z|\) and \(\|g\|_\infty|\nabla w|\). Sobolev gradients vanish almost everywhere on a constant level set. For fixed \(\eta\), the bounded \(H^1\) ratio \(z/(w+\eta)\), extended by zero, can be mollified by smooth uniformly bounded functions converging in \(H^1\) and, on a subsequence, quasi-everywhere. Multiplication by bounded \(w\) gives convergence of the resulting tests in form norm by dominated convergence for the terms with \(\nabla w\) and \(w^2\,d\nu\). A smooth function on the closed square can be approximated in \(C^1\) by rational polynomials.

It follows that the \(u_j\) are nine orthonormal relaxed eigenfunctions with eigenvalues at most \(\lambda\). Each piece satisfies \(Q_\nu(h,h)\le\lambda\) by the variational formula \(\sup_z[2Q_\nu(h,z)-Q_\nu(z,z)]=Q_\nu(h,h)\). Its family's disjointness holds quasi-everywhere by taking the Sobolev minimum of the nonnegative functions. Their energy cross terms vanish, including the measure terms, so each family gives a full nonpositive trial space at \(\lambda\). Compactness of the five-piece variables and their coefficients extends witnesses from the dense phase set to every unit phase. The needed continuity in the strong \(L^2\) topology is proved below.

At \(\lambda=t^2\), the nine eigenfunctions force a surviving disk dipole and connected links between its four nodal cells by the cut comparison. Every nonzero eigenfunction of \(Q_\nu\) at this level is nonzero almost everywhere on \(B\). The span \(V\) of the eight pieces has intersection of dimension at most one with the threshold eigenspace: two independent members would give a nonzero eigenfunction vanishing on one piece's support, which has positive area. Orthogonality to strictly lower modes would force their remaining complement in \(V\) into that eigenspace. Thus there are at least seven strictly lower modes, and the physical plane intersects the two-dimensional disk dipole space as in the endpoint proof. For the resulting unit physical dipole \(f\), the five-piece conditions force \(d_i\ne0\) and \(d_i h_i\) to equal either \(f\) or zero almost everywhere. On each connected dipole nodal cell the quotient \(d_i h_i/f\in H^1_{\rm loc}\) only takes the values 0 and 1, hence is constant. Five disjoint nonzero pieces cannot fit in the four cells. [Full spectral argument](disk-dipole-endpoint.md)

## 3. Finite tests and a computable rejection rule

The function variables range over explicit compact balls in \(L^2(S)\) with gradient norm at most 8. Their \(L^2\)-nets are effective. For the sine basis of the square, discard modes with eigenvalue above \(K\); the \(L^2\)-norm of the tail is at most \(8/\sqrt K\). Quantizing the remaining finitely many coefficients gives finite rational grids. One can keep the grid centers inside the energy ball by rounding each coefficient toward zero. The eigenvalues of the square are \(\pi^2(m^2+n^2)/4\), so all operations on the finite-dimensional grids admit rational enclosures. Scalar variables range in compact bounded intervals.

Every condition above is a countable effectively closed condition on this product, in the strong \(L^2\) topology with the energy bounds. The support, pointwise bounds and algebraic product equalities are tested with \(L^2\) or \(L^1\) norms, with explicit moduli from Cauchy–Schwarz. To test \(-\Delta w\le1\), enumerate squares of smooth compactly supported functions in \(B\), with a computable dense list generated by rational smooth bumps; test \(\int w(-\Delta\psi)\le\int\psi\). Nonnegative smooth compact tests can be approximated in \(C^2\) by such squares: replace \(\psi\) by \(\psi+\eta\) before taking its square root, and multiply the root by a cutoff equal to one on the support. Smooth compact tests and their derivatives can be approximated by a fixed rational mollifier construction.

For the derivative term in \(L\), put \(b=\nabla\phi\) and
\(A(p,q)=\int(p\nabla q-q\nabla p)\cdot b\).
Integration by parts gives
\[
 A(p,q)=\int p(2\nabla q\cdot b+q\,{\rm div}\,b)
       =-\int q(2\nabla p\cdot b+p\,{\rm div}\,b).
\]
Thus replacing either argument by an \(L^2\) approximation costs at most its \(L^2\) error times \(2G\|b\|_\infty+M\|{\rm div}\,b\|_\infty\), provided the other argument has gradient bound \(G\) and \(L^2\) bound \(M\). This supplies computable enclosure margins from the Fourier nets. All integrals of finite grid functions, their positive parts, and compact smooth tests can also be approximated by rational quadrature with explicit derivative or Lipschitz bounds. The boundary of the disk in the support test has an explicit area bound for boxes it intersects.

A search can interleave the following finite computations over \(j,n,p\). Take \([t,t+2^{-j}]\), the first \(n\) constraints, and \(2^{-p}\)-nets of the finitely many variables occurring in them. Reject a net box when an interval calculation strictly violates one of those constraints there. Output \(2^{-j}\) if every box was rejected. Arbitrary real accuracy in evaluating the computable \(t\) is included in the refinement. Since the effective compact product has no assignment at \(t\), some finite prefix already has no solution at \(t\). On its finite compact product its maximal constraint violation has strictly positive minimum. The same finite prefix remains infeasible on a sufficiently short interval, and sufficiently fine nets certify this. Therefore this dovetailed search terminates.

**What worked.** Testing against the common torsion eliminates the unknown chamber geometry from the feasibility conditions. Normalizing each individual nodal piece, rather than its parent phase alone, yields a class closed enough to reject every assignment at the endpoint while preserving every actual chamber.

**What failed in practice.** The Cartesian Fourier grids grow exponentially in the number of coefficients and witnesses. These estimates give a terminating procedure but supply neither an evaluated unrestricted interval nor a run time that would make a naive enumeration practical. The explicit \(8\times10^{-7}\) calculation exploits the extra structure of fully disconnected cuts.
