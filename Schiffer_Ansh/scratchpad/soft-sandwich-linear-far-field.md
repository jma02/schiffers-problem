# Enclosing the one-wave responses of every solid between two known walls

Fix a real \(k>0\), a single incident plane, and two test solids \(K_0\subset K_1\) inside a free enclosing ball \(B\). All solids are sound-soft. The transfer bound below controls an *arbitrary* candidate \(K\) with \(K_0\subset K\subset K_1\) from forward solves on just the two known geometries. It does not assume regularity bounds for \(K\), or nesting with a center. When the test solids are inner and outer parallel offsets of a fixed smooth surface by distance \(\epsilon\), the difference of far-field columns, including finitely many receiver derivatives, is \(O(\epsilon)\) uniformly over all intermediate generators.

## 1. A certified interpolation inequality

Take \(H=H^1(B)\) with the equivalent inner product
\[
 (u,v)_H=\int_B(\nabla u\cdot\nabla\bar v+u\bar v)
             -\langle T_i\gamma u,\gamma v\rangle_{\partial B}.
\]
Here \(T_i\) is the *exterior* Dirichlet-to-Neumann map of \(-\Delta+1\), with derivative pointing out of \(B\). Its negative is nonnegative by exterior integration. With \(T_k^+\) the physical exterior outgoing map, let the operator \(A=I+C\) represent the usual real-frequency form
\[
 a_k(u,v)=\int_B(\nabla u\cdot\nabla\bar v-k^2u\bar v)
                      -\langle T_k^+\gamma u,\gamma v\rangle .
\]
The operator \(C\) on \(H\) is compact: the bulk difference factors through the compact \(H^1\to L^2\) embedding, and \(T_k^+-T_i\) has the same cancellation of principal symbols. On the round ball this last assertion also follows from its diagonal spherical harmonic multipliers, whose difference is \(o(1+\ell)\) at large round degree \(\ell\).

Let \(V_L\) be the closed subspace of \(H\) for functions vanishing on the filled obstacle \(L\) using zero extension, and \(P_L\) its orthogonal projection in this fixed inner product. Write \(P_0,P_1,P\) for \(K_0,K_1,K\), respectively. The spaces obey \(P_1\le P\le P_0\). The plane-incidence boundary load on \(\partial B\) is independent of \(L\). The corresponding total field \(u_L\in V_L\) satisfies \(a_k(u_L,v)=f_d(v)\) for all \(v\in V_L\). This formulation follows by the exact outgoing condition for the scattered part and makes no choice of interior extensions of its incoming plane field.

All the following quantities are computable from the two bounding geometries. Put
\[
  M_0=\|(I+P_0 C)^{-1}\|,\qquad
  \delta=\|(P_0-P_1)C\|,\qquad
  M=\frac{M_0}{1-M_0\delta}.
\]
The first inverse exists by exterior Dirichlet uniqueness and compact perturbation: a homogeneous null vector lies in \(V_{K_0}\). If \(M_0\delta<1\) then \(\|(I+PC)^{-1}\|\le M\), since \(P_0-P\) projects onto a subspace of the range of \(P_0-P_1\). This is a sufficient, geometry-dependent resolvent test at the *given* frequency.

For an observation linear functional \(\ell\) on \(H\), solve the one adjoint problem on \(V_{K_0}\): \(a_k(v,z_0)=\ell(v)\) for all \(v\in V_{K_0}\). The value \(F_K(\omega)-F_{K_0}(\omega)\) and its receiver directional derivatives are observations \(\ell(u_K-u_0)\): use the free exterior Green representation on \(\partial B\), substituting \(T_k^+\gamma w\) for the outgoing normal derivative of the scattered difference. These are bounded trace functionals with smooth receiver dependence. The known incoming load cancels in the difference. The deterministic estimate is
\[
 |\ell(u_K-u_0)|\le
       \|A\|(1+M\|A\|)\,
       \|(I-P_1)u_0\|_H\,\|(I-P_1)z_0\|_H.                 \tag{1}
\]
Indeed for every \(v\in V_{K_1}\subset V_K\) the equation for \(u_K-v\) has right side \(P A(u_0-v)\). Thus the primal error is bounded by \((1+M\|A\|)\|(I-P_1)u_0\|_H\). The error belongs to \(V_{K_0}\), and \(a_k(u_K-u_0,P_1z_0)=0\) by the common load. Pairing against \(z_0-P_1z_0\) gives (1). In particular a measured column outside the corresponding disk at even one receiver, or outside the disk for one chosen linear combination of receivers, is incompatible with *every* intermediate core. Both projections in (1) are positive coercive minimizations. The comparison allows any smooth nonsymmetric analytic inner and outer bounds, and the candidate can be more irregular or disconnected.

**Outcome.** Positive projections are used only at an imaginary reference frequency for constructing an equivalent norm. The physical inequality compares fixed real-frequency forward responses to one prescribed wave. The bulk spectral norm test may fail for widely separated bounds, and (1) then gives no exclusion.

## 2. A linear far-field rate without a reach prior

Let \(D\) be a fixed smooth soft reference and \(K_0=D_{-\epsilon}\), \(K_1=D_{+\epsilon}\) its filled inner and outer parallel offsets. Take \(\epsilon\) below its fixed tubular radius. As \(\epsilon\downarrow0\), both coercive projections \(P_0,P_1\) converge strongly to \(P_D\). For the increasing exterior spaces of the expanded solid, cut off smooth functions vanishing on a neighborhood of \(\bar D\), which are dense among the zero extensions for the smooth Dirichlet wall. For the decreasing exterior spaces of the eroded solid, their closed intersection consists exactly of functions vanishing in \(D\); the smooth trace gives the same space \(V_D\). Strong projection convergence and compactness of \(C\) imply \(\delta\to0\), \(M_0\to\|(I+P_DC)^{-1}\|\). Thus (1) becomes applicable for all small \(\epsilon\). For \(k\) in a compact positive band the convergence is uniform by joint operator-norm continuity and compactness of the family of compact remainders.

The smooth \(K_0\) direct and adjoint solutions have uniformly bounded gradients in a fixed surrounding collar on their exterior sides. The walls \(D_{-\epsilon}\) form a smooth family, the outgoing problem and its adjoint are invertible, and their loads are smooth on the remote test sphere. The uniform bounds hold for fixed finitely many receiver derivatives, uniformly over all receiver angles. Both fields vanish on \(\partial K_0\). Multiplying each by a cutoff which vanishes inside \(D_{+\epsilon}\), equals one outside \(D_{+2\epsilon}\), and has gradient \(O(\epsilon^{-1})\), changes its \(H\) norm by \(O(\sqrt\epsilon)\). In fact one changes the fields only on a collar of volume \(O(\epsilon)\) where their magnitude is \(O(\epsilon)\) and their gradients are bounded. The modified fields belong to \(V_{K_1}\). Each projection distance in (1) is consequently \(O(\sqrt\epsilon)\). Applying the bound to both \(K\) and \(D\) with the same inner reference proves
\[
  \|F_K(\cdot,d)-F_D(\cdot,d)\|_{C^m(S^{n-1})}\le C_{D,k,m}\epsilon
\]
for every fixed integer \(m\ge0\), with no dependence on the shape, topology, roughness or curvature of the intermediate admissible obstacle. The same proof allows any fixed finite family of incident derivatives in the mathematical comparison by differentiating the explicit boundary load. They are not additional measurements required for the bound on one column.

A practical application concerns a strictly buried potential generator with thin spherical bounds. For a centered ball the receiver derivative of its far field at \(-d\) is zero by rotational invariance (in \(n=2\) also use reflection in the incident diameter). A translation changes this derivative by an imaginary real multiple of its backscatter. Thus the quantity \(g\) in [the backscatter-slope test](soft-backscatter-slope-and-conformal-moments.md) is invariant under translation. If an arbitrary, even non-star-shaped core lies between concentric balls of radii \(s-\epsilon,s+\epsilon\), its \(g\) is at most \(C_{s,k}\epsilon\) after centering. The constants are uniform over \(s\) in compact positive intervals, or the sharper certified right side in (1) can be used at a proposed \(s\). This is an ordinary geometric sandwich condition. Hausdorff closeness alone of a perforated solid need not place the inner ball inside it.

**Outcome.** The primal-only estimate would give a square-root rate. An adjoint field for the *same* receiver measurement vanishes on the same smooth inner wall, giving a second square-root factor. An actual one-column backscatter slope therefore excludes a whole band of arbitrary thin-sandwich cores and does not need control of their radial derivatives.

## 3. A complex ellipse improves the magnitude bound

Use the convention that the Hilbert inner product is linear in its first variable. Write \(Z=P_0-P_1\), \(L=P_0-P\), \(x=Zu_0\), \(y=Zz_0\), \(c=(x,y)_H\), \(p=\|x\|_H\|y\|_H\). Let \(\Delta=\ell(u_K-u_0)\). Whenever a common resolvent bound \(M\) is available, in particular by §1, set \(\eta=\|ZC\|(1+M\|CZ\|)\). Then
\[
 \big|\Delta+(Lx,y)_H\big|
       \le \eta\,\|Lx\|_H\|Ly\|_H .                              \tag{2}
\]
To check this let \(e=Lu_0\), \(f=Lz_0\), and \(w=u_K-Pu_0\in V_K\). Galerkin orthogonality gives \(w=(I+PC)^{-1}PCe\), since \(e\perp V_K\). Thus \(\|w\|\le M\|CZ\|\|e\|\). Moreover \(\Delta=a_k(w-e,f)\), since the difference is orthogonal to \(Pz_0\) in the Helmholtz form. Ordinary Hilbert orthogonality \(w\perp f\) leaves \(\Delta=-(e,f)+(C(w-e),f)\). The last term is bounded by \(\|ZC\|(\|w\|+\|e\|)\|f\|\), establishing (2).

For any positive contraction \(0\le L\le Z\), the possible complex values of \((Lx,y)\) lie in the filled ellipse \(\mathcal E\) with foci \(0,c\), major diameter \(p\), and minor diameter \(\sqrt{p^2-|c|^2}\). Indeed in any complex direction \(e^{i\alpha}\) the associated real maximum over positive contractions is the sum of the positive eigenvalues of the Hermitian part of the rank-one operator \(e^{-i\alpha}x\otimes y^*\), in the usual column-vector notation. The two eigenvalues in its span are
\[
 \tfrac12\left[\Re(e^{-i\alpha}c)
      \pm\sqrt{p^2-\Im(e^{-i\alpha}c)^2}\right].
\]
They have opposite weak signs. Their upper value is the supporting function of precisely the stated ellipse. The distance from \(-\Delta\) to \(\mathcal E\) is therefore at most \(\eta p\); a simple sufficient exclusion is
\[
        |\Delta|+|\Delta+c|>(1+2\eta)p.                            \tag{3}
\]
The true outer endpoint \(K=K_1\) has \(L=Z\), so its observed \(\Delta_1\) is within \(\eta p\) of the second predicted focus \(-c\). For smooth offsets one has \(p=O(\epsilon)\), \(\eta=o(1)\), hence the measured-complex ellipse has error \(o(\epsilon)\). One can use any selected finite linear combination of observed angular values in (2)–(3), with its own single adjoint field. Thus a finite violation rejects every solid in the bracket, without knowing what its boundary looks like.

For the special reference-dependent observation \(\ell(v)=a_k(v,u_0)\) on \(V_{K_0}\), its adjoint is exactly \(z_0=u_0\). This observation can be read on the enclosing sphere for any candidate error, by integrating by parts against \(u_0\):
\[
 \ell(v)=\int_{\partial B}
            \left[\gamma v\,\overline{\partial_\nu u_0}
                  -(T_k^+\gamma v)\overline{\gamma u_0}\right],
 \qquad v\in V_{K_0}.
\]
The inner boundary contributes zero trace of \(v\). Formula (2) then puts \(\Delta\) in the disk of radius \(\eta\|Lx\|^2\) centered at \(-\|Lx\|^2\). If \(\eta<1\), any strict enlargement of \(K_0\) containing an added open region has \(\Re\Delta<0\), by unique continuation of \(u_0\). This signed conclusion is stronger than (1) for the selected observation. A bracket with a resonant shell need not satisfy this smallness test.

**Outcome.** The phase comes from a positive *projection of two known complex vectors* and survives taking the union over unknown walls. The endpoints of the geometric bracket need no Euclidean symmetry. Compactness of the physical remainder makes the ellipse accurate to an order smaller than its typical size for thin brackets. A [finite-dimensional calculation](soft_sandwich_projection_check.py) checks the projection identity, ellipse support and relative error independently of any PDE discretization.
