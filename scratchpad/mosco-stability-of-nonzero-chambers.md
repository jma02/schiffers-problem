# Bounded nonzero chambers cannot split under Dirichlet Mosco convergence

Let \(T_j,S\) be admissible bounded \(C^2\) sound-soft solids in \(\mathbb R^n\), \(n\ge2\), with connected exteriors, all supported in one fixed ball. Let the zero-extended Dirichlet spaces of \(T_j\) converge to that of \(S\) in the sense of Mosco on a larger truncation ball. For traveling waves with \((k_j,d_j)\to(k,d)\), \(k>0\), write \(U_j,U\) for the physical totals, extended by zero in their respective solids. Let \(b_j,b\) count the bounded connected components of the respective exterior sets on which the complex total is nonzero. Then
\[
                            \limsup_j b_j\le b .
\]
More precisely, after subselection, every chosen bounded chamber of the approximating fields converges in its \(L^2\) field to the restriction of \(U\) to a nonempty union of bounded reference chambers. Distinct approximating chambers give disjoint reference chamber unions. Thus connectedness of the exterior nonzero set, and consequent containment of every admissible equal-data rival, persist in a Mosco neighborhood, uniformly on compact families of illuminations for which the reference nonzero set is connected. The theorem allows both the true geometric topology and its number of components to vary. It does not require individual exterior paths to remain in the fluid of the approximants.

## Joint local injectivity around every regular obstacle

Fix a support ball \(B_0\), a regular admissible reference solid \(\bar S\subset B_0\), and \(K_{\max}<\infty\). There is a **single Mosco neighborhood** of \(S\), among admissible solids in \(B_0\), on which the far-field map is injective for each prescribed \(0<k\le K_{\max}\) and each real traveling-plane direction. Both objects in the comparison belong to this neighborhood. The reference field can have any number of bounded nonzero chambers. The proof gives the stronger geometric statement that the first Dirichlet eigenvalues of both joint discrepancy regions tend to infinity as both solids converge to \(S\) in Mosco space. Stefanov and Uhlmann established local one-wave injectivity using common inner and outer obstacles whose volume difference is small. Their discrepancy eigenfunction argument also applies here. The Mosco neighborhood permits the two solids to have disjoint material and individually vanishing volumes. [Stefanov and Uhlmann, Theorem 1 and Proposition 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)

Let \(A_j,B_j\) be two sequences converging separately to \(S\) in the stated sense. Here and below the truncation for the Dirichlet spaces is a larger ball \(\mathcal B\) containing \(\overline{B_0}\) with positive clearance. Denote by \(G_j\) the unbounded component of the complement of \(\bar A_j\cup\bar B_j\) in the whole space, and put \(M_j=\mathbb R^n\setminus G_j\). It contains both solids and all bounded components of their joint fluid, and is contained in \(\overline{B_0}\). First we show
\[
                           |M_j\setminus\bar S|\longrightarrow0 .          \tag{1}
\]
At any \(p\in \overline{B_0}\setminus\bar S\), join \(p\) in \(E_S=\mathbb R^n\setminus\bar S\) to an open ball \(D_*\) in the free annulus \(\mathcal B\setminus\overline{B_0}\). The path may terminate on its first arrival in the free annulus, and all of it may be chosen compactly inside \(E_S\cap\mathcal B\). More explicitly, follow an exterior path toward infinity up to its first hit of an intermediate enclosing sphere strictly inside \(\mathcal B\), around which a small ball is free. Cover the path by a finite chain of open balls with closures in \(E_S\cap\mathcal B\), consecutive overlaps of positive volume, first ball containing \(p\) and last ball contained in the free annulus. Such a chain can be constructed along a sufficiently fine subdivision of the path since its compact image has positive clearance. Denote the union by \(L\) and the last ball by \(D_*\). For \(u\in H^1(L)\) vanishing on \(D_*\), one has \(\|u\|_{L^2(L)}\le C_L\|\nabla u\|_{L^2(L)}\). The ordinary Poincaré inequalities on the balls control deviations from their means; each positive-volume overlap then controls the difference of successive means. This avoids any boundary regularity requirement on the union of the balls.

Choose a smooth \(0\le v\le1\) supported away from \(\bar S\) and \(\partial\mathcal B\), equal to one on a neighborhood of \(\bar L\). Separate Mosco recovery and approximation in each Dirichlet space give real functions \(f_j,g_j\to v\) strongly in \(H^1(\mathcal B)\), each vanishing on a neighborhood of its respective closed obstacle. They may be clipped into \([0,1]\) since the positive-part and truncation maps are continuous in \(H^1\). Their minimum \(q_j\) also tends strongly to \(v\) and vanishes on a neighborhood of the **union**. Set \(h_j=q_j{\bf1}_{M_j}\). Its extension across \(\partial M_j\) is in \(H^1(\mathcal B)\), with \(\nabla h_j={\bf1}_{M_j}\nabla q_j\) a.e. Indeed \(\partial M_j\subset\bar A_j\cup\bar B_j\), on a neighborhood of which \(q_j\) already vanishes, and away from the frontier the indicator is locally constant. Also \(h_j=0\) on \(D_*\). Since \(\nabla v=0\) on \(L\), the chain inequality gives \(\|h_j\|_{L^2(L)}\to0\). The relation \(q_j\to1\) in \(L^2(L)\) then implies \(|M_j\cap L|\to0\). Cover each compact subset of \(\overline{B_0}\setminus\bar S\) by finitely many first balls of such chains and use an increasing compact exhaustion. This proves (1), regardless of the number or regularity of bounded joint pockets.

For either first solid, with the roles interchanged as needed, let
\[
            O_j=(\mathbb R^n\setminus\bar A_j)\setminus\overline{G_j}.
\]
If normalized \(e_j\in H^1_0(O_j)\) of norm one in \(L^2\) had bounded Dirichlet energies along a subsequence, their zero extensions supported in \(M_j\) would converge weakly in \(H^1(\mathcal B)\) and strongly in \(L^2\) to a function \(e\) still of \(L^2\) norm one. They are in the Dirichlet spaces for \(A_j\), since smooth compact approximants inside \(O_j\) miss \(\bar A_j\). The weak Mosco condition gives \(e=0\) in \(S\). On \(\mathcal B\setminus\bar S\), (1), strong convergence and absolute continuity of \(\int|e|^2\) give \(e=0\) as well. The regular wall \(\partial S\) has volume zero. This contradiction proves \(\lambda_1^D(O_j)\to+\infty\) for each choice of the first solid, counting an empty open set as having infinite first eigenvalue.

If two distinct solids have the same far field, Rellich and unique continuation identify their fields on \(G_j\). At least one choice of \(O_j\) is nonempty, because one regular open solid contains a point exterior to the other. On any connected component \(C_j\) of that region, the field of the first solid solves Helmholtz and is nonzero by continuation in its connected exterior. Its trace vanishes on the entire frontier. At a boundary point of the first obstacle this is the physical Dirichlet condition. At every other frontier point inside its fluid one is on \(\partial G_j\) and on the second obstacle's wall, so equality on \(G_j\) and the second Dirichlet condition apply. A nonzero real quadrature belongs to \(H^1_0(C_j)\) by signed truncation as below. Consequently \(\lambda_1^D(O_j)\le k_j^2\le K_{\max}^2\), contradicting the spectral divergence. This uses the incident wave only to ensure a nonzero total field. It gives the same local distinction for any common illumination with the usual Rellich conclusion and nontrivial exterior totals. For the neighborhood formulation, on the separable Hilbert space \(H^1(\mathcal B)\), Mosco convergence of closed subspaces is equivalent to strong convergence of their orthogonal projections. This topology is metrizable by evaluating projections on a countable dense subset, so the sequential result yields one neighborhood for all the stated waves.

For an explicit pair with disjoint material, in every grid cube of side \(\ell\) compactly inside \(S\), place two separated interior balls of volume \(\ell\) times the cube volume, one for each of the two solids under comparison. Omit the boundary cubes. Each array stays inside \(S\) and its volume tends to zero. For a test vanishing on its array, the mean-value Poincaré inequality on each occupied cube gives \(\int_Q|v|^2\le C_n\ell^2\ell^{-1}\int_Q|\nabla v|^2\), by Cauchy–Schwarz using the zero-set fraction. This forces any bounded-energy weak limit to vanish on the whole interior of \(S\), by exhaustion on compact subsets. Recovery follows from containment inside \(S\). Thus the local injection theorem applies to the pair at every prescribed \(0<k\le K_{\max}\) once the mesh is sufficiently fine. The same argument works if the particles are shaped independently in each cell with the stated lower volume fractions. [Cell inequality](../Schiffer_Ansh/scratchpad/porous-soft-finite-path-eigenvalue.md)

## The limiting chamber fields

For a truncation \(B\) with a common free collar, the zero-extended physical totals lie in the closed \(H^1(B)\) spaces \(V_j\) of functions zero on the corresponding solids. With \(V\) the space for \(S\), Mosco convergence means that weak \(H^1\) limits from \(V_j\) belong to \(V\), and each element of \(V\) is a strong limit of elements of \(V_j\). Changing to a larger common truncation preserves these conditions by a fixed cutoff in the free collar.

The exact outgoing sphere problem and these two conditions give \(U_j\rightharpoonup U\) in \(H^1(B)\) and \(U_j\to U\) in \(L^2(B)\). Indeed a diverging solution norm would give a normalized homogeneous limit in \(V\), by the weak lower condition and the strong approximation of each variational test. The sphere operator is continuous at \(k\), and outgoing uniqueness makes that limit zero. Strong \(L^2\) compactness and the real energy identity force its approximating gradients to zero. For the outer flux in that identity one may use interior smooth convergence on a smaller free sphere and outgoing Green representation from there. The same argument without normalization identifies the physical limit; uniform estimates on the free sphere and that representation give a fixed large ball outside which \(|U_j|>1/2\) for large \(j\). We now use a truncation well beyond that ball. [Fixed-ball outgoing compactness](../Schiffer_Ansh/scratchpad/porous-soft-weak-topology-audit.md)

For a bounded nonzero chamber \(O_j\), set
\[
    a_j=\|U_j\|_{L^2(O_j)}>0,\qquad e_j=a_j^{-1}U_j{\bf1}_{O_j}.
\]
The true field is continuous and zero on the whole frontier, either by its wall condition or by maximality of the open nonzero component in the fluid. The restrictions of each real quadrature to \(O_j\) belong to \(H^1_0(O_j)\), by truncating their positive and negative parts above arbitrarily small levels, with the resulting supports compact in \(O_j\). The weak eigenfunction identity gives
\[
     \|e_j\|_2=1,\qquad \|\nabla e_j\|_2^2=k_j^2,\qquad e_j\in V_j .
\]
The fixed far bound confines all supports to the interior of the same truncation. Faber–Krahn also bounds the number of bounded chambers uniformly, by their individual positive minimum volume and disjointness.

After subselection \(a_j\to a\ge0\), since the unnormalized fields are bounded in \(L^2(B)\), and \(e_j\rightharpoonup e\) in \(H^1\), strongly in \(L^2\), with \(\|e\|_2=1\). The weak Mosco condition gives \(e=0\) in \(S\). The exact identity
\[
                          e_j(a_j e_j-U_j)=0
\]
holds a.e., and strong \(L^2\) convergence passes it to the limit in \(L^1\). If \(a=0\) then \(eU=0\). The exterior reference field is nonzero almost everywhere by real analyticity and its traveling incident asymptotics. This would give \(e=0\) everywhere. Hence \(a>0\). On each connected component of the open reference nonzero set the quotient \(a e/U\) belongs to \(H^1_{\rm loc}\) and takes only values zero and one. It is constant there, by the Sobolev chain rule for a smooth function agreeing with the identity on those two values and with derivative zero at both. On the unbounded chamber it vanishes by the common compact support. Thus \(ae\) is exactly \(U\) on a nonempty union of bounded reference chambers and is zero a.e. elsewhere. One can also recover strong \(H^1\) convergence of \(e_j\): on the finitely many selected chambers the reference eigenfunction identities and disjointness give \(\|\nabla e\|_2^2=k^2\|e\|_2^2=k^2\).

Now choose a subsequence realizing \(\limsup b_j=m\). Label the \(m\) approximating bounded chambers in any order on this subsequence and apply the preceding compactness simultaneously. Their normalized limits remain orthogonal in \(L^2\). Their limiting fields are restrictions of the same \(U\), with positive normalizations, so their selected unions of reference chambers are disjoint. This proves \(m\le b\). In particular for \(b=0\) all the true exterior nonzero points are reachable from infinity for large \(j\). The first hit of a rival wall by such a path would contradict its Dirichlet trace and equality on the unbounded common exterior, giving containment. Compactness of a band and angle family gives the uniform assertion by taking subsequences.

## Arbitrary inward volume loss and moving exterior additions

Write \(C\) for the ordinary \(H^1\) capacity on a fixed enclosing ball and \(N_\eta\) for an open metric neighborhood. A sufficient condition for the convergence just used is
\[
 |S\setminus T_j|\longrightarrow0,\qquad
 C(\overline T_j\setminus N_\eta(\bar S))\longrightarrow0
                              \quad\text{for every fixed }\eta>0 .
\]
For the weak lower condition, bounded weakly convergent tests converge strongly in \(L^2\) and vanish in \(T_j\), so their limit vanishes in \(S\) by absolute continuity of its squared integral. For the recovery condition first take a smooth reference test \(v\) with support a positive distance from \(\bar S\). Choose \(\eta\) smaller than this distance. Cut \(v\) off near \(\overline T_j\setminus N_\eta(\bar S)\) by capacitary functions of \(H^1\) norm tending to zero. Since \(v\) and its first derivatives are bounded, the products converge to \(v\) in \(H^1\) and vanish near \(\overline T_j\). Smooth reference tests of this kind are dense because \(\partial S\) is \(C^2\). Diagonalization gives the full recovery condition.

Consequently for a fixed support ball and a compact illumination family as above there exists \(\delta>0\) such that both
\[
 |S\setminus T|<\delta,\qquad
 C(\overline T\setminus N_\delta(\bar S))<\delta
\]
imply connected exterior nonzero set and containment of every rival. The exterior additions can range throughout the support ball, can change location with \(T\), and can meet preselected reference paths. Their capacity inside the \(\delta\)-collar is unrestricted. Once containment holds, an isolated local marker, an orientability test or the interior component eigenvalue bound can give full uniqueness. [Single-point and topology tests](one-isolated-finite-regularity-mark.md) · [Interior component spectral test](../Schiffer_Ansh/scratchpad/porous-soft-finite-path-eigenvalue.md)

More generally, under any of the stated Mosco convergences, if the largest volume of a connected component of \(T_j\) tends to zero, *every* \(T_j\) for all sufficiently large \(j\) is identified on the band. Each component then falls below the common Faber–Krahn volume. A contained unequal rival leaves a nonempty fluid part in a component, carrying a nonzero Dirichlet eigenfunction from its total field, which contradicts that volume bound. This includes Mosco convergence effected by dense particles even when the total material volume does not converge to \(|S|\). Earlier explicit dense-particle constructions used additional geometric or cell estimates to preserve access. [Explicit porous constructions](../Schiffer_Ansh/scratchpad/soft-dense-unique-microstructures.md) · [Planar path-based Mosco proof](../Schiffer_Ansh/scratchpad/adaptive-planar-access-network.md)

## A finite inequality for joint injectivity from one positive solve per solid

Use an enclosing cube \(\mathcal B\) with \(\overline{B_0}\Subset\mathcal B\). Fix \(K>0\). For each individual solid \(C\) define \(\tau_C\) by
\[
 b(\tau_C,v)=\int_{\mathcal B}v,\qquad
 b(u,v)=\int_{\mathcal B}(\nabla u\cdot\nabla v+uv),\qquad v\in V_C ,
 \quad \tau_C\in V_C .
\]
Real tests suffice. This solves \((1-\Delta)\tau_C=1\) with zero Dirichlet data on \(C\), zero extension in \(C\), and homogeneous Neumann data on the cube walls. The maximum principle gives \(0\le\tau_C\le1\); \(\tau_S\) is strictly positive on every compact subset of \(E_S\) inside the cube.

Select finitely many overlapping balls with closures in \(E_S\cap\mathcal B\). Their union \(L\) is connected, one ball lies beyond \(\overline{B_0}\), and the uncovered volume is \(\eta=|B_0\setminus(\bar S\cup L)|\). The chain construction above makes \(\eta\) arbitrarily small. Let \(C_L\) be any upper bound for the anchored Poincaré constant of \(L\), with the ball beyond the support as anchor. Fix \(0<m<\min_{\bar L}\tau_S\) and evaluate
\[
 \alpha_C^2=\int_S\tau_C,\qquad
 q_C=\min(1,\tau_C/m),\qquad
 \beta_C^2=\int_L \bigl(|1-q_C|^2+|\nabla q_C|^2\bigr).
\]
For the first \(N\) orthonormal real Neumann modes on the cube, in nondecreasing eigenvalue order starting with \(\lambda_1=0\), put \(D_N=(2^n N/|\mathcal B|)^{1/2}\). Both discrepancy regions of \(A,B\) have first Dirichlet eigenvalue greater than \(K^2\) whenever
\[
 \boxed{\quad
 \frac{K^2}{\lambda_{N+1}}+
 D_N\!\left[
   \sqrt{1+K^2}\max(\alpha_A,\alpha_B)
   +\sqrt{\eta+(1+C_L^2)(\beta_A^2+\beta_B^2)}
 \right]<1 .\quad}                                                        \tag{2}
\]
Consequently two distinct solids passing (2) are distinguished by each single traveling wave at \(0<k\le K\). All geometry in (2) apart from the two separately computed pairs \((\alpha_C,\beta_C)\) belongs to the reference construction. Neither the union of the two unknown walls nor its inaccessible fluid components enter the tests.

For the proof, take any real discrepancy trial \(e\in H^1_0(O)\) extended by zero, with \(\|e\|_2=1,\ \|\nabla e\|_2\le K\), choosing either solid \(C\) for the fluid side. Then \(|e|\in V_C\). Write \(z_C\in V_C\) for the auxiliary screened solution with source \({\bf1}_S\). Positivity and source comparison give \(0\le z_C\le\tau_C\); the weak proof tests the negative parts of \(z_C\) and \(\tau_C-z_C\). Hence
\[
   \int_S |e|=b(z_C,|e|)
        \le \sqrt{\int_S z_C}\,\|e\|_{H^1}
        \le\alpha_C\sqrt{1+K^2}.
\]
The auxiliary \(z_C\) serves only in this proof. Put \(q=\min(q_A,q_B)\) and let \(M\) be the bounded filled union used earlier. Since \(q=0\) on both walls and is continuous there, \(h=q{\bf1}_M\) belongs to \(H^1\) with gradient \({\bf1}_M\nabla q\). To see this, first truncate \(q\) to \((q-\epsilon)_+\), which vanishes near the compact frontier of \(M\), and then let \(\epsilon\) decrease to zero in \(H^1\). The energy and squared deviation of the minimum on \(L\) are at most the sum of those for \(q_A,q_B\). Since \(h\) vanishes on the anchor,
\[
 |M\cap L|^{1/2}
    \le \|1-q\|_{L^2(L)}+C_L\|\nabla q\|_{L^2(L)}
    \le\sqrt{1+C_L^2}\,(\beta_A^2+\beta_B^2)^{1/2}.
\]
It follows that \(|M\setminus\bar S|\le\eta+(1+C_L^2)(\beta_A^2+\beta_B^2)\).

Let \(e_N\) be the \(L^2\) projection of \(e\) onto the first \(N\) cube modes. The explicit cosine basis gives \(\|e_N\|_\infty\le D_N\|e\|_2=D_N\), and the Neumann form identity gives \(\|e-e_N\|_2^2\le K^2/\lambda_{N+1}\). Since \(e\) vanishes off \(M\),
\[
 1=\|e-e_N\|_2^2+\int_{\mathcal B}e e_N
 \le \frac{K^2}{\lambda_{N+1}}+
             D_N\left(\int_S |e|+|M\setminus\bar S|^{1/2}\right).
\]
This contradicts (2). If a nonempty discrepancy region had \(\lambda_1\le K^2\), compact Dirichlet embedding in the fixed cube would give such a normalized minimizer, including for nonsmooth regions.

All constants can be obtained from the chosen cube and balls. For example take any spanning tree of positive-volume overlaps rooted at the anchor. For its ball \(L_i\) of radius \(r_i\) set \(c_i=2^{(n+1)/2}r_i\). Along the tree path from the root to \(i\) put
\[
  d_i=\sum_{uv\ \mathrm{on\ path}}\frac{c_u+c_v}{|L_u\cap L_v|^{1/2}},
       \qquad C_L^2=\sum_i(c_i^2+|L_i|d_i^2).
\]
The mean-value Poincaré inequality on \(L_i\) holds with constant \(c_i\): write the variance as a double integral of squared differences, integrate the gradient on line segments, and on each half of the segment integrate first in the endpoint with change-of-variable Jacobian at most \(2^n\). Positive overlaps bound the difference of adjacent ball means; the means on the root vanish. Summing the local variance and squared-mean bounds gives the displayed \(C_L\). The cube eigenvalues are the sums of the squared one-dimensional Neumann frequencies. Choose \(N\) first with \(K^2/\lambda_{N+1}<1\), then choose the free ball cover so \(D_N\sqrt\eta\) is smaller than the remaining margin. Both \(\alpha_S,\beta_S\) vanish. Also \(\tau_C\) is the \(b\)-orthogonal projection of the constant one onto \(V_C\), so \(\tau_C\to\tau_S\) strongly in \(H^1\) under Mosco convergence. Continuity of scalar truncation in \(H^1\) gives \(\beta_C\to0\); \(\alpha_C\to0\) by \(L^2\) convergence. Thus (2) defines a concrete sufficient neighborhood of any prescribed regular reference.

## One smooth scalar integral defines a neighborhood of injectivity

With the preceding finite reference construction fixed, there is an explicit smooth real weight \(w\) on the cube and a number \(\rho>0\) such that
\[
             \int_{\mathcal B} w\,(\tau_C-\tau_S)<\rho^2/2                  \tag{3}
\]
defines an open family containing \(S\). Any two distinct obstacles in this family give different far fields for each single traveling wave with \(0<k\le K\). After \(w\) and the reference threshold have been determined, evaluation for a candidate needs only the integral of its one positive screened solution against the fixed weight. The scalar specifies the neighborhood in which the wave measurement distinguishes obstacles.

Write \(\|v\|_H=b(v,v)^{1/2}\) and \(\delta_C=\|\tau_C-\tau_S\|_H\). The projection relation \(b(1,\tau_J)=\|\tau_J\|_H^2\) gives the exact identity
\[
       \delta_C^2=b(1-2\tau_S,\tau_C-\tau_S).
\]
To relate it to (2), let \(\mu_J\) be the measure representing \(b(1-\tau_J,\cdot)\). It is Lebesgue measure on \(J\) plus surface measure on \(\partial J\) with density \(-\partial_{\nu_{E_J}}\tau_J\ge0\), where \(\nu_{E_J}\) points out of the fluid into the solid. Integration by parts on the fluid, the outer Neumann condition, and positivity of the solution up to its zero inner trace give this formula. The \(C^2\) wall gives the usual continuous first derivative locally up to its fluid side. For the continuous \(H^1\) torsion tests the same formula follows by the Sobolev trace theorem. Expanding the two pairings gives
\[
    \delta_C^2=\int\tau_C\,d\mu_S+\int\tau_S\,d\mu_C
                    \ \ge\ \int_S\tau_C=\alpha_C^2.
\]
Choose \(m\) with \(2m\le\min_{\bar L}\tau_S\), and put \(M=\|\nabla\tau_S\|_{L^\infty(L)}\). On \(L\cap\{\tau_C<m\}\) the difference has magnitude at least \(m\), so the measure of this set is at most \(\delta_C^2/m^2\). There, \(\nabla q_C=m^{-1}\nabla\tau_C\); off it \(q_C=1\) with zero gradient a.e. Thus
\[
   \|1-q_C\|_{L^2(L)}\le\delta_C/m,\qquad
   \|\nabla q_C\|_{L^2(L)}
        \le \delta_C(1+M/m)/m,\qquad
   \beta_C\le c\,\delta_C,\quad c=\frac{\sqrt{1+(1+M/m)^2}}{m}.
\]
Using \(\sqrt{\eta+s}\le\sqrt\eta+\sqrt s\) in (2), define
\[
    \rho=
    \frac{1-K^2/\lambda_{N+1}-D_N\sqrt\eta}
    {D_N\bigl(\sqrt{1+K^2}+c\sqrt{2(1+C_L^2)}\bigr)}>0 .
\]
The two strict inequalities \(\delta_A,\delta_B<\rho\) are sufficient for (2).

Finally put \(h=1-2\tau_S\), and project onto the first \(J\) real Neumann cosine modes in \(L^2\) to get \(h_J\). This is also the \(b\)-orthogonal spectral projection. Since \(\|h\|_H^2=|\mathcal B|\), the finite stopping condition
\[
        |\mathcal B|-\sum_{\ell=1}^J(1+\lambda_\ell)
             \left|\int_{\mathcal B}h\phi_\ell\right|^2 <\rho^2/4
\]
holds for large enough \(J\), and ensures \(\|h-h_J\|_H<\rho/2\). Take \(w=(1-\Delta)h_J\). Its Neumann condition gives \(b(h_J,v)=\int_{\mathcal B}wv\) for every \(v\in H^1(\mathcal B)\). The exact identity yields
\[
        \delta_C^2\le \int_{\mathcal B} w(\tau_C-\tau_S)
                              +(\rho/2)\delta_C .
\]
Under (3) this forces \(\delta_C<\rho\). Since \(C\mapsto\tau_C\) is strongly continuous for Mosco convergence, the strict scalar halfspace (3) is open in the stated shape topology.
