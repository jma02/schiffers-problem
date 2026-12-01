# One measured column and two local source tests for a strictly nested pair

Let \(K\Subset O\) be bounded connected sound-soft open solids with connected exteriors and \(C^2\) walls in \(\mathbb R^n\), \(n\ge2\). Assume the shell \(C=O\setminus\overline K\) is connected. Write \(E\) for its real Dirichlet eigenspace at \(k^2\), \(T\) for the real Dirichlet eigenspace of the filled solid \(O\) at the same frequency, and \(m=\dim E,t=\dim T\). The outward normals refer separately to the two solids. For \(\phi\in E\), write \(q_o\phi,q_i\phi\) for its corresponding conormals. For a density on a wall or patch \(A\), use the angular transform

\[
 R_A(q)(e)=\int_A e^{-ik e\cdot x}q(x)\,dS_x,\qquad e\in S^{n-1}.
\]

Take the outgoing fundamental solution of \(L=-\Delta-k^2\), and denote a single layer by \(S_A\). Its far pattern equals the angular transform times a common nonzero constant \(\gamma_{n,k}\). Green's identity applied to the zero extension of a shell mode gives

\[
   S_{\partial O}(q_o\phi)-S_{\partial K}(q_i\phi)=\mathbf1_C\phi,
   \qquad G\phi:=R_{\partial O}(q_o\phi)=R_{\partial K}(q_i\phi).
\]

This equality of *full* wall patterns holds for every shell mode, before any incident field is chosen. Choose one closed proper coordinate patch on each separated wall, leaving an open window on each. The complement of the two patches is connected. Indeed the interiors of \(K\), the shell and the exterior of \(O\) are connected and the windows join them. By Rellich uniqueness and the source jump, two densities supported on these separate patches can never have a common nonzero radiation pattern. This includes the native conormals of a hypothetical matching pair. For the crossing-lobe test the two arcs instead close the boundary of a chamber. [Crossing-lobe criterion](78-switch-current.md)

## The obstruction left by the filled outer solid

Let \(p=e^{ikd\cdot x}\), and let \(F_O\) be the actual far field of \(O\) for this plane. Define \(f_O=-F_O/\gamma_{n,k}\), so \(f_O=R_{\partial O}(q_O)\) for the exterior conormal \(q_O\) of its native total. Put \(s=\dim_{\mathbb R}\ker G\), and complexify the spaces and maps when testing \(f_O\). A real angular density has transform satisfying \(g(-e)=\overline{g(e)}\), so the complexified kernel is the complexification of the real kernel.

**If \(t=0\), the original two columns match exactly when \(f_O\in G(E_{\mathbb C})\). At arbitrary \(t\), membership and at most \(t-s\) additional point tests give an equivalence.** The points \(x_1,\ldots,x_{t-s}\in\partial K\) depend only on the geometry and \(k\). Once membership holds, choose *any* \(\phi\in E_{\mathbb C}\) with \(G\phi=f_O\). The additional conditions are

\[
                   S_{\partial O}(q_o\phi)(x_j)=p(x_j)
                   \quad (1\le j\le t-s).                       \tag{1}
\]

Only the outer measured column, the prescribed plane and the Dirichlet eigenspaces of bounded domains enter this test. The values on the left of (1) are computed from the shell mode, so physical measurements inside either solid are unnecessary. Angular span membership can be checked on any open receiver aperture by analyticity. For example, project the measured column onto a computed basis of \(G(E_{\mathbb C})\) in aperture \(L^2\) and check the residual.

To prove this, the zero-filled outer native total is \(p-S_{\partial O}(q_O)\). Thus \(S_{\partial O}(q_O)=p\) throughout \(O\). If \(G\phi=f_O\), the layer \(S_{\partial O}(q_o\phi-q_O)\) has zero exterior by Rellich, and its interior restriction

\[
                 h=S_{\partial O}(q_o\phi)-p\in T_{\mathbb C}
\]

has outward derivative \(q_o\phi-q_O\). If \(h|_{\partial K}=0\), then \(\phi-h|_C\) has zero traces on both walls and outer conormal \(q_O\). Gluing it to the native exterior total of \(O\) solves the exterior problem for \(K\) with the prescribed incidence. Conversely, at a match the native total of \(K\) restricted to \(C\) supplies \(\phi_0\) with exactly the conormal \(q_O\) and \(h_0=0\).

In fact restriction to \(C\) identifies

\[
          \{H\in T:H|_{\partial K}=0\}\ \simeq\ \ker G .       \tag{2}
\]

In the forward direction use the outer Green identity for \(H\). Conversely, for \(\psi\in\ker G\), its full outer layer vanishes in the exterior and gives an interior Dirichlet eigenfunction with derivative \(q_o\psi\). Cauchy uniqueness on an outer patch identifies it with \(\psi\) throughout \(C\), so it vanishes on \(\partial K\). It is real by the same Cauchy argument. This also shows that changing the chosen \(\phi\) preserves \(h|_{\partial K}\). By (2) the real space \(T|_{\partial K}\) has dimension \(t-s\). Point evaluations separating this finite-dimensional continuous function space can be selected one at a time, and the same points separate its complexification. This proves (1). The count is the dimension of the *entire possible trace space*, without a claim of optimal sampling for a specific incidence. The argument also works with any specified entire incident field. It refines the interior-layer criterion when an outer physical column is available. [Interior-layer criterion without measured data](../finite-list-interior-layer-test.md)

The measured column may instead come from the smaller candidate. Let \(T_i\) be the real Dirichlet eigenspace of \(K\), \(t_i=\dim T_i\), and let

\[
     M_i=\{H|_K:H\in T,\ H|_{\partial K}=0\}\subset T_i.
\]

By (2) and uniqueness from the open solid \(K\), \(\dim M_i=s\). If \(f_K=-F_K/\gamma_{n,k}\) is the inner native column, membership \(f_K\in G(E_{\mathbb C})\) is sufficient by itself when \(t_i=0\). In general take any preimage \(\phi\), and compute

\[
              h_i=S_{\partial K}(q_i\phi)-p\quad\hbox{in } K.
\]

The two columns match exactly when \(h_i\in(M_i)_{\mathbb C}\). There are \(t_i-s\) scalar residuals, for instance the \(L^2(K)\) pairings with a basis of the orthogonal complement of \(M_i\) in \(T_i\). Indeed the same layer subtraction now gives \(h_i\in (T_i)_{\mathbb C}\) and \(\partial_{\nu_K}h_i=q_i\phi-q_K\). Changing \(\phi\) by a silent mode adds to \(h_i\) the corresponding member of \((M_i)_{\mathbb C}\), by the full shell Green identity. If the residue vanishes, such a correction makes \(h_i=0\). The corrected shell mode then has the same zero trace and inner conormal as the inner native total. They agree throughout \(C\), so that total vanishes on the whole outer wall and is its native total outside. At a match its restriction to \(C\) itself gives \(h_i=0\). This proves the inner-column version including both directions. When both geometries and their native direct problems are available, the smaller of the two quotient dimensions can be used by choosing the corresponding reference column.

The resonant residual can occur with a genuinely nonzero measured column. Take \(n=3\) and concentric balls with dimensionless outer radius \(b=3\pi\). For the spherical Bessel functions \(j_1,y_1\), let \(a\in(\pi,2\pi)\) be a zero of \(j_1(x)y_1(b)-j_1(b)y_1(x)\). The signs at \(x=\pi,2\pi\) are opposite, since at \(x=M\pi,b=N\pi\) this determinant equals \((-1)^{M+N}(x-b)/(x^2b^2)\). For a real spherical harmonic \(Y_1\) of degree one, the entire incidence \(p_0=j_1(kr)Y_1(\omega)\) yields the same nonzero scattered field for both balls of radii \(a/k,b/k\). Its radial coefficient is \(-j_1(b)/h_1^{(1)}(b)\ne0\), and the determinant gives the second Dirichlet zero. Now add \(j_0(kr)=\sin(kr)/(kr)\) to \(p_0\). The outer scattered column is identical since \(j_0(b)=0\). The inner column changes because \(j_0(a)\ne0\). Thus the same nonzero \(f_O\in G(E_{\mathbb C})\) occurs at an exact match and at a mismatch for this fixed pair. Both illuminations have smooth Herglotz densities. Their difference is the solid eigenfunction detected by (1). The example establishes the need for an illumination-dependent correction for smooth Herglotz inputs. Whether a pure incident atom can give a spurious span match at resonance remains open here.

## An exact real-phase test on arbitrarily small patches

Let \(A\subset\partial O,B\subset\partial K\) be two closed proper smooth coordinate patches with nonempty relative interiors and open windows as above. Let \(U_O,U_K\) be the *native* totals for the prescribed plane. Set \(u_l(a)=a_1\Re U_l+a_2\Im U_l\) for \(a\in\mathbb R^2\), and denote its native conormal by \(q_l(a)\). On \(E\oplus\mathbb R^2\oplus\mathbb R^2\) form the real-linear map

\[
 \mathcal L(\phi,a,b)= R_A\big(q_o\phi-q_O(a)\big)
                       -R_B\big(q_i\phi-q_K(b)\big).             \tag{3}
\]

**Its kernel has dimension zero for distinct physical columns and exactly two for equal columns.** In the latter case the kernel consists precisely of \((u_K(a)|_C,a,a)\). In particular, for *any fixed nonzero real phase* \(a\), the equation \(\mathcal L(\phi,a,a)=0\) is solvable exactly at an original complex plane-wave match. The two patch sizes may be chosen independently and arbitrarily small. All traces are computed on the native wall of the relevant problem. This gives a finite real Gram test of dimension \(m+4\), with the angular integrals evaluated on any open aperture. For the whole unit circle the real Gram entries are \(2\pi\iint J_0(k|x-y|)\,d\mu_i(x)d\mu_j(y)\) for the signed real measures in (3).

Indeed, vanishing of (3) implies that each of its two densities vanishes on the interior of its patch, by the connected-complement argument. On \(B\), \(\phi\) and \(u_K(b)\) have the same zero trace and the same derivative from the shell side. Cauchy uniqueness propagates equality throughout connected \(C\). In particular \(u_K(b)\) vanishes on the outer wall and extends regularly through it. On \(A\) it has precisely the Cauchy data of \(u_O(a)\), now from the exterior side. Hence these two native real fields coincide throughout the outer exterior. Along \(rd\) the difference of their incident parts tends to zero. Those parts are \(a_1\cos(kr)+a_2\sin(kr)\) and the analogous expression for \(b\), forcing \(a=b\). If this coefficient is zero, \(\phi=0\). Otherwise the outgoing scattered-field difference has constant complex phase by the real identity. Its imaginary radial flux is zero, so its far-field norm is zero and the two complex scattered fields coincide. At a true match each \(u_K(a)|_C\) supplies the indicated solution. This proves the full dichotomy without an interior nonresonance assumption.

For an illumination-independent control, the concentric annuli with exactly a two-dimensional active eigenspace in [the two-wall construction](39-two-walls.md) have equal nonzero full inner and outer mode patterns for the two matching angular-harmonic illuminations. The same annuli distinguish *every* traveling plane because the compatible incidence space has only those two smooth densities. The proper patch channels alone are disjoint for either illumination. In (3) the prescribed native coefficients carry the distinction. Neither (1) nor (3) yields a geometry-independent strict gap for the measured plane, or excludes a matching strictly nested pair in general.

## Rank of every partition using only shell conormals

In the plane assume the two walls are Jordan curves and the inner wall is \(C^\infty\). Partition the entire outer and inner walls into \(a\) and \(b\) nonempty consecutive arcs, respectively, allowing the whole wall as a single part. On each part choose an independent real shell mode and form the map

\[
  (\phi_1,\ldots,\phi_a,\psi_1,\ldots,\psi_b)
  \longmapsto
  \sum_{j=1}^a R_{A_j}(q_o\phi_j)
              -\sum_{l=1}^b R_{B_l}(q_i\psi_l).
\]

Its kernel consists exactly of the choices with every \(\phi_j=\phi\), every \(\psi_l=\psi\), and \(\phi-\psi\in\ker G\). Hence its rank is \(m(a+b-1)-s\), independently of the locations of the partition points. If \(k^2\) is absent from the Dirichlet spectrum of \(K\), the same conclusion holds for \(C^2\) walls, with \(s=0\). The only retained global information in these ranks is the dimension of the shell modes and the dimension of the silent subspace.

Indeed a null family gives a single layer \(z\) vanishing outside the outer wall. On each open outer arc its trace is zero and its derivative from the shell is \(q_o\phi_j\). Boundary Cauchy uniqueness gives \(z=\phi_j\) throughout the shell for each \(j\), determining a common \(\phi\). On the inner solid \(h=z|_K\) is now a Dirichlet eigenfunction, possibly zero. Its conormal from within \(K\) is \(q_i\phi-q_i\psi_l\) on \(B_l\), by the layer jump. If \(K\) is nonresonant, \(h=0\), so every \(\psi_l=\phi\) by Cauchy uniqueness. Otherwise the smoothness of the inner boundary makes \(q_i\phi-\partial_{\nu_K}h\) and every \(q_i\psi_l\) smooth on that boundary. At a common endpoint the conormal of \(\psi_l-\psi_{l+1}\) consequently vanishes to infinite order. A nonzero real planar Dirichlet mode has a conormal of finite vanishing order at every boundary point, by the one-sided Dirichlet harmonic expansion. Thus the two neighboring modes coincide. Continuing around the wall gives a common \(\psi\), and the remaining equation is \(G(\phi-\psi)=0\). Conversely every such choice is in the kernel. The dimension formula follows by rank-nullity. [One-sided boundary vanishing order](../../Schiffer_Ansh/scratchpad/boundary-winding.md)

For a connected real-analytic inner wall the partition argument also holds in higher dimensions for partitions into finitely many patches with nonempty relative interiors, covering up to a set of surface measure zero. The conormal of \(h\) and each \(q_i\psi_l,q_i\phi\) are analytic on that wall by analytic boundary regularity. The identity on each patch interior therefore holds on the entire inner wall. The same argument applies in any dimension at a nonresonant \(K\) with \(C^2\) boundary. Only the shell and connected solid assumptions, and outer patches with nonempty relative interiors, enter the outer-wall step.
