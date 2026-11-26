# Two and three nodal domains at the exceptional third eigenvalue

Let \(B\) be the bounded connected interior of an isolated \(C^2\) sound-soft solid with connected exterior in dimension \(n\ge2\). Suppose
\[
       \lambda_2(B)<\mu=\lambda_3(B)<\lambda_4(B).
\]
At \((\sqrt\mu,d)\) suppose one real quadrature of the unit incident plane wave's total field extends through the filled solid. Rotate the physical phases so this quadrature is the first. Denote its actual interior value by \(\phi\), with its physical amplitude. It is an entire real Helmholtz field and a third Dirichlet eigenfunction in \(B\). Write \(C_i\) for the nodal domains of \(\phi\) in \(B\). Their number \(m\) is two or three by orthogonality to the ground state and Courant's theorem. Call a cell *visible* if it meets the wall along an open patch where \(\partial_\nu\phi\ne0\), with the inward side belonging to the cell. At least one cell is visible by boundary Cauchy uniqueness.

Consider matches with nonempty smooth strictly buried solids \(K_j\Subset B\) at \((k_j,d_j)\to(\sqrt\mu,d)\). Let \(A_j,B_j\) be the two physical shell phases with the same fixed rotation, zero-extended to the filled domain. Then the following alternatives hold.

* **Three cells.** Every subsequential limit of unit shell modes at \(k_j^2\) is a cellwise multiple of \(\phi\), with the same multiplier on every visible cell. The convergence after extraction is strong in \(H^1_0(B)\). The norm \(\|B_j\|_2\) tends to infinity, and every normalized limit of this phase is supported on the union of the cells that are not visible. At most two cells can be visible. If there are two, they have opposite signs. Consequently, whenever the two same-sign nodal cells both meet regular outer-wall patches, a neighborhood of the exceptional frequency and direction excludes every strictly buried rival. Together with the strict bound below the crossing, this gives a band extending strictly above \(\lambda_3(B)\) at that direction.
* **Two cells.** Both physical phases have bounded \(H^1_0(B)\) norms and the shell ground eigenvalue stays a positive distance below \(\mu\). In physical normalization \(A_j\to\phi\) strongly in \(H^1_0(B)\). Every subsequence has a further subsequence on which \(B_j\rightharpoonup b\) in that space, strongly in \(L^2(B)\). The function \(b\) solves Helmholtz on both cells and realizes the measured second germ on every regular wall patch. Its trace on the interior regular nodal interface takes **both signs** on sets of positive surface measure. Its local energy defect, specified below, is nonnegative. These are necessary conditions for a limiting screen at the exceptional direction; the two-cell case does not establish uniqueness in general.

## Common spectral and local facts

Write \(t_j=k_j^2\), \(D_j=B\setminus K_j\), and retain only large indices. At any match,
\[
 \lambda_1(D_j)<\lambda_2(D_j)=\lambda_3(D_j)=t_j,
 \qquad \lambda_4(D_j)\ge\lambda_4(B)>\mu .
\]
The two physical phases are a basis of this double eigenspace, denoted \(E_j\). The filled third mode has a sequence of strong \(H^1_0(B)\) approximants in \(H^1_0(D_j)\), and the capacities of \(K_j\) tend to zero on compact subsets of every \(C_i\). Indeed the three-dimensional shell trial space contains a unit vector orthogonal to the two lower filled modes, with quotient at most \(t_j\). The gap above \(\mu\) and its simplicity give strong convergence up to sign to the normalized \(\phi\). Multiplying its difference from the limit by a cutoff where \(|\phi|\) is bounded below gives the capacity bound. [Spectral saturation and local capacity](material-volume-forces-a-gap-at-the-last-pair.md)

In particular every compactly supported smooth test in a cell admits strongly convergent shell tests by capacity cutoff. Thus the weak \(H^1\), strong \(L^2\) limit of a sequence of unit shell eigenfunctions at energies tending to \(\lambda\) solves \(-\Delta u=\lambda u\) throughout every cell. Each nodal piece \(f_i=\phi\mathbf1_{C_i}\) belongs to \(H^1_0(C_i)\) by level truncation. Approximate it there by compactly supported smooth functions and then recover each by the cutoffs. A diagonal choice gives simultaneous strong shell recovery for the space
\[
              F=\operatorname{span}\{f_1,\ldots,f_m\}.
\]
Every element of \(F\) has energy \(\mu\) times its squared norm. In particular \(\phi|_{C_i}\) has one strict sign and spans the first Dirichlet eigenspace of its cell.

Choose a nonnegative unit ground state \(g_j\) of \(D_j\) and any real orthonormal basis of \(E_j\). After extraction the three functions converge strongly in \(L^2\) and weakly in \(H^1_0(B)\), preserving orthonormality. Denote the limits by \(g\) and a basis of \(E_*\), respectively, and take \(\lambda_1(D_j)\to\gamma\le\mu\). The nonnegative unit function \(g\) has nonzero inner product with at least one \(f_i\), since the cells exhaust \(B\) up to a null set and each \(f_i\) has one strict sign on its cell.

For any \(f\in F\cap g^\perp\), take strong shell approximants \(s_j\to f\) and subtract \(\langle s_j,g_j\rangle g_j\). This changes them by \(o(1)\) in \(H^1\). Their shifted energy at \(t_j\) tends to zero. The spectral expansion on \(D_j\) and the uniform gap at the fourth eigenvalue show that their projections outside \(E_j\) tend strongly to zero in \(H^1\). Thus
\[
                         F\cap g^\perp\ \subset\ E_* .                    \tag{1}
\]
Here and below shell eigenspaces, gradients and projections are zero-extended when compared on \(B\).

At a regular wall point of \(\phi\) the wall is an analytic graph by the implicit function theorem. The measured fields extend on a fixed short two-sided patch throughout a neighborhood of the parameters. Since the first phase has nonzero conormal at the center, an inward strip is free for every matching solid, and both physical phases converge on interior balls there to their measured germs. Noncollinearity of the two limiting germs holds on every such ball by continuation in the exterior and the incident traveling wave. Consequently any physical phase whose coefficient vector stays bounded and whose shell norm diverges, after division by its shell norm, has zero limit on every visible cell. Indeed the normalized germ tends to zero in each strip and the limit solves Helmholtz in its connected cell. [Uniform wall strips and independent germs](inner-collar-mode-test-for-a-hidden-filling.md)

## Three nodal domains

For \(m=3\), the left side of (1) has dimension two and hence equals \(E_*\). Each basis vector of \(E_*\) has strong shell recoveries by vectors in \(E_j\) by the proof of (1). Equivalently, any unit shell mode converging in \(L^2\) to \(u\in E_*\) converges strongly in \(H^1\), since \(\|\nabla u\|_2^2=\mu\) and its energies tend to \(\mu\).

Write a unit shell mode as \(a_j A_j+b_j B_j\). The two physical phases converge to independent functions on a fixed ball in one regular wall strip. Its \(L^2\) Gram matrix therefore gives a uniform bound on \((a_j,b_j)\). Take a limit \((a,b)\). On that ball the limit mode is a multiple of \(\phi\). Independence of the two measured germs forces \(b=0\) and gives \(a\) as the multiplier. These same coefficients give \(a\phi\) on a wall ball in every visible cell. The entire two-plane \(E_*\) consequently has equal cell multipliers on every visible cell. Three visible cells would leave at most one dimension. For two visible cells \(C_1,C_2\) the equal-multiplier plane is exactly \(E_*\) by dimension. It contains \(f_3\) and \(f_1+f_2\), both orthogonal to \(g\). Thus \(g\) vanishes on \(C_3\) and \(\langle g,f_1\rangle=-\langle g,f_2\rangle\ne0\), since otherwise \(g\) would vanish on the remaining two cells. The visible cells must have opposite signs.

If \(B_j\) had a bounded subsequence, its limit would belong to \(E_*\) and be a multiple of \(\phi\) on a visible cell. Its measured second germ there is independent of \(\phi\). Thus \(\|B_j\|_2\to\infty\). Every normalized limit has norm one and vanishes on every visible cell by the wall-strip argument. The same proof applies to a fixed combination of phases whose coefficient on the second quadrature is nonzero.

## Two nodal domains

First \(\gamma<\mu\). Otherwise the first three shell energies tend to \(\mu\). Put \(L=\operatorname{span}\{g\}+E_*\). If \(u\in L\), take the corresponding fixed-coefficient combinations \(u_j\) of the orthonormal shell triple. Their energy minus \(\mu\) times their squared norm tends to zero. The functions \(|u_j|\) have exactly the same energy and mass. Since \(\lambda_1(D_j)\to\mu\) and \(\lambda_4(D_j)\) stays above \(\mu\) by a fixed gap, spectral expansion gives \(L^2\)-distance tending to zero from \(|u_j|\) to the first three shell modes' span. Hence \(|u|\in L\). Every member of \(L\) solves Helmholtz at \(\mu\) on each cell. On a given cell the restriction of \(L\) has dimension at most one: any member vanishing at a fixed point has a nonnegative absolute value solving Helmholtz there and therefore vanishes throughout the cell by the strong minimum principle. Evaluation at one interior point per cell would embed the three-dimensional \(L\) into \(\mathbb R^2\), a contradiction. This argument along subsequences gives \(\limsup_j\lambda_1(D_j)<\mu\).

The global mode \(\phi\) lies in \(E_*\). In fact for a strong shell recovery \(s_j\to\phi\), its weak ground-mode equation and the full eigenfunction equation give
\[
 (\gamma-\mu)\langle g,\phi\rangle
 =\lim_j\left(\int_B\nabla g_j\cdot\nabla s_j-\mu\int_B g_j s_j\right)=0.
\]
Thus \(g\perp\phi\), and (1) applies. Positivity and this orthogonality imply that \(g\) has positive mass on both cells.

If either physical phase were unbounded along a subsequence, a unit normalized limit \(u\in E_*\) would vanish on all visible cells. If both are visible this already contradicts its unit norm. Otherwise it is supported on the single remaining cell \(C\) up to a null set. Then \(u\in H^1_0(C)\). To see this, the global zero extension has zero trace on the regular interface from its vanishing on the opposite side. The interior singular nodal set has locally finite \(\mathcal H^{n-2}\) measure, hence zero \(H^1\) capacity. Together with the outer Dirichlet trace, this gives vanishing quasi-everywhere off \(C\), the characterization of \(H^1_0(C)\). The local Helmholtz equation and simplicity of the ground state on \(C\) now give \(u=c\phi\mathbf1_C\), which cannot be orthogonal to \(g\). This proves boundedness. [Hardt, Hoffmann-Ostenhof, Hoffmann-Ostenhof and Nadirashvili, critical sets of elliptic solutions](https://ucrisportal.univie.ac.at/en/publications/critical-sets-of-solutions-to-elliptic-equations/)

The limit of the physical first phase equals \(\phi\) on every visible cell by the wall germ and continuation. Their difference belongs to \(E_*\) and vanishes on those cells. The preceding single-cell argument makes the difference zero. The physical energy identity now upgrades convergence to strong \(H^1_0(B)\). For any weak limit \(b\) of the bounded second phase, the two visible germs on even one wall strip show that \(b\) and \(\phi\) are independent. They consequently span \(E_*\).

## A sign-changing interface trace and a local energy test

In the two-cell case let \(Z_{\rm reg}=\{\phi=0,\ \nabla\phi\ne0\}\cap B\). For every limiting second phase,
\[
  \int_{Z_{\rm reg}} (\operatorname{Tr} b)\,|\nabla\phi|\,d\mathcal H^{n-1}=0,
  \qquad
  \mathcal H^{n-1}\{\operatorname{Tr} b>0\}>0,\quad
  \mathcal H^{n-1}\{\operatorname{Tr} b<0\}>0                              \tag{2}
\]
where the last two sets are taken in \(Z_{\rm reg}\). Indeed \(\phi^+=\max(\phi,0)\in F\) admits strong shell recovery. Testing the second phase against this recovery gives \(\int_B(\nabla b\cdot\nabla\phi^+-\mu b\phi^+)=0\). The distribution \((\Delta+\mu)\phi^+\) is the positive measure \(|\nabla\phi|\,\mathcal H^{n-1}\big|_{Z_{\rm reg}}\) inside \(B\). This follows by integration across regular charts, or convex smoothing of the positive part. The positive distribution belongs to \(H^{-1}(B)\), hence charges no sets of zero capacity, including the singular nodal set. Its pairing against \(b\in H^1_0(B)\) is the integral of its quasi-continuous representative, agreeing with the Sobolev trace surface-almost everywhere. If this trace vanished on every regular patch up to surface-null sets, \(b\) would split into two zero-Dirichlet cell eigenfunctions by the same removability argument. On the visible cell its measured germ would then be a multiple of \(\phi\). This proves (2).

For any nonnegative \(\eta\in C_c^\infty(B)\) one also has
\[
       \int_B\eta\big(|\nabla b|^2-\mu b^2\big)
                         \le \tfrac12\int_B b^2\Delta\eta .                \tag{3}
\]
Test the shell equation with \(\eta B_j\), integrate its cross term as \(-\tfrac12\int B_j^2\Delta\eta\), and use lower semicontinuity and strong \(L^2\) convergence. Equality holds inside either nodal cell by its Helmholtz equation. Thus the right side minus the left defines a nonnegative measure supported on the nodal interface. When both cells are visible, the exterior Cauchy germs determine \(b\) uniquely on their interiors by continuation. Failure of such continuation, incompatible \(H^1\) traces, failure of (2), or failure of (3) excludes an endpoint sequence and gives a neighborhood free of strictly buried rivals. These tests require no proposed inner solid.

When only one cell is visible, continuation in that one cell still determines the trace on the *entire* regular interface: every regular patch separates the positive and the negative cells. Thus (2) is already a measured test. There is also a one-real-parameter version of (3). Denote the hidden cell by \(H\) and set \(f=\phi\mathbf1_H\). Seek one extension \(b_0\in H^1_0(B)\) of the visible continuation that solves Helmholtz in \(H\). Failure to find such an extension analytically excludes the sequence. If one exists, all possibilities are \(b_0+a f\), \(a\in\mathbb R\), by zero trace on the regular interface, removability at its singular set and simplicity on \(H\).

Write \(D_\eta(v)\) for the right side of (3) minus its left side with \(v\) in place of \(b\). Then
\[
 D_\eta(b_0+a f)=D_\eta(b_0)
       +a\,\langle(\Delta+\mu)f,\,\eta b_0\rangle,\qquad
 (\Delta+\mu)f=\operatorname{sgn}(\phi|_H)
                   |\nabla\phi|\,\mathcal H^{n-1}\big|_{Z_{\rm reg}} .
\]
Indeed \(D_\eta(f)=0\) by testing its cell equation with \(\eta f\). Expanding the mixed coefficient and testing the cell equation of \(b_0\) with \(\eta f\) gives the stated pairing. Thus (3) imposes closed half-line constraints on the single constant \(a\), with zero-slope tests imposing inequalities on \(b_0\) alone. When (2) holds, nonnegative smooth tests can be selected with slopes of either sign by regularity of these signed Radon measures. The feasible set is therefore either empty or a bounded closed interval, possibly one point. An empty set excludes matches in a neighborhood. This uses the filled geometry and the one prescribed column, including when the second cell has no visible wall patch.
