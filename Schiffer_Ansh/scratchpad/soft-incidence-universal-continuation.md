# Which incident directions enable extra spatial continuation?

Fix a planar bounded \(C^2\) sound-soft reference \(D\) with connected exterior, and \(k>0\). Identify the incidence circle with \(z=e^{i\theta}\). Let \(U_z\) denote the physical total germ on a fixed ball \(B\) well outside the true obstacle and all same-data rivals at all directions. Such a common radius exists by direction-uniform far decay of the true field. The directions are deterministic parameters. Logarithmic capacity in the statements below is that of a compact subset of the **incidence circle**, independently of the physical obstacle's capacity.

## 1. Bounded continuation on a nonpolar set forces continuation for all directions

Let \(\Omega\) be a fixed bounded connected open set containing \(\bar B\). For each integer \(M\ge1\) define
\[
 S_{\Omega,M}=\{z\in S^1:\ \exists V\in L^2(\Omega),\
 (\Delta+k^2)V=0,\ V|_B=U_z|_B,\ \|V\|_2\le M\}.
\]
This is compact by weak \(L^2\) compactness and continuous dependence of the seed on \(z\). If any \(S_{\Omega,M}\) has positive logarithmic capacity, the whole complex family has a common single-valued Helmholtz continuation to \(\Omega\), holomorphic in every \(z\in\mathbb C^*\) as a family of local fields. A uniform \(L^2\) bound all the way to \(\partial\Omega\) for the continued fields is not required.

On \(B\), the physical germ is holomorphic for \(z\in\mathbb C^*\) by solving the exterior problem with complex incident data \(e^{ik x\cdot ((z+z^{-1})/2,(z-z^{-1})/(2i))}\). The complex direction still has bilinear square one. The outgoing scattered solution depends boundedly and linearly on its boundary trace. Thus the Laurent truncations \(P_n\) of degrees \(-n,\ldots,n\) approximate \(U_z|_B\) supergeometrically in \(L^2(B)\), uniformly on each fixed compact annulus. For any \(a>0\), Cauchy on sufficiently large and small fixed bounding circles gives error \(O_a(e^{-an})\).

Put \(S=S_{\Omega,M}\) and choose \(2n+1\) Fekete points \(z_j\in S\), maximizing the absolute Vandermonde determinant. For \(p_j(w)=\prod_{\ell\ne j}(w-z_\ell)\), this maximality gives \(|p_j(z_j)|=\sup_S|p_j|\). Monicity and the capacity of a polynomial lemniscate give
\[
                     |p_j(z_j)|\ \ge\ \operatorname{cap}(S)^{2n}.
\]
Indeed \(S\subset\{|p_j|\le\sup_S|p_j|\}\), whose capacity is \((\sup_S|p_j|)^{1/(2n)}\). In particular for bounded \(|w|\) the cardinal polynomials \(p_j(w)/p_j(z_j)\) cost at most an exponential in \(n\). [Polynomial lemniscate capacity](https://www.sciencedirect.com/science/article/abs/pii/S0022247X21006648)

For \(V_j\) the unique continuations at \(z_j\), interpolate by
\[
               H_n(x,w)=w^{-n}\sum_j z_j^n V_j(x)\,
                             \frac{p_j(w)}{p_j(z_j)}.
\]
For \(w\) on a fixed compact annulus, \(\|H_n(\cdot,w)\|_{L^2(\Omega)}\le C e^{Cn}\). On the seed \(B\), interpolation reproduces \(P_n\) exactly and its error on the residual is bounded by \(Ce^{Cn}\) times the supergeometric Laurent tail there. Hence \(\|H_n-U_w\|_{L^2(B)}=O_a(e^{-an})\) for *every* \(a>0\), uniformly on the annulus.

Each difference \(h_n=H_{n+1}-H_n\) solves Helmholtz on \(\Omega\), is supergeometrically small on \(B\), and grows only exponentially in global \(L^2\). For every fixed ball \(B'\Subset\Omega\), a finite overlapping-ball chain gives constants \(0<\mu<1,C<\infty\) with
\[
    \|h_n\|_{L^2(B')}\le
       C\|h_n\|_{L^2(B)}^\mu
        \|h_n\|_{L^2(\Omega)}^{1-\mu}.
\]
This follows from concentric three-ball log convexity of the harmonic lift \(e^{ks}h_n(x)\) in one extra real dimension and finite iteration along a compact path. It applies to complex-valued solutions by the squared-norm harmonic expansion. Cylindrical dimensional constants are fixed along the chosen finite chain. Taking \(a\) sufficiently large gives summability of these differences on \(B'\), uniformly in the annulus. Consequently \(H_n\) converges locally, with local spatial derivatives by interior estimates, to a solution holomorphic in \(w\) throughout \(\mathbb C^*\). It is the prescribed germ on \(B\). Interior analytic estimates give joint real analyticity in \(x,\theta\) on the real circle.

**What worked.** Supergeometric approximation of the exterior seed beats exponential interpolation cost and any finite loss of propagation exponent along a spatial path. **What remains.** An infinite compact polar interpolation set need not have the exponential cardinal-polynomial bound used here.

## 2. One common exceptional set for every candidate exterior

Take the countable family of bounded connected tubes \(\Omega\) formed by finite unions of rational open boxes and containing \(\bar B\). Include also a countable collection of bounded polygonal perforated neighborhoods if desired. For a fixed \(\Omega\), either some \(S_{\Omega,M}\) has positive capacity and the conclusion of section 1 holds, or every \(S_{\Omega,M}\) is compact polar. Let \(P=P(D,k)\) be the union of the latter sets over all such tubes and all \(M\). This is a countable union of compact polar sets, hence polar.

For \(z_0\notin P\), any connected open region \(Y\supset\bar B\) on which the physical germ at \(z_0\) admits single-valued Helmholtz continuation supports single-valued continuation of **all** incident germs \(U_z\). To see this exhaust \(Y\) by increasing rational tubes with closures in \(Y\). On each tube the \(z_0\) solution is bounded on the closure and hence lies in some \(S_{\Omega,M}\). Therefore the joint extension from section 1 exists there. These extensions agree on nested tubes by agreement on the seed. The construction controls arbitrary \(Y\) at once and does not identify continuations taking different paths until a common single-valued region is specified.

In particular, if an obstacle \(K\) at \(z_0\notin P\) matches the true data, the true family for **every** incidence extends throughout \(E_K\). At \(z_0\) use the actual physical solution of \(K\) in \(E_K\); for other directions the continued field need not have zero trace on \(\partial K\). This conclusion is about analytic continuation, not an equal-data assertion for all of them.

**What worked.** Countable tubes cover every individual competitor exterior and impose no regularity on how the competitors vary. **What remains.** A universal continuation into a smaller obstacle's exterior alone does not satisfy its boundary condition. For example a soft ball can have a punctured continuation for every direction.

## 3. A deterministic exclusion for moving nowhere-analytic rivals

Suppose \(K_1\) is a matching rival at \(z_1\notin P\) with no relatively open analytic arc in any boundary component. For any matching \(K_2\) at any \(z_2\notin P\), one has \(K_1\subseteq K_2\) in the sense of filled solids. The reference \(D\) itself can be used as \(K_2\). Indeed section 2 supplies a Helmholtz continuation of the \(z_1\) germ on \(E_{K_2}\). On the unbounded component \(G\) of \(E_{K_1}\cap E_{K_2}\) it agrees with the physical \(K_1\) field at \(z_1\). If there were \(p\in\partial G\cap E_{K_2}\), this point would be on \(\partial K_1\). In a small ball contained in \(E_{K_2}\), the connected exterior half of its \(C^2\) wall chart meets \(G\) and lies in \(G\). Thus a nonzero analytic real phase of the continued field vanishes on an entire open arc of \(\partial K_1\). Every \(C^1\) planar nodal arc of a nontrivial real analytic Helmholtz field is analytic, including at critical zeros by the simple angular roots of the leading harmonic polynomial. This contradicts the stated boundary property. Therefore \(G\) has no relative frontier in the connected exterior \(E_{K_2}\), so \(G=E_{K_2}\). [Planar nodal-arc regularity](connected-field-review.md)

Two such nowhere-analytic rivals at any two directions outside \(P\) must consequently be identical. If that single rival is distinct from \(D\), it matches \(D\) at only finitely many directions by the fixed-pair shell multiplicity bound. Thus the set of directions admitting a distinct \(C^2\) rival with nowhere-analytic boundary is contained in **one countable union of compact polar sets and a finite fixed-pair set**, regardless of nesting, topology, or prior bounds on the rivals. For any given nondegenerate incidence arc there is a deterministic direction that rules out this entire competitor class. One exact selection is to avoid the enumerated compact polar sets and those finitely many points by successive nested closed rational subarcs. This is an existence construction with exact continuation predicates, not a finite numerical algorithm. A polar subset need not be countable, so individual directions inside it still require other tests.

**What worked.** Every nonanalytic exposed wall patch must stay outside the universal continuation region, which orders the rivals even though different incidents are used for the two comparisons. **What remains.** A component with an open analytic patch may be exposed through that patch. A single nonanalytic point per component does not yield this comparison.

## 4. Smaller analytic rivals and moving singular supports

For connected analytic true \(D\) consider connected strictly smaller **analytic** rivals \(K\Subset D\). Their exceptional directions either contain a nondegenerate interval or form a polar set. Here strict containment includes positive clearance. For \(z_0\notin P\) and a matching analytic \(K\), its actual field extends analytically across its compact wall. Choose a rational square \(B_R'\) containing \(\bar D\) and \(\bar B\) with margin. Choose a finite union \(C\) of closed rational boxes compactly inside \(K\) which covers every point of \(K\) outside a sufficiently thin interior collar of \(\partial K\). This can be done using a finite cover of a compact erosion of \(K\). Fill any trapped bounded complement components of \(C\) as necessary, or retain the connected component of \(B_R'\setminus C\) containing the seed and the entire exterior-side collar. Its resulting complement lies inside \(K\), since \(E_K\cap B_R'\) is connected. The resulting bounded semialgebraic region \(\Omega\) contains \(B_R'\cap E_K\) and a bilateral neighborhood of its whole inner wall, and the physical germ at \(z_0\) continues single-valuedly there using the analytic wall collar. Hence the true family has joint continuation on \(\Omega\) for all incidence directions by section 2.

For each of these countably many possible \(\Omega\) with universal continuation, use the finite zero-wall catalogue on compact semialgebraic subregions in \(\Omega\), exactly as in [the moving direction experiment](soft-moving-incidence-nested-walls.md). Retain sheets enclosing \(B_R'\setminus\Omega\) and compactly inside \(D\). A retained planar \(C^2\) zero sheet is automatically analytic. Its filled room \(W\) is an actual smaller physical rival: the continued field is defined on \(B_R'\setminus W\), agrees with the true germ on the connected outer annulus in \(E_D\), has zero trace on \(\partial W\), and glues to the prescribed physical exterior field. Conversely the construction catches every smaller analytic \(K\) matching outside \(P\). The resulting exact direction subsets are globally subanalytic on each compact catalogue, hence finite unions of points and intervals, and are made entirely of physical matches. If none contains an interval, their union is countable; the total exceptional set lies in this countable union together with \(P\), hence is polar.

**What worked.** Interpolation into single-valued spatial domains permits the same finite real-analytic catalogue for smaller analytic walls even when the original germ's continuation domain was unknown. **What remains.** A smaller \(C^2\) wall with both analytic and nonanalytic arcs can encounter a natural boundary. The catalogue does not require nor guarantee a bilateral extension at such a wall.

## 5. Exact moving-wall test under smooth angular illumination

For a fixed planar soft disk \(r\le a\), set
\[
       \psi_m(r)=J_m(kr)Y_m(ka)-Y_m(kr)J_m(ka).
\]
These real radial functions vanish at \(a\) and decay at infinity. Choose any subsequent zero \(b>a\) of \(\psi_0\), which is simple by the radial equation and the Wronskian. Choose \(m>kb\). Then \(\psi_m(b)\ne0\), since a zero at both endpoints would contradict the radial Dirichlet energy identity with \(m^2/r^2>k^2\) on the annulus. For small fixed real \(\epsilon\ne0\),
\[
         V_\theta(r,\phi)=\psi_0(r)+
                  \epsilon\psi_m(r)\cos(m(\phi-\theta))
\]
vanishes on the fixed disk and on a real-analytic Jordan wall near \(r=b\), by the implicit function theorem applied uniformly in \(\phi\). Its radius is nonconstant, since a fixed radius would have to be a common zero of both coefficients and \(b\) is the only nearby zero of \(\psi_0\). The family of walls rotates with \(\theta\); any two distinct members are incomparable since their bounded rooms have equal areas. All \(V_\theta\) have single-valued continuation through the same punctured plane.

Each is the physical total field of a smooth-density Herglotz incident wave: its incoming cylindrical expansion has only angular orders \(0,\pm m\); choose those Herglotz coefficients to match them. Subtracting this incident wave leaves an outgoing solution. The incoming coefficient is nonzero because a nonzero real field with zero incident coefficient could not solve the outgoing homogeneous disk problem. Thus the disk and the corresponding larger wall have exactly the same full far field for every parameter in this angular experiment.

**What worked.** This realizes an interval of moving physical rival walls for a fixed inner obstacle under an analytically parameterized family; the entire angular dependence is a trigonometric polynomial. **What remains.** These are smooth standing-wave illuminations, with real total fields. The specific single traveling plane wave supplies independent quadratures and nondecaying tails, and this construction yields no collision for it.
