# Complete harmonic screening on open arcs at the disk dipole

Consider a sequence of distinct matching planar sound-soft pairs inside the closed unit disk \(B\), whose frequencies tend to \(a=j_{1,1}\). Each candidate has \(C^2\) walls and a connected individual exterior, with unrestricted component counts. Rotate the incidence to one fixed direction and remove its constant translation phase. Let \(q_B(t)\) denote the limiting disk total's outward complex conormal at \(e^{it}\). Write \(p(t)=[q_B(t)]\) for its real line in \(\mathbb C=\mathbb R^2\), endowed with the smaller unoriented angular distance. The disk series gives a smooth, everywhere defined \(p\) with cyclic variation \(V=\int_0^{2\pi}\rho(t)\,dt>22.341\), where \(\rho(t)=|\partial_t\arg q_B(t)|\) and \(\|\rho\|_\infty<9.848\). [Certified nonvanishing and angular variation](../Schiffer_Ansh/scratchpad/disk_projective_flux_variation.py)

For each late pair the filled joint hull \(T_j\) consists of one connected Jordan solid \(H_j\) containing all discrepancies, together with a nonempty union \(S_j\) of separately exposed components common to both candidates. Put \(O_j=\mathbb R^2\setminus T_j\). Define \(M=4\pi\) for a nonnested sequence and \(M=2\pi\) for a nested one; \(4\pi\) works for a mixed sequence. With harmonic measure taken in \(O_j\),
\[
 \liminf_j\omega_{T_j}^{\infty}(\partial S_j)
       \ \ge\ \frac{22.341-M}{2\pi\|\rho\|_\infty} .                       \tag{1}
\]
In particular the lower limit exceeds **15.7%** for unrestricted pairs and **25.9%** for nested pairs. The angular distribution satisfies a stronger constraint. After passing to a subsequence there is an open set \(A\) of angles, of length at least \((V-M)/\|\rho\|_\infty\), such that on every relatively compact subarc \(I\subset A\),
\[
       \int_I \omega_{T_j}^{e^{it}}(\partial H_j)\,dt\longrightarrow0,
       \qquad \int_I \omega_{T_j}^{e^{it}}(\partial S_j)\,dt\longrightarrow |I|.
                                                                         \tag{2}
\]
Here a starting point on the actual wall has unit mass at itself. Thus an entire open set of starting angles becomes fully screened on average, even if many small common components act together. The assertions are necessary conditions on exact collisions.

## The active wall and the disk limit

For a nonnested pair at \(k_j^2<\lambda_4(B)\), both discrepancies \(C_{i,j}=E_{i,j}\setminus\overline O_j\) are connected and must meet. Otherwise the disjoint spectral triples violate the enclosing disk count. Every exclusive exposed arc contains an inward segment into the opposite discrepancy. All differing arcs therefore bound one hull component \(H_j\). An exposed same-sided tangency identifies an entire constituent solid in both candidates. Its free exterior collar puts it in a separate hull component. Opposite-sided exposed tangency is impossible, and the remaining exposed crossings are finite and transverse. Consequently every other hull component is one entire shared constituent, and \(H_j\) is a piecewise smooth closed Jordan solid. There may also be buried common material inside \(H_j\). On its exterior boundary the two second-eigenfunction sign counts and the continuity of the projective conormal at the switches give cyclic variation at most \(4\pi\). This reasoning on \(H_j\) uses the fact that the connecting sign paths lie in its interior; it is independent of the separate shared components in the unbounded fluid. In the nested case there is one discrepancy in a single component of the larger solid. Every other larger component must be shared. The active outer wall has just one label, by same-sided contact propagation at any hypothetical contact, so the same argument gives \(2\pi\). [Projective conormal bound, contact, and geometry](strict-disk-enclosure-gap-without-shared-components.md)

Since \(H_j\) contains a three-dimensional discrepancy trial space, it converges to \(\overline B\) in filled-set Hausdorff distance by strict comparison after deleting any fixed interior subdisk. The actual common exterior field \(U_j\), extended by zero over **all** of \(T_j\), converges strongly in \(L^2\) on fixed disks to the zero-extended disk total \(U_B\) at \(a\), and smoothly on compact exterior sets. To see this with arbitrarily many shared components, the weak Dirichlet-space convergence condition follows already from planar complementary stability for the single connected \(H_j\), since a zero extension over \(T_j\) vanishes there. Smooth tests supported off \(\overline B\) give recovery for the entire \(T_j\subset\overline B\). Compact embedding, the fixed-circle outgoing variational equation and uniqueness in the limiting disk exterior yield the asserted convergence. Let \(g_j\) be the normalized exterior conformal map **from the complement of \(H_j\) onto the exterior unit disk**, with positive derivative at infinity. It and its inverse tend to the identity locally in the disk exterior. Their boundary values are homeomorphisms on the Jordan wall. [Compactness and harmonic coordinates](strict-disk-enclosure-gap-for-connected-pairs.md)

## Flux assigned to every part of the accessible wall

For a continuous boundary function \(b\) on \(\partial T_j\), denote its bounded harmonic extension to \(O_j\) by \(W_j[b]\). At \(x\in O_j\) it is the integral of \(b\) against harmonic measure \(\omega_{T_j}^x\). The piecewise Lipschitz boundary is regular for the Dirichlet problem. On a boundary starting point use the point mass there. A bounded exterior harmonic function in the plane extends harmonically over infinity after inversion. Since \(T_j\subset\overline B\), the circle mean formula yields the probability measure identity
\[
            \omega_{T_j}^{\infty}
          =\frac1{2\pi}\int_0^{2\pi}\omega_{T_j}^{e^{it}}\,dt .
\]

Let \(q_j\) denote the common outward complex conormal on all of \(\partial T_j\), including the shared components. The complex measures satisfy
\[
 \left\|q_j\,ds-\int_0^{2\pi}q_B(t)\,\omega_{T_j}^{e^{it}}\,dt\right\|_{\rm TV}
                  \longrightarrow0 .                                    \tag{3}
\]
To prove this, first take a smooth test \(b\) of supremum norm at most one. Pair Green's identity on a fixed measuring disk minus \(T_j\) with \(W_j[b]\). On the measuring circle the harmonic functions and their first derivatives have a bound independent of \(j,b\), by the sup norm and interior estimates in a fixed free collar. Replacing \(U_j\) by \(U_B\) in both outer Cauchy terms costs \(o(1)\) uniformly in \(b\). For the volume term extend \(W_j[b]\) boundedly across \(T_j\); strong \(L^2\) convergence of the zero-extended totals and frequency convergence likewise give a uniform \(o(1)\). The resulting terms are exactly the Green identity on the measuring disk minus \(\overline B\), since \(U_B\) vanishes inside \(B\), and the restriction of \(W_j[b]\) is harmonic outside \(B\). Its trace on the reference wall is \(\int b\,d\omega_{T_j}^{e^{it}}\). For smooth \(b\) the harmonic test has finite local energy, and each finite-j hull has bounded physical gradients up to its finitely many corners by the native fields. Thus the wall measures in this argument are the ordinary conormal measures. Density in continuous tests proves (3). In particular, uniformly over Borel subsets \(G\subset\partial T_j\),
\[
 \int_G|q_j|\,ds\ \le\ \int_0^{2\pi}|q_B(t)|\,\omega_{T_j}^{e^{it}}(G)\,dt+o(1)
             \ \le\ 2\pi\|q_B\|_\infty\,\omega_{T_j}^{\infty}(G)+o(1).
\]

## Angular localization on the active wall

Let \(K_j(t,ds)\) denote the subprobability kernel of landing on \(\partial H_j\) from \(e^{it}\) before reaching a shared component, followed by the map \(g_j\) to the unit circle. It is the pushforward of \(\omega_{T_j}^{e^{it}}|_{\partial H_j}\). Define
\[
  \nu_j=(g_j)_*\bigl(\omega_{T_j}^{\infty}|_{\partial H_j}\bigr)
       =\frac1{2\pi}\int K_j(t,ds)\,dt,\qquad
  \mu_j=(g_j)_*\bigl(q_j\,ds|_{\partial H_j}\bigr).
\]
Writing \(ds\) in \(q_j\,ds\) means physical arclength; the second coordinate of \(K_j(t,ds)\) is the circle angle. By maximum principle comparison of nonnegative harmonic tests, \(K_j(t,\cdot)\) is dominated by the full exterior Poisson probability at \(g_j(e^{it})\), for the problem with only \(H_j\) removed. The same comparison at infinity gives \(0\le\nu_j\le ds/(2\pi)\) in circle angle. Indeed the full harmonic extension onto the complement of \(H_j\) is nonnegative on every omitted shared wall, and both extensions have the same nonnegative data on \(\partial H_j\).

The dominating Poisson kernels concentrate near the starting angle in the following integral sense. For every continuous circle function \(h\),
\[
       \int_0^{2\pi}\int|h(s)-h(t)|\,K_j(t,ds)\,dt\longrightarrow0.       \tag{4}
\]
For this, \(F_j(z)=1/g_j(1/z)\) is a holomorphic self-map of the unit disk fixing zero; its positive derivative there tends to one by the normalized kernel convergence. With circle measure normalized to one, its Hardy norm satisfies
\[
       \|F_j-z\|_{H^2}^2=\|F_j\|_{H^2}^2+1-2F_j'(0)
                           \le2(1-F_j'(0)).
\]
At \(z=e^{-it}\) this gives \(1/g_j(e^{it})-e^{-it}\to0\) in angular measure. The exterior Poisson measure at \(g_j(e^{it})\) is the ordinary disk Poisson measure at \(1/\overline{g_j(e^{it})}\). At any unit-circle starting value its meaning is the point mass. Uniform continuity and the Poisson approximate identity show that the inner integral for the dominating probability tends to zero in measure in \(t\), and boundedness gives convergence in \(L^1(dt)\). This proves (4), including in the presence of long thin fjords of the active hull.

Push (3) onto the active circle and use (4) with \(h=q_B\) to replace \(q_B(t)\) by \(q_B(s)\) inside the kernel. This gives the norm estimate
\[
                          \|\mu_j-2\pi q_B\nu_j\|_{\rm TV}\to0 .           \tag{5}
\]
The starting-angle measure \(\omega_{T_j}^{e^{it}}(\partial H_j)\,dt/(2\pi)\) has the same weak limits as \(\nu_j\), by (4) for arbitrary continuous \(h\).

## The open angles with zero limiting exposure

Pass to a subsequence with \(\nu_j\rightharpoonup\nu=f(s)\,ds/(2\pi)\), \(0\le f\le1\), and set \(F=\operatorname{supp}\nu\). The cyclic variation of \(p\) restricted to this closed set, defined by suprema of distance sums over all finite cyclically ordered samples in \(F\), is at most \(M\). Indeed choose disjoint small arcs about any finite list of such samples. Each open arc has \(\nu_j\)-mass bounded below eventually. On it \(q_B\) is close to its nonzero center value \(v\). Estimate (5) forces a point of the active arc with actual conormal line arbitrarily close to \([v]\) as the arc shrinks. Explicitly, if every nonzero conormal line had distance at least \(\eta\) from \([v]\), it would give \(|\operatorname{proj}_{v^\perp}\mu_j|\ge\sin\eta\,|\mu_j|\) there in total variation. Yet (5) gives \(|\mu_j|\ge 2\pi\inf|q_B|\,\nu_j-o(1)\) in mass on the arc, while the transverse measure has mass at most \(2\pi\sup|q_B-v|\,\nu_j+o(1)\). Shrink the arc first to obtain the contradiction at fixed \(\eta\). Finitely many corners and conormal zeros carry zero flux mass. The samples thus obtained in cyclic order satisfy the active-boundary budget, and sending the arc radii and direction errors to zero proves the claim. For \(F=\varnothing\) take its restricted variation as zero.

For every closed \(F\), including those with Cantor subsets, one has
\[
             V\le \operatorname{Var}_F(p)+\int_{S^1\setminus F}\rho(s)\,ds.
\]
To verify it, take a finite cyclic partition of the whole circle. Only finitely many complementary open intervals contain partition marks. If \(F\ne\varnothing\), insert both endpoints of each such interval; when \(F\) is a singleton these endpoints are the same circle point. The contributions inside the selected intervals are bounded by their integrated speeds. The remaining distances join marks of \(F\) in cyclic order and their sum is at most its restricted variation; adding back the nonnegative endpoint distances of the intervals merely completes that restricted partition. Refinement does not decrease the original sum. Take suprema; the empty-set case follows from the definition of \(V\). In particular
\[
        \int_{S^1\setminus F}\rho\ge V-M,\qquad
        |S^1\setminus F|\ge (V-M)/\|\rho\|_\infty .
\]
Taking \(A=S^1\setminus F\) and using the common weak limit of the two angular exposure measures proves (2) by testing compact subarcs of \(A\). Finally
\[
   \lim_j\omega_{T_j}^{\infty}(\partial S_j)=1-\nu(S^1)
                \ge |A|/(2\pi),
\]
since \(f\le1\) and \(f=0\) off \(F\). Applying this to a subsequence realizing the lower limit proves (1). The speed integral on \(A\) is the sharper constraint when the angular speed varies appreciably along the reference circle.

## A detached active solid loses all harmonic exposure at a power rate

Let the connected Jordan solids \(D,L\subset\overline B\) be disjoint, and suppose the total \(U_D\) for one traveling plane wave vanishes on \(\partial L\). Then \(D\) and \(D\mathbin{\dot\cup}L\) match, \(H=L\) is the active hull and \(S=D\) is the shared component. Write \(\delta=k^2-a^2>0\), and set \(h=\sup_{B\setminus L^\circ}(1-|x|)\). For all small \(\delta\) there is an absolute constant \(C\) with
\[
            \omega_{D\cup L}^{\infty}(\partial L)\le Ch\le C'\sqrt\delta,
         \qquad \omega_{D\cup L}^{\infty}(\partial D)\ge1-C'\sqrt\delta .
\]
This applies to interleaved fingers of either wall. It concerns harmonic measure at infinity, allowing the entire remaining exposure to be concentrated on a small set of angles.

The detached-chamber estimate gives \(B_{1-h}\subset L^\circ\), \(h\le C\sqrt\delta\), and \(\|U_D\|_{H^1(L^\circ)}\le Ce^{-c/h}\). For any real quadrature \(v\) of this Dirichlet eigenfunction, \(\int_{\partial L}|\partial_\nu v|\,ds\le k^2\int_{L^\circ}|v|\,dx\). Indeed the distribution \((\Delta+k^2)|v^0|\) of its zero extension is a positive measure dominating \(|\partial_\nu v|\,ds\) on the wall. Testing with a compact cutoff equal to one on a neighborhood of \(L\) gives the inequality. The conormal of \(U_D\) is the same from both sides since \(D\) and \(L\) are disjoint. Adding the two real bounds yields
\[
                      \int_{\partial L}|q|\,ds\le Ce^{-c/h} .               \tag{6}
\]
[Exponential chamber bound](exponential-darkening-of-a-detached-disk-chamber.md) · [Boundary absolute-flux inequality](../Schiffer_Ansh/scratchpad/closing-ring-spectra.md)

For the quantitative form of (3) use the reference disk of radius \(b=1+h\) and the *current* \(k,d\). This places its circle strictly outside both solids. Write \(W\) for the actual common total, zero extended over \(D\cup L\), and \(E=\int_{B_b}|\nabla W|^2\). Radial integration from the inner zero disk of radius \(1-h\) gives
\[
       \|W\|_{L^2(B_b)}^2\le Ch^2 E,\qquad
       \|W\|_{L^2(\partial B_b)}\le C\sqrt{hE}.
\]
The real energy identity on \(B_b\), with outgoing exterior Dirichlet-to-Neumann map \(\Lambda_b\), reads
\[
 E-k^2\|W\|_{L^2(B_b)}^2
     =\Re\langle\Lambda_b W,W\rangle+\Re\int_{\partial B_b}\overline{g}\,W\,ds,
 \qquad g=(\partial_r-\Lambda_b)e^{ikd\cdot x}.
\]
Its first right-hand term is nonpositive. In each Fourier mode this follows from the decrease of \(|H_n^{(1)}(r)|\) for positive \(r\), by Nicholson's integral formula. The smooth forcing \(g\) is uniformly bounded in \(L^2\) for the compact range of \(k,b,d\), for example from the disk Fourier expansion. Absorption gives \(E\le Ch\) and \(\|W\|_{L^2(\partial B_b)}\le Ch\). Outside \(B_b\), the difference from its reference disk total is outgoing with this Dirichlet trace. The Fourier multiplier propagating from \(b\) to \(r\ge b\) is \(H_n^{(1)}(kr)/H_n^{(1)}(kb)\), of modulus at most one. Hence the difference has \(L^2\) norm \(O(h)\) on every fixed observation annulus outside \(B_b\), uniformly down to \(r=b\). Interior elliptic estimates give the same order for Cauchy data on a fixed, strictly exterior measuring circle. Combined with the inner \(L^2\) bound these estimates give an \(O(h)\) error in (3) for this reference disk, uniformly over all unit sup-norm wall tests. [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) · [Disk propagation and flux coefficients](../Schiffer_Ansh/scratchpad/hausdorff-harmonic-signs.md)

Define \(Q_b(t)=b\,q_{B_b;k,d}(be^{it})\), including the arclength change. It has \(|Q_b|\ge c_0>0\) and uniformly bounded chordal Lipschitz constant by the disk series, the nonvanishing certificate at \(a\), and \(kb\to a\). Use the masked hitting kernel \(K_b(t,ds)\) from \(be^{it}\) onto the conformal circle of \(L\), and put \(m=\omega_{D\cup L}^{\infty}(\partial L)\). Its mass integrated against \(dt/(2\pi)\) equals \(m\). The unmasked Poisson probability \(P_b(t,ds)\) dominates it. Its first complex moment equals \(1/\overline{g_L(be^{it})}\), where \(g_L\) maps the exterior of \(L\) onto the exterior unit disk. The coefficient of \(e^{it}\) in this moment is \(\operatorname{cap}_{\log}(L)/b\), by the Laurent expansion at infinity, or the derivative of \(1/g_L(b/z)\) at zero. Consequently
\[
 \frac1{2\pi}\int\!\!\int |e^{is}-e^{it}|^2\,P_b(t,ds)\,dt
      =2\left(1-\frac{\operatorname{cap}_{\log}(L)}b\right)\le4h,
\]
using monotonicity of logarithmic capacity and \(\operatorname{cap}_{\log}(\overline B_{1-h})=1-h\). Cauchy–Schwarz and the Lipschitz bound show that replacing \(Q_b(t)\) by \(Q_b(s)\) in the gated flux formula costs at most \(C\sqrt{hm}\) in total variation. If \(\nu=(g_L)_*(\omega_{D\cup L}^{\infty}|_{\partial L})\), the target measure \(2\pi Q_b\nu\) has norm at least \(2\pi c_0m\). The actual active flux has norm bounded by (6). Thus
\[
                2\pi c_0m\le Ce^{-c/h}+Ch+C\sqrt{hm}.
\]
Young's inequality absorbs the square-root term and yields the stated rate. Neither the rate constant nor the chamber estimate assumes a uniform interwall clearance.
