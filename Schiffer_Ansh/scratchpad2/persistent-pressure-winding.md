# At what amplitude must a buried shell reveal a new winding?

Let a bounded smooth sound-soft host \(W\) and a strictly buried nonempty smooth solid \(K\Subset W\), both with connected exterior, give the same full far field for one unit traveling plane at \(k>0\). Write \(C=W\setminus K\), \(U=U_K\) for the physical total restricted to the shell, \(\rho=|U|\), and \(J=\Im(\bar U\nabla U)\). On \(\{\rho>0\}\) write \(d\theta=J/\rho^2\) for the phase differential. The two real quadratures are independent Dirichlet eigenfunctions in the shell by continuation to infinity. The argument below allows any number of holes, common zeros or nodal hypersurfaces in the shell, and works in any dimension \(n\ge2\).

Suppose the physical continuation from the outer wall supplies a connected compact band \(S\Subset C\) with
\[
       \rho\ge r_0>0,\qquad
       B_0=\int_S \rho^2|\nabla\theta|^2>0.
\]
One way to obtain this input is an oriented closed wall loop on which the complex conormal \(q=\partial_\nu U_W\) is nonzero with winding \(w\ne0\). A small inward parallel copy, thickened a little, has the same winding. The normal expansion \(U(p-t\nu)=-tq(p)+O(t^2)\) gives nonvanishing in the intervening open collar. Any supplied native continuation there agrees with every strict rival up to a first material contact, which would contradict nonvanishing. On a fixed analytic host the compact loop permits a common collar for all matching rivals. In particular this step uses neither the location nor the number of holes. A band around the interior copy has positive \(B_0\) since nonzero winding forces a varying phase. More generally the theorem uses any certified, accessible \(S\) with the indicated two inequalities.

Choose integers \(m\ge2,\ 1\le l<m\), usually with \(m\mid w\). Put
\[
   \gamma=1-\frac{l^2}{m^2},\qquad
   c_{m,l}=\frac12\left(\frac{\gamma}{48\pi m}\right)^2 .
\]
If \(N_W^<(k^2)<2l+3\), then for
\[
    h=\min\left(\frac{r_0}{2},
                \frac{c_{m,l}B_0}{k^2\int_C |U|}\right)               \tag{1}
\]
the connected component of \(\{|U|>h\}\cap C\) containing \(S\) has a closed loop whose winding is **not divisible by \(m\)**. In particular the path from \(S\) and that loop can avoid every point of modulus at most \(h\). For a planar collar of pressure winding \(w\) with \(m\mid w\), all loops in the measured annulus have divisible winding. The necessary new one goes beyond that annulus. Taking \(l=m-1\) gives the spectral threshold \(2m+1\). The constants are explicit lower bounds; no optimal constant is claimed. Formula (1) can use the physical bound \(\int_C|U|\le |W|^{1/2}\|U\|_{L^2(C)}\).

For a prime observed \(|w|=p\) and \(N_W^<(k^2)<2p+1\), the superlevel component in (1) actually contains a loop of winding **one**. It contains the original loop of degree \(\pm p\) and the nondivisible loop; transport them to a common base point inside the same component and apply Bézout by concatenating oriented copies. The resulting loop need not be simple. More generally let \(L=\lfloor(N_W^<(k^2)-1)/2\rfloor\ge1\). Apply the bound with \(l=L\) to the finitely many divisors \(m>L\) of \(|w|\), using the minimum of their positive levels (1). The winding subgroup on that one superlevel component has index at most \(L\) in \(\mathbb Z\): its positive generator divides \(w\), and no divisor above \(L\) can divide every winding. If the divisor set is empty the measured loop itself already bounds the index.

In a planar certified normal collar \(S=\{\Gamma_t:a\le t\le b\}\) with \(\rho\ge r_0\), let \(P_{\max}\) bound the lengths of the parallels. If their physical phases all have total variation at least \(V_0\) in radians, tangential Cauchy–Schwarz and coarea give
\[
                 B_0\ge (b-a)r_0^2 V_0^2/P_{\max}.
\]
Each total variation is at least the sum of the shorter circular angle distances between successive nonzero complex samples along its loop. In particular \(V_0=2\pi |w|\) is automatic for winding \(w\). With \(m=|w|\) the second term of (1) is at least \(\gamma^2(b-a)r_0^2/[1152\,P_{\max}k^2\int_C\rho]\). Thus the factors of measured winding cancel in this amplitude floor when the trial degree stays a fixed fraction below \(|w|\). A strict subsequence of small backtracks can increase \(V_0\) even when the net winding vanishes. Uniform lower bounds for these angular variations on the selected band are needed; point values only on an unverified interior loop do not certify them.

The [exact winding subgroup obstruction](../scratchpad/soft-angular-cut-mass-and-saturation.md) recovers \(2m+1\) nonpositive trials when the entire nonzero component admits an \(m\)-th root. Its topological alternative alone does not bound the amplitude on a nondivisible loop, or the cost of cutting those loops away.

## The winding subgroup reached from any regular pressure band

Let \(N=N_W^<(k^2)\). Every proper strictly buried match already requires \(N\ge3\), including for the disconnected hosts discussed below. Put \(L=\lfloor(N-1)/2\rfloor\). No observed boundary winding is required. On the component containing **any** accessible connected band \(S\) as above, at level
\[
 h_*=\min\left(\frac{r_0}{2},\
 \frac{B_0}{2k^2\int_C\rho}
 \left[\frac{1-L^2/(L+1)^2}{96\pi(L+1)}\right]^2\right),             \tag{1a}
\]
the image of the winding homomorphism is \(g\mathbb Z\) for an integer
\[
                             1\le g\le L.                              \tag{1b}
\]
The second term in (1a) is bounded below by \(c B_0/[(1+N)^4 k^2\int_C\rho]\) with an absolute positive constant. In particular, when \(N=3\) or \(4\), there is a loop of winding one connected to the measured band entirely at modulus above \(h_*\), even if every loop on the receiving patch has winding zero. When \(N\le2\) there is no strict match and no winding conclusion needs to be made.

To prove (1b) suppose the subgroup on that superlevel component is zero or its positive generator is at least \(L+1\). In the zero case take a real phase lift \(\Theta\) and set \(\psi=\Theta/(L+1)\) modulo \(2\pi\). In the other case the global \(g\)-th root exists; raise this circle map to the integer power \(j=\lfloor g/(L+1)\rfloor\). Its argument \(\psi\) has \(d\psi=d\theta/t\) with \(t=g/j\). In either construction \(L+1\le t<2(L+1)\). The proof of (2)–(3) below uses only this differential and single-valued periodic functions of \(\psi\). It therefore applies with this real \(t\) in place of \(m\), \(l=L\), and \(\gamma\ge1-L^2/(L+1)^2\). At the level (1a), (5) gives the required small cutoff cost uniformly over all possible \(g\). This yields \(2L+3>N\) nonpositive dimensions and the contradiction below. The rescaling of the root avoids testing infinitely many possible hidden periods or requiring an observed high-degree loop.

For a fixed candidate true host, \(S,r_0,B_0\) may be taken from a regular native continuation chart across an exposed boundary patch, certified to be free of every proposed rival. On any open regular chart the phase of a nonzero conormal cannot be constant on an open wall subpatch: a real physical quadrature would have zero Dirichlet and Neumann data there. Thus on some subpatch \(q\ne0\) and its phase varies, and a small inward thickening gives \(B_0>0\). A strictly buried match itself implies a two-sided analytic *field* germ, by agreement with its physical solution. Once a fixed common native chart is known, the nonzero normal-segment argument protects it uniformly over rivals of that same host. Only the continued field and the exposed wall are needed to evaluate the constants on a chosen band. If \(S\) is instead selected in a collar known only for one individual rival, the bound is individual as well. For varying hosts a common numerical bound requires certifying the same positive lower margins and continuation access over the family. Knowledge of far-field values alone does not identify which unexposed candidate wall to use.

## A quantitative cost for cutting phase periods

On any connected open \(G\subset C\cap\{\rho>0\}\) whose loop windings are divisible by \(m\), the covering-space criterion gives \(e^{i\psi}\) satisfying \(e^{im\psi}=U/\rho\). Let \(0\le\chi\le1\) be a cutoff supported there in the Sobolev sense used below. It is enough initially to take compactly supported Lipschitz cutoffs. Define
\[
         A=\int_G\rho^2|\nabla\chi|^2,\qquad
         B=\int_G\chi^2\rho^2|\nabla\theta|^2.
\]
Suppose \(B>0\). For a real trigonometric polynomial \(f\) through degree \(l\), the real shell trial is \(v_f=\chi\rho f(\psi)\), extended by zero. Write \(Q_k(v)=\int_C(|\nabla v|^2-k^2v^2)\). On \(G\) the modulus and current equations are \(\Delta\rho+k^2\rho=\rho|\nabla\theta|^2,\ \operatorname{div}J=0\). Integration by parts first against the modulus and then against the current gives exactly
\[
 Q_k(v_f)=\int_G\rho^2 f(\psi)^2|\nabla\chi|^2
    -\int_G\chi^2\rho^2|\nabla\theta|^2
            [f^2+m^{-2}ff'']\,(\psi).                                  \tag{2}
\]
Indeed the mixed term of the ground-state product calculation is
\(2m^{-1}\int \chi f f' J\cdot\nabla\chi\). Testing the current against \(\chi^2(ff')(\psi)\) changes this to \(-m^{-2}\int\chi^2\rho^2|\nabla\theta|^2(f'^2+ff'')\), canceling the squared derivative term.

Normalize \(\int f^2\,d\psi/(2\pi)=1\) and let \(g=f^2+m^{-2}ff''\). Its circular average is at least \(\gamma\). By Parseval, \(\int|f f''|\le2\pi l^2\). Hence a periodic primitive \(P\) of \(g-\operatorname{avg}g\) may be chosen with \(\|P\|_\infty\le6\pi\). The current test against \(\chi^2P(\psi)\) yields
\[
 \left|\int_G\chi^2\rho^2|\nabla\theta|^2
                  (g(\psi)-\operatorname{avg}g)\right|
                    \le 12\pi m\sqrt{AB}.
\]
With \(\|f\|_\infty^2\le2l+1\), (2) therefore gives
\[
                 Q_k(v_f)\le(2l+1)A-\gamma B+12\pi m\sqrt{AB}.        \tag{3}
\]
For \(\sqrt{A/B}\le\gamma/(48\pi m)\) this is strictly negative for every normalized \(f\). Strict negativity itself implies injectivity of the trial construction. This gives \(2l+1\) negative directions in \(H^1_0(C)\). Both true quadratures are \(Q_k\)-orthogonal to all shell tests, and together add two independent null directions. Extend to \(W\) by zero on the material. The resulting \(2l+3\) nonpositive dimensions require \(N_W^<(k^2)\ge2l+3\). For otherwise a nonzero combination would be orthogonal to every lower host mode, would saturate the host energy inequality, and so would be a host eigenfunction vanishing on the open rival.

Consequently, under the stated smaller spectral budget, **every** cutoff removing the topological obstruction to an \(m\)-th root and equal to one on \(S\) must have
\[
          \int_G |U|^2|\nabla\chi|^2>
               \left(\frac{\gamma}{48\pi m}\right)^2 B_0 .             \tag{4}
\]
This is a weighted cost of destroying the obstructing loops. It applies even when their number or the topology of the omitted set is unknown.

The spectral count also holds for a disconnected smooth true host \(W\) with connected exterior, with \(N_W^<\) summed over its components. The observed band lies in one component of the shell, and the negative trials are extended by zero elsewhere. The two null directions are the **global** physical quadratures restricted to all of the shell. If projection off the strictly lower \(W\)-spectrum produced a nonzero surviving vector, its form value would be nonnegative, which forces its entire negative-trial part to vanish. Its remaining part is a single global real physical phase extended by zero on the rival and is a threshold eigenfunction on \(W\). At least one component of \(W\) contains an open part of the nonempty solid \(K\). Unique continuation of the host eigenfunction forces it to be zero throughout that component. Strict burial leaves an open fluid collar there, so the same global phase of \(U_K\) vanishes on a fluid open set. Continuation in the connected exterior of \(K\) to the incident wave contradicts this. The material-bearing component may differ from the one containing \(S\). For the preliminary \(N\ge3\) count, use in place of the cutoff trials the first ground state of any connected shell component: the two global phases restrict to independent Dirichlet eigenfunctions there by the same continuation, so its simple first eigenvalue is strictly below \(k^2\). One negative direction and the two global null directions give the claimed strict count by the same argument.

## A cutoff adapted to the measured amplitude

For \(0<h\le r_0/2\), let \(G_h\) be the component of \(\{\rho>h\}\) containing \(S\). If its periods were all divisible by \(m\), define \(\chi=\chi_h(\rho)\) in \(G_h\), zero elsewhere, by
\[
  \chi_h(t)=
  \begin{cases}
   0 & t\le h,\\
   (h^{-1}-t^{-1})/(h^{-1}-r_0^{-1}) & h<t<r_0,\\
   1 & t\ge r_0 .
  \end{cases}
\]
Then \(B\ge B_0\). For \(g_h(t)=\int_h^{\max(h,t)}z^2|\chi'_h(z)|^2\,dz\), one has \(0\le g_h\le h r_0/(r_0-h)\le2h\). Test the modulus inequality \(-\Delta\rho\le k^2\rho\) with \(g_h(\rho)\mathbf1_{G_h}\) to obtain
\[
           A=\int_{G_h}g'_h(\rho)|\nabla\rho|^2
                \le 2k^2 h\int_{G_h}\rho
                \le 2k^2 h\int_C\rho .                               \tag{5}
\]
All these tests are legitimate for critical \(h\): the positive superlevel is separated from the zero shell walls by continuity, and a function vanishing linearly at \(h\) on its chosen component is approximated by truncating a little above \(h\). Its gradients are bounded by a fixed multiple of \(|\nabla U|\) for fixed \(h\); convergence follows by dominated convergence and the zero-level property for Sobolev gradients. The root is smooth locally on the open component, and its differential is \(m^{-1}d\theta\), bounded by \(|\nabla U|/(mh)\). The same truncation therefore justifies (2)–(3) and zero extension for \(\chi_h\rho f(\psi)\). Equations (3) and (5) at the positive level (1) contradict the assumed spectral budget. A loop exists by the covering-space criterion; connected open components in Euclidean space are path connected.

The profile above minimizes \(\int_h^{r_0} t^2|\chi'(t)|^2dt\) among absolutely continuous scalar cutoffs with endpoint values zero and one. Cauchy–Schwarz with weights \(t^2,t^{-2}\) proves the minimum is \((h^{-1}-r_0^{-1})^{-1}\). A logarithmic profile using only the full Dirichlet energy would give an exponentially small detectable amplitude. The modulus equation makes the bound inverse-linear in the physical \(L^1\) mass.

**A test in a native continuation region.** Suppose a closed superlevel component \(G_h\) can itself be enclosed by a certified continuation region off the rival, with all of its relative exits at \(\rho=h\), and containing the measured \(S\). More explicitly it suffices to know a native component in a precompact continuation chart or connected collection of charts, its closure inside those charts, and access from the true wall along nonzero native values. Every point and its connecting path of values \(>h\) is then free of any matching rival by the first-contact argument. An exit from the native component cannot preserve modulus \(>h\). If its periods are divisible by \(m\), the sharper version of (5) uses only the measured integral \(\int_{G_h}\rho\). When \(2k^2h\int_{G_h}\rho\le(\gamma/(48\pi m))^2B_0\), every proper buried match requires \(N_W^<(k^2)\ge2l+3\), without any prior energy upper bound on the rival. Bounded escaping components or uncertified extensions must not be assumed from a plot of the pressure.

## A resonant annulus where the topological correction is arbitrarily weak

Fix \(m\ge2\) and a sufficiently large integer \(p\) coprime to \(m\). As the inner radius \(a\) in \(a<r<1\) varies, the second radial eigenvalue in angular order \(m\) meets the first radial eigenvalue in angular order \(p\). One can fix a small \(a_0>0\) first and increase \(p\), since the \(p^2/r^2\) term bounds the latter from below by \(p^2\). At \(a\uparrow1\), conjugation of the radial operator by \(\sqrt r\) gives the potential \((j^2-1/4)/r^2\). For each of these two fixed orders the potential stays bounded in the thin annulus. The first and second radial eigenvalues consequently grow as \(\pi^2/(1-a)^2+O(1)\) and \(4\pi^2/(1-a)^2+O(1)\), respectively. Continuity on smooth annuli gives a crossing at one fixed \(a\).

Let \(R_{m,2}\) and \(R_{p,1}>0\) be its real radial modes at that common \(k^2\). At that fixed geometry set
\[
 U_\varepsilon(r,\theta)=R_{m,2}(r)e^{im\theta}
                         +\varepsilon R_{p,1}(r)e^{ip\theta}.
\]
The outer conormal stays nonzero of degree \(m\) at all sufficiently small positive \(\varepsilon\), since \(R'_{m,2}(1)\ne0\). A fixed outer collar band retains a fixed lower amplitude and angular-energy margin. At the unique interior radial zero \(r_*\) of \(R_{m,2}\), the entire circle has winding \(p\) and modulus \(\varepsilon R_{p,1}(r_*)\). Yet every loop above level \(2\varepsilon\|R_{p,1}\|_\infty\) has winding divisible by \(m\): on that loop the first term dominates the perturbation, and the straight-line homotopy to \(R_{m,2}e^{im\theta}\) stays nonzero. The phase is already nondivisible in the component of the collar for sufficiently small levels. Indeed choose an angular ray along which the two angular factors differ by \(i\); along its segment from the collar to \(r_*\) their moduli add in quadrature and the segment contains no zero. The physical amplitude normalization on the annulus and its eigenvalue are bounded as \(\varepsilon\to0\).

For orders \(m=2,p=9\), an independent tridiagonal finite-difference check at 200, 400 and 800 interior nodes found crossing radii \(0.52301548,\ 0.52300135,\ 0.52299780\), respectively. The corresponding frequencies were \(13.43701417,\ 13.43703197,\ 13.43703645\). These approximations illustrate the crossing; the existence argument above supplies the proof. [Reproduce the numerical check](persistent_winding_annulus_check.js)

**What worked.** The phase current controls the error in the angular trial energies on a region where a root can actually be chosen. The modulus equation pays for passing to a positive level rather than to the whole unknown shell. **What failed.** Outer winding alone does not keep a hidden change of phase periods above a fixed measurable amplitude. The exact annular eigenfunctions demonstrate this even for a fixed smooth domain and fixed frequency when the high-mode budget is available. Their incoming waves are not asserted to be single traveling planes, and they do not supply matched scattering obstacles.
