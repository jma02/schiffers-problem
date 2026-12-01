# A bound for inclusion chains even when each rival chooses its own plane

Fix a bounded sound-soft solid \(K\) with one-sided \(C^2\) wall and connected exterior, and a positive wavenumber \(k\) in dimension \(n\ge2\). Let \(\mathcal R(K,k)\) consist of all distinct-from-\(K\) solids of the same class whose full complex far field agrees with \(K\)'s for **at least one** incident plane at this frequency. The direction and measured pattern may vary with the solid. There is a ball \(B\) depending only on \(K,k\) such that, with \(M=N_B^{<}(k^2)\),

* Every chain of strict set inclusions in \(\mathcal R(K,k)\) has at most \(M\) members. Successive solids may touch or share whole components. Along such a chain the sum of the dimensions of the distributional coincidence spaces is at most \(2M\), and their joint linear span has dimension at most \(M\).
* If successive solids are compactly contained in one another's interiors, then
  \[
      \sum_{D\text{ in chain}}\dim\ker_{\mathcal D'}(S_K-S_D)\ \le M .
      \tag{1}
  \]
  In particular the chain has at most \(\lfloor M/2\rfloor\) members. The summand is at least twice the number of unoriented axes on which this particular pair matches a traveling plane.

The comparison is among the rivals. Any of them may cross the true wall. A previous comparison for moving directions counted ordered rooms strictly enclosing the true obstacle or strictly buried in it. Here the two unbounded common exteriors decide what to count when the solids cross or share material. [Previously treated moving rooms](../../Schiffer_Ansh/scratchpad/soft-moving-incidence-nested-walls.md) · [Fixed-incidence finite-list theorem](../../finite_list_short.tex)

## A common ball and the cost of adding new fluid

For the fixed \(K\), the scattered fields decay uniformly over incident and observation directions. For example, the Cauchy data of the family on a reporting sphere are uniformly bounded by continuous dependence on the incidence on a compact sphere. The outgoing representation then gives uniform decay. Choose a ball \(B_0\) containing \(K\) with \(|w_K(x,e)|<1\) for every \(x\notin B_0\) and \(e\). No rival can reach outside \(\overline B_0\). At a point of its closure farthest from the origin, the outer radial ray would lie in the unbounded common exterior and equality along the ray would force a zero of \(U_K\), contradicting unit incident amplitude. Take a larger concentric ball \(B\) with a spare annulus.

For a rival \(D\) write \(E_D=\mathbb R^n\setminus D\) (all solids here are closed) and \(G_D\) for the unbounded component of \(E_K\cap E_D\). Define two bounded open sets
\[
    U_D=E_K\setminus\overline{G_D},\qquad
    V_D=E_D\setminus\overline{G_D}.
\]
On **every** component of either nonempty set, the common incident space \(\ker_{\mathcal D'}(S_K-S_D)\) injects into the Dirichlet eigenspace at \(k^2\). Restrict the total native to that side. It is zero on the entire frontier by the two wall conditions and equality from \(G_D\). Zero-value truncation puts it in \(H^1_0\) even on an irregular frontier. A zero restriction would continue throughout the connected native exterior and make an entire incident field outgoing, forcing the input to be zero. A traveling atom and its time reverse have singular parts at opposite points; choosing one matching orientation per axis makes all these inputs independent by their singular parts. Write \(m_D\ge2\) for the dimension of this common space. [Restriction and reversal](22-relative-angular-cost.md)

Here is the spectral comparison used below. If two bounded open sets satisfy \(X\subset Y\) and a component \(C\) of \(Y\) contains an open ball disjoint from \(\overline X\), then
\[
 N_C^{<}(k^2)\ \ge\ N_{X\cap C}^{\le}(k^2).
\]
Indeed extend the low eigenspace of \(X\cap C\) by zero into \(C\) and project it onto the modes strictly below \(k^2\) on \(C\). A nonzero vector in the kernel of this projection would have Rayleigh quotient both at most and at least \(k^2\), hence be a \(k^2\)-eigenfunction on \(C\) vanishing on the open ball. Unique continuation gives the contradiction. Adding the threshold modes on \(C\) and using ordinary domain monotonicity on the other components gives
\[
 N_Y^{\le}(k^2)-N_X^{\le}(k^2)\ \ge\
 \dim\ker(-\Delta_C^D-k^2).
 \tag{2}
\]
The counts split over components because each component of \(X\) is contained in one of \(Y\). Compact Dirichlet embedding holds by zero extension into a ball.

## Two integers order every chain

Put \(p_D=N_{U_D}^{\le}(k^2)\) and \(q_D=N_{V_D}^{\le}(k^2)\), taking zero on the empty set. Both are at most \(M\) by the spare-annulus comparison. If \(D\subsetneq D'\), then \(G_{D'}\subseteq G_D\) and \(U_D\subseteq U_{D'}\).

* If \(G_{D'}\ne G_D\), there is an open ball in \(G_D\setminus\overline{G_{D'}}\). In fact each common exterior is the interior of its closure. The native exteriors are regular open, and a small connected ball in their intersection meeting the chosen component belongs to it. The ball lies in \(U_{D'}\) and misses \(\overline{U_D}\), so \(p_{D'}\ge p_D+m_{D'}\) by (2).
* If \(G_{D'}=G_D\), then \(p_{D'}=p_D\) and \(V_{D'}\subset V_D\). Regular closedness gives an open ball in \(\operatorname{int}D'\setminus D\). A smaller ball there lies in \(V_D\) and misses \(\overline{V_{D'}}\). Thus \(q_D\ge q_{D'}+m_D\).

The first integer increases by at least two whenever it changes. Across each constant stretch the second drops by at least two at each step. Both integers lie between zero and \(M\). This counting argument on its own gives \((1+\lfloor M/2\rfloor)^2\). The linear bound uses the fields as well as the two integers.

## One spectral budget for compact nesting

The rivals contained in \(K\) form an initial segment of the chain. They all have \(G_D=E_K\) and \(V_D=\operatorname{int}K\setminus D\). The latter set is nonempty since \(D\ne K\). Telescope the second comparison through the segment. At its final member even one component contributes \(m_D\) threshold modes, hence the sum of the common-space dimensions over this segment is at most \(N_{\operatorname{int}K}^{\le}(k^2)\). This argument for the contained segment also permits ordinary strict inclusions.

Each other rival protrudes outside \(K\) and has \(U_D\ne\varnothing\). If \(D\subset\operatorname{int} D'\) and \(D\) protrudes, then \(G_{D'}\ne G_D\). To see this, start inside \(U_D\) and follow a path in connected \(E_K\) to \(G_D\). At the first exit from its \(U_D\)-component the point belongs to \(E_K\cap\partial G_D\), hence to \(\partial D\). Arbitrarily close points in \(G_D\) are inside \(\operatorname{int}D'\). They cannot belong to \(G_{D'}\). Thus the first comparison charges \(m_{D'}\) at every subsequent protruding step. The initial protruder already has at least \(m_D\) modes in \(U_D\). All its successors' \(U\)'s lie in \(B_0\setminus K\) (enlarge \(B_0\) slightly first if necessary). Therefore the sum over the protruding segment is at most \(N_{B_0\setminus K}^{\le}(k^2)\).

The two budgets add in disjoint open subsets of \(B_0\). Their low-mode spaces, extended by zero, have total dimension at most \(N_B^{<}(k^2)\) by projection and continuation on the spare annulus. This proves (1). The same linear estimate holds without compact nesting whenever each consecutive pair of protruders has different unbounded common exteriors.

## Repeated common exteriors and cancellation of the incident waves

For any finite chain \(D_1\subsetneq\cdots\subsetneq D_s\), let \(W_j=\ker_{\mathcal D'}(S_{D_j}-S_K)\) and \(W=W_1+\cdots+W_s\). First, \(\dim W\le M\). Indeed, for a consecutive block of protruding rivals with the same \(G\), the **whole span** of their \(W_j\)'s restricts injectively, using the fields native to \(K\), to the eigenspace on each component of \(U=E_K\setminus\bar G\). Each summand has zero boundary values on that same component, even if its plane fails to match the other rivals. Continuation proves injectivity on the sum. The first block costs at least its span dimension in \(N_U^{\le}\); each next block has a strictly larger \(U\) and (2) charges the new block's span dimension. The sum of these block dimensions is at most \(N_{B_0\setminus K}^{\le}\). For the initial contained segment the previous argument already counts all its \(m_{D_j}\) in \(N_{\operatorname{int}K}^{\le}\). Adding gives the assertion for \(W\). In particular there are at most \(\lfloor M/2\rfloor\) distinct returning axes anywhere on even a touching chain, by independence of atoms and their reversals for the native obstacle \(K\).

It remains to count repetitions across the individual spaces \(W_j\). For \(g_j\in W_j\), let \(u_j\) and \(v_j\) be its native total for \(D_j\) and \(K\), respectively, each extended by zero through its own solid. They belong to \(H^1(B)\) and have the same Cauchy data near \(\partial B\). Write
\[
 a(u,v)=\int_B(\nabla u\cdot\nabla\bar v-k^2u\bar v).
\]
For **every** \(i,j\), \(a(u_i,u_j)=a(v_i,v_j)\). When \(i\le j\), the trace of \(u_j\) vanishes on \(\partial D_i\) since \(D_i\subseteq D_j\). Integration by parts using the equation for \(u_i\) therefore gives exactly the outer boundary pairing of \(\partial_\nu u_i\) with \(u_j\). For \(v_i,v_j\) the same operation in the fixed exterior of \(K\) gives the very same pairing. The form is Hermitian, which supplies the other order of indices. Only one total in each pairing needs to satisfy its equation on the larger fluid region.

Consider the kernel of the summation map \(\bigoplus_j W_j\to W\). For each tuple in this kernel set \(u=\sum_j u_j\). The reference totals sum to zero by linearity, so \(a(u,u)=0\) by the preceding identity. Also \(u\) vanishes outside \(D_s\): on \(E_{D_s}\) its incident waves sum to zero, its scattered far field is \(F_K\sum_j g_j=0\), and this exterior is connected. All terms already vanish in \(D_1\). Continuity, the zero boundary values and signed truncation show \(u\in H^1_0(\mathcal L)\), \(\mathcal L=\operatorname{int}D_s\setminus D_1\), allowing contacts. The map from these tuples to \(u\) is injective. If \(g_i\) is the earliest nonzero input, then \(i<s\) and on an open ball in \(\operatorname{int}D_{i+1}\setminus D_i\) all later totals vanish. There \(u=u_i\), which cannot vanish identically by native continuation and uniqueness of the incident part.

Min–max on \(\mathcal L\) now gives the sharper estimate
\[
       \sum_{j=1}^s \dim W_j
       \ \le\ \dim W + N_{\mathcal L}^{\le}(k^2)
       \ \le\ M+N_{\mathcal L}^{\le}(k^2)\ \le\ 2M .
       \tag{3}
\]
For a singleton take the layer to be empty. The second term counts only the region between the smallest and largest rivals, even for a chain crossing \(K\). Every individual \(W_j\) has dimension at least two. Thus \(s\le M\), and if \(k^2\) lies below the layer's first eigenvalue then \(s\le\lfloor M/2\rfloor\). Since any finite subchain satisfies the same global bound, it applies to an arbitrary totally ordered subfamily.

When \(K\) is comparable with every member, insert \(K\) at its position in the chain and give it input \(-\sum_jg_j\). The outer-trace calculation and earliest-index argument now apply to *all* tuples of rival inputs, since the added input enforces zero sum. Consequently \(\sum_j\dim W_j\le N_{\mathcal L'}^\le(k^2)\le M\), where \(\mathcal L'\) is the layer between the extremes of this augmented chain. This applies also when successive walls touch or share components.

As a numerical check of the cancellation step, take \(k=1\), \(K\) a disk of radius \(0.45\), and four concentric test disks with radii \(3.970325834,\ 5.139654006,\ 7.152029348,\ 8.421097844\) (rounded). The first and third return the angular orders \(\pm1\) to \(K\), and the second and fourth return \(\pm2\). For each repeated order the native-field difference is supported between the corresponding pair of radii. Direct quadrature of its shifted energy gives absolute residual below \(2\times10^{-15}\); different orders are orthogonal. These are true smooth angular inputs. The disks are distinguishable with a traveling plane. The same script checks the signed wall derivative on the returning order against the Hankel Wronskian. [Reproduce both checks](27-disk-check.py)

For a fixed incident wave the finite-list theorem already controls incomparable rivals. The conclusion here applies to the union over *all* directions and shows that an infinite such union would have to contain an infinite pairwise-incomparable family. Indeed a bounded-height partially ordered set is partitioned into finitely many antichains by the maximum chain length ending at each member.

For example, in any proposed class with at most \(w<\infty\) mutually incomparable solids, at most \(wM\) rivals altogether can match a fixed \(K\) at even one direction. The finite rival set is the union of at most \(w\) chains by the finite chain decomposition theorem, so the number of exceptional unoriented axes is at most \(w\lfloor M/2\rfloor\). For one ordered prior this needs no chain decomposition theorem. All incident orientations off these finitely many axes identify this particular \(K\) against the entire prior. Which axes are exceptional can depend on \(K\). For the unrestricted obstacle class the bound does not exclude even one distinct rival at the original prescribed direction.
