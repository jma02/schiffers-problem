# A signed one-wave test for the length of the list

Let \(W\Subset\mathbb R^n\), \(n\ge2\), be a bounded connected \(C^2\) enclosure with connected exterior. Fix an incident direction \(d\), write \(F\) for its measured column at \(k\), and calculate the column \(F_W\) for the solid \(\bar W\) at the same incident direction and frequency. Set \(f=F-F_W\). In the paper's outgoing convention let \(\gamma_{n,k}\) be the far-field coefficient of the fundamental solution of \(-\Delta-k^2\) with a unit point source at the origin. Use ordinary surface measure on the observation sphere. Form the complex number
\[
  Z=\frac{f(d)}{\gamma_{n,k}}
       -2ik\int_{S^{n-1}}\overline{F_W(\omega)}f(\omega)\,d\omega.       \tag{1}
\]
This uses the forward receiver and one weighted average of the same measured column.

**List bound.** For each \(s\ge1\) there is \(\epsilon(W,s)>0\), uniform over incident directions, with the following property. If \(k^2\le\lambda_{3s}(W)+\epsilon(W,s)\), \(f\ne0\) and \(\Re Z\le0\), at most \(2^{s-1}\) matching solids are contained in \(\bar W\). For \(s=1\) this gives uniqueness in that enclosure. If \(W\) encloses the whole fiber, for example by the measured exterior-chamber certificate, the conclusion applies to the unrestricted list. The permissible frequency margin has no dependence on the size of \(f\). The earlier limiting result at the third eigenvalue used a positive lower bound on its norm. [Earlier limit, §4](../../Schiffer_Ansh/scratchpad/soft-ball-threshold-explicit.md) · [Data enclosure](../../finite_list_short.tex)

## The work measured by (1)

Take any finite family of matching solids in \(\bar W\). Its filled union \(P\) is the complement of the unbounded connected component of their common exterior. Then \(P\subset\bar W\), since the exterior of \(\bar W\) is connected. The common field there is the variational Dirichlet solution for \(P\). At every frontier point one native wall gives zero trace. Localizing and truncating its positive and negative real or imaginary levels gives the trace claim even at intersections of walls. Uniqueness and continuation from infinity identify the column of \(P\) with \(F\). Set \(m=|W\setminus P|\) and extend the fields of \(P\) and \(\bar W\) by zero through their respective materials. In a fixed reporting ball \(B\Supset\!\Supset\bar W\) put \(v=U_P-U_W^0\). Write \(q_d=\partial_{\nu_W}U_W(\cdot,d)\) on \(\Gamma=\partial W\), with normal into the fluid. The outgoing truncated-ball form satisfies
\[
 a_k(v,z)=\int_\Gamma q_d\bar z\,dS,\qquad
 V_P=\{z\in H^1(B):\tilde z=0\text{ quasi-everywhere on }P\}.
\]
Indeed integration by parts against the zero-extended \(U_W^0\) gives an inner boundary term with normal \(-\nu_W\), while the two fields have identical incident forcing. On the exterior of \(\bar W\), Green's identity for \(\overline{U_W}\) and the outgoing difference \(v\) gives
\[
       Z=\int_\Gamma \overline{q_d}\,v\,dS
        =\overline{a_k(v,v)},\qquad \Im Z=k\|f\|_2^2.                 \tag{2}
\]
In the first identity the incident-plane term in the outer Wronskian is \(-f(d)/\gamma_{n,k}\) by the outgoing Green representation. The scattered term is \(2ik\int\overline{F_W}f\). The second identity uses the outward radiation flux on the reporting sphere. In particular (1) requires neither inward continuation to a hypothetical wall nor additional illuminations. This is a finite-change counterpart of the signed shape derivative for smooth one-sided wall motions. [Shape derivative and the angular pairing](26-signed-wall-motion.md)

For all sufficiently small \(m\), uniformly on a compact positive frequency band,
\[
        \Re Z\ \ge\ c\|v\|_{H^1(B)}^2,\qquad
        \|f\|_{C^0}^2\ \le\ C m\,\Re Z .                              \tag{3}
\]
For the first estimate normalize any supposed countersequence by its nonzero \(H^1(B)\) norm. With \(m\to0\), compactness in \(L^2(B)\) implies that each weak limit vanishes in \(W\) and has zero trace on \(\Gamma\). The normalized differences satisfy the homogeneous outgoing equation exterior to \(\bar W\); fixed exterior tests and continuity in \(k\) give the same equation and outgoing condition for the weak limit. Exterior uniqueness makes it zero. The reporting-ball Gårding estimate then bounds the real part of the normalized form below by a positive constant, since its compact error tends to zero. This works for arbitrary wall loads and after division by arbitrarily small norms. For the second inequality the exterior Dirichlet representation gives \(f(\omega)=\gamma_{n,k}\int_\Gamma q_{-\omega}v\,dS\). The reference conormals are uniformly bounded. The \(W^{1,1}\) trace inequality on \(W\) and zero extension on \(P\) give \(\int_\Gamma|v|\le C\sqrt m\|v\|_{H^1(B)}\), since both \(v\) and its weak gradient vanish almost everywhere on \(P\). This proves (3). [Uniform direct estimates on the filled union](110-common-limit.md)

## Why a long list forces small missing volume

If the family has more than \(2^{s-1}\) members, the binary comparison proof gives \(s\) disjoint chambers of a single native candidate all lying in the *initial* filled union \(P\). For an edge where the common exterior grows, the chamber is in the difference of the two exteriors and misses the initial common exterior. For an edge with fixed exterior, it is inside a component of terminal material and hence inside \(P\). Each chamber carries a strictly lower ground state and two independent Dirichlet eigenfunctions at \(k^2\). Their zero extensions give a trial space of dimension \(3s\) in \(H^1_0(W)\), vanishing outside \(P\), with Rayleigh quotients at most \(k^2\). [One candidate carrying the chambers](../one-candidate-carries-a-finite-list-path.md)

Write \(\mu=\lambda_{3s}(W)\), \(E=\ker(-\Delta_W^D-\mu)\), and \(\mu_+\) for the next distinct eigenvalue. For \(0\le b\le|W|\) let \(\beta_E(b)\) be the least possible squared \(L^2\) mass of a real normalized element of \(E\) on a measurable set of volume at least \(b\). It is positive for \(b>0\) by compactness in \(E\) and interior analyticity. A unit trial vector orthogonal to the lower enclosure modes has squared projection onto \(E\) at most \(1-\beta_E(m)\), since it is supported on \(P\). Spectral expansion therefore gives
\[
                k^2-\mu\ \ge\ (\mu_+-\mu)\beta_E(m).                 \tag{4}
\]
Below \(\mu\) a list this long is already impossible. Approaching \(\mu\) from above, (4) forces \(m\to0\) uniformly in the shapes and direction. Choose the margin so (3) holds. A nonzero \(f\) gives \(v\ne0\) and forces \(\Re Z>0\). This proves the list bound. For positive \(\Re Z\), (3)–(4) give a stronger continuous test: a too-long list requires \(\beta_E(\|f\|_\infty^2/(C\Re Z))\le (k^2-\mu)/(\mu_+-\mu)\) in this band, and an inferred volume greater than \(|W|\) is impossible. [Enclosure spectral projection using missing mass](../material-volume-forces-a-gap-at-the-last-pair.md)

## A measured example

In the plane take the unit disk as \(W\), \(d=(1,0)\) and \(k=j_{1,1}\), so \(k^2=\lambda_3(W)\). Use an actual disk of radius \(0.65\) centered at \((0.343,0)\). Interval evaluation gives \(-0.04377260411930<\Re Z/(2\pi)<-0.04377260411925\). The sign persists under small increases in frequency by continuity. Thus the forbidden sign occurs for actual columns above the threshold. The unit-disk signed test has the explicit uniform band \(k^2\le j_{1,1}^2+10^{-3}\) for arbitrary enclosed rivals. A positive sign is compatible with a unique obstacle. [Computed figure](109-disk-work.pdf) · [Numerical cross-check](109-disk-work.py) · [Certified sign](109-disk-sign.md) · [Explicit frequency margin](114-disk-margin.md)

## If the measured column agrees exactly with the enclosure

Suppose \(F=F_W\) and \(\partial W\) is connected. A different count then applies at **every** frequency. Let \(L'\ge1\) be the number of proper matching solids contained in \(\bar W\), and set \(h=\lceil\log_2 L'\rceil\). Then
\[
           3(h+1)\le N_W^{<}(k^2),\qquad P_{h+1}(W)\le k^2 .           \tag{5}
\]
Here \(P_j(W)\) is the smallest possible maximum third Dirichlet energy over \(j\) disjoint open regions, interpreted as an infimum. Thus with \(b=\lfloor N_W^<(k^2)/3\rfloor\), there is only \(W\) if \(b=0\); for \(b\ge1\) the total number inside \(\bar W\) is at most \(1+2^{b-1}\). The packing test can improve this further. [Joint-zero packing bound](112-chamber-partition.md)

Every proper member is strictly buried by the same-side contact theorem for nested soft walls and connectedness of the reference boundary. Take the filled union \(P\) of all the proper members. The finite list has positive wall clearance, so \(P\Subset W\): the outside of \(W\) and a thin connected inner collar of its boundary belong to the unbounded common exterior. All \(h\) chambers from the tree of the proper members lie in \(P\) by the preceding proof. In the same common exterior start at a nonzero point of the inner collar. Its entire nonzero chamber stays in \(W\setminus P\), since the field vanishes on \(\partial W\). It supplies one more lower ground state and two independent phases, with zero trace by the usual truncation argument. All these trials vanish on the open material of the tree witness, which is contained in one of the proper candidates. Projection to the strictly lower \(W\) modes is therefore injective by unique continuation, proving (5). If inward continuation from the outer wall certifies \(a\) different entrance chambers, all \(a\) are in the common exterior of the proper family and one can replace \(h+1\) by \(h+a\). This makes the earlier mandatory-chamber deduction for an individual rival a count for the whole proper sublist. [Contact and mandatory entrance chambers](100-data-wall.md)

In particular, for each \(s\ge1\) the reference column has at most \(1+2^{s-1}\) enclosed candidates on some band \(k^2\le\lambda_{3s}(W)+\epsilon'\), even at high multiplicity. Indeed \(P_{s+1}(W)>\lambda_{3s}(W)\): if \(\lambda_{3s+3}>\lambda_{3s}\) this follows by min–max; if they coincide, slot \(3s+3\) is at least fourth in the cluster, so note 112 gives the strict gap. Equation (5) now bounds the proper sublist. For \(s=1\) the surviving possibility is the reference together with a single strictly buried rival.

A hypothetical matched outer obstacle and strictly buried rival would have filled union exactly \(\bar W\), for which the comparison field \(v\) and (1) are identically zero. The estimate also leaves open data with the permitted sign or frequencies well above the enclosure threshold. Restrictions on the angular shape of a discrepancy with positive work are available from the same chamber trial space. [Boundary mode test](113-boundary-modes.md)
