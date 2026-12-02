# Local separation in angle and frequency for a matching pair of any size

Fix two distinct planar sound-soft solids that give the same full complex column at \((k,\theta)\), \(k>0\), for one traveling plane. Write \(F(\kappa,t)\) for the difference of their full far fields, in \(L^2(S^1;\mathbb C)\). Let \(q\) be the least positive integer with \(\partial_t^q F(k,\theta)\ne0\). It is finite by the angular discrepancy argument. There are positive pair-dependent constants \(c,C,\epsilon\) such that
\[
 c\bigl(|s|+|t|^q\bigr)\ \le\
 \|F(k+s,\theta+t)\|\ \le\ C\bigl(|s|+|t|^q\bigr)
 \quad (|s|+|t|<\epsilon).
 \tag{1}
\]
In particular retuning the frequency cannot cancel even a higher-order angular separation. The first nonzero angular derivative and the frequency derivative are linearly independent **over \(\mathbb C\)**. The simple-angle estimate through native radius \(2.367/k\) already follows from the earlier five-mode certificate. [Simple agreement and finite angular order](228-simple-agreement.md) · [Frequency-crossing proof](../frequency-crossing.md)

Choose a fixed connected bounded discrepancy \(C_0\) in the exterior of one candidate behind the unbounded joint exterior. The matching total \(U\) in \(C_0\) is a nonzero Dirichlet eigenfunction. Suppose \(\alpha F_\kappa+\beta\partial_t^qF=0\). The corresponding linear combination \(W=\alpha\partial_k U+\beta\partial_\theta^q U\) for each candidate has the same value on the unbounded common exterior as its partner. Indeed the undifferentiated scattered difference vanishes there; its frequency derivative is outgoing outside a reporting circle, since differentiating that zero difference cancels the derivative of the common outgoing phase. Angular differentiation preserves outgoing radiation. Rellich and continuation apply to the combined difference. The physical walls are independent of both parameters. Thus \(W|_{C_0}\in H^1_0(C_0)\) by the same agreement and Dirichlet truncation as for \(U\). In \(C_0\),
\[
                  (-\Delta-k^2)W=2k\alpha U .
\]
Test against \(\overline U\) using the Dirichlet eigenfunction equation to obtain \(2k\alpha\int_{C_0}|U|^2=0\). Hence \(\alpha=0\), and \(\beta=0\) by the choice of \(q\). This identifies two independent vectors even when all \(q-1\) previous angular derivatives vanish.

Analytic dependence of the scattering operator on the two real parameters at positive frequency gives, in the far-field norm,
\[
 F(k+s,\theta+t)=s F_\kappa+\frac{t^q}{q!}\partial_t^qF
                   +O(|s|^2+|st|+|t|^{q+1}).
\]
The finite-dimensional linear map on the two leading coefficients is bounded below by independence. The remainder is \(o(|s|+|t|^q)\), proving (1). In particular two bounded linear scalar observations, chosen for this pair as the duals of the two leading vectors on their complex span, already give the same local rate. A predetermined scalar receiver can annihilate a leading vector.

## An area bound on the angular exponent and on coincidences

Let \(H_F\) be the hidden set for the original datum. For just this one direction there is the stronger estimate
\[
                    3q<\frac{k^2 |H_F|}{4\pi}.
 \tag{2}
\]
In fact \(q\) complex matching angular jets have all \(2q\) real quadratures independent. A real relation continued to infinity has a finite sum of the distinct signed incident frequencies \(kd,-kd\) with polynomial coefficients plus a decaying remainder. Along generic rays successively removing the largest polynomial degree by mean-square averaging kills every coefficient. The planar high-vanishing-order argument gives at least \(q\) strictly lower eigenvalues on \(C_0\). In detail, \(2q\) real modes permit canceling the \(2q-1\) Fourier–Bessel coefficients through order \(q-1\) at one interior point. The resulting alternating sectors give at least \(q+1\) nodal domains and hence at least \(q\) lower modes. The resulting \(3q\) trials extend by zero to the single simply connected component of \(\operatorname{int} H_F\) containing \(C_0\). Apply the strict planar Dirichlet Pólya theorem there. The nodal count and the simple connectivity argument are given in the earlier proofs. [Planar nodal-domain estimate](../planar-prescribed-wave-index.md) · [Hidden components and the Tang–Wang preprint](225-hidden-area.md)

More generally, at the same frequency let \(Q\) be the sum of the angular orders at all common directions. Let \(s_0\) be the real dimension of the space of complex combinations of matching incident jets that are purely imaginary everywhere and have zero scattered far field. At least \(2Q-s_0\) independent real threshold modes live in \(C_0\), and at least \(s_0\) live on any one open material component \(D_0\) of the owning solid, disjoint from \(C_0\). Indeed any vanishing real combination in \(C_0\) continues to the full owning exterior. Its real incident part decays at infinity, hence vanishes identically by the same ray argument after grouping equal signed frequencies. The resulting purely imaginary scattered combination is outgoing and therefore zero, so the purely imaginary incident combination itself vanishes on both walls. Distinct coefficient vectors give distinct complex incident combinations by independence of the *oriented* jets. Conversely each such transparent purely imaginary combination gives a real relation on \(C_0\). This is the earlier prescribed-wave rank decomposition applied to jets of all matching orders. [Material and discrepancy rank decomposition](../planar-prescribed-wave-index.md)

Counting the lower modes on each of \(C_0,D_0\) gives
\[
    3Q-\mathbf1_{\{s_0\ {\rm odd}\}}
       <\frac{k^2 |H_F|}{4\pi}.
\]
Both sets lie in components of \(\operatorname{int}H_F\). If the two components agree, combine the disjoint trial spaces there; otherwise add their separate counts. The same reasoning across distinct frequencies \(0<\kappa\le K\) gives \(2\sum_\kappa Q_\kappa<K^2|H_F|/(4\pi)\) using only the threshold eigenspaces, since different frequencies are orthogonal in each fixed domain. The area and the two fixed domains still come from the original pair and datum. The lower modes from different frequencies can overlap and have only been charged at a single frequency. All these area constants use Theorem 1.2 of the October 2026 Tang–Wang preprint.
