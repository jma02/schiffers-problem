# Scattered-field energy required by a single-wave ambiguity

The original mean-energy estimate below also leads to a bound at every subunit intensity threshold. In particular every bounded chamber \(C\) satisfies \(\int_C (|w|^2-1/2)_+>|C|/72\). These estimates can be applied to all chambers on a comparison path through one matching candidate. [All thresholds and list bound](uniform-excess-at-every-subunit-intensity.md) · [Half-intensity estimate](a-universal-half-intensity-gap-for-one-wave.md)

Fix \(k>0\), a unit direction \(d\), and \(p(x)=e^{ikd\cdot x}\). Write \(U_K=p+w_K\) in the connected exterior \(E_K\) of a planar or higher-dimensional sound-soft solid \(K\). Suppose \(C\subset E_K\) is a nonempty bounded connected region on which the physical total belongs to \(H^1_0(C)\). This includes a discrepancy cut off by a second obstacle with the same column and each bounded component of the nonzero set of \(U_K\). Then
\[
                 \int_C |w_K|^2>\tfrac12|C|.
\]
This lower bound on the physical scattered field is independent of diameter, shape, incidence direction and frequency. It applies separately to disjoint chambers. It uses an ordinary forward solution for a specified candidate. The same far field can correspond to different continuations in fluid trapped between candidates. [Variational discrepancy and traces for regular closed solids](finite-waves-for-arbitrary-regular-closed-solids.md)

## A plane wave and one Dirichlet eigenspace

Let \(u\in H^1_0(C;\mathbb C)\) be any nonzero Dirichlet eigenfunction at \(k^2\). The integrated current \(\int_C\operatorname{Im}(\overline u\,\partial_d u)\) vanishes. Indeed, use \((d\cdot x)u\) as a test in the weak eigenfunction identity and take the imaginary part. Also \(\operatorname{Re}\int_C\overline u\,\partial_d u=0\) by integration by parts. Thus \(u\) is orthogonal to \(v=-i\partial_d u/k\) in \(L^2(C)\). We use the inner product linear in its first entry. Since the trace of \(u\) is zero and \(-i\partial_d p=kp\), one has \(\langle v,p\rangle=\langle u,p\rangle\). Write
\[
        r=\frac{\|\partial_d u\|_2^2}{k^2\|u\|_2^2}.
\]
Here \(0<r<1\). Vanishing of the first derivative, or of all transverse derivatives, would force a nonzero zero-extended \(H^1\) function of bounded support to be constant along a whole line. The upper bound uses \(\|\nabla u\|_2^2=k^2\|u\|_2^2\) and dimension at least two.

Bessel's inequality for the orthogonal pair \(u,v\) gives
\[
    \frac{|\langle u,p\rangle|^2}{\|u\|_2^2}
       \le |C|\frac{r}{1+r}.
\]
Consequently even the best complex multiple of \(u\) differs from \(p\) in squared \(L^2(C)\) norm by at least \(|C|/(1+r)\). Applying this to \(u=U_K|_C\) proves the claim. The transverse energy can give a larger cost. If \(C\) lies in a slab of width \(W\) normal to any unit \(e\perp d\), the Dirichlet Poincaré inequality along \(e\) gives \(r\le1-\pi^2/(kW)^2\). The lower bound becomes \(|C|/[2-\pi^2/(kW)^2]\) whenever such a chamber exists. The integral cancellation used here also has a directional slice version. [Directional-current identity](../Schiffer_Ansh/scratchpad/chamber-directional-current.md)

## A finite bound without a reporting radius

Put \(v_k=\omega_n(j_{n/2-1,1}/k)^n\), the volume of a first-resonant ball, and choose \(0<\tau<1/2\). For a specified candidate compute
\[
                B_\tau(K)=\int_{E_K} (|w_K|^2-\tau)_+\,dx .
\]
Outgoing decay confines the integrand to a bounded set, and the variational field is locally square integrable. Each bounded chamber costs strictly more than \((1/2-\tau)|C|\) in this integral. Its volume is at least \(2v_k\). In fact the two real quadratures of the traveling-wave total are linearly independent there by continuation to infinity. The connected chamber has simple ground state, so every real eigenfunction at the measurement energy changes sign. Two nodal domains have volumes at least \(v_k\) by Faber–Krahn and variational nodal restriction. [Nodal restrictions on irregular chambers](few-prescribed-waves-for-planar-regular-closed-solids.md)

In particular, if \(B_\tau(K)\le(1-2\tau)v_k\), every matching regular closed rival is contained in \(K\). Otherwise some material ball of the rival in \(E_K\) would give a discrepancy of the type just excluded. If in addition every component of \(\operatorname{int}K\) has third Dirichlet eigenvalue strictly above \(k^2\), the same single column identifies \(K\) against every such rival. Indeed a strictly smaller rival would have a discrepancy in a single material component of \(K\), with two threshold eigenfunctions and a strictly lower one. One may interpret the third eigenvalue as \(+\infty\) if the variational space has fewer than three modes. Exact component containment here follows from regular closedness, openness of the discrepancy, and connectedness of \(E_K\). In this nested case the unbounded common exterior is \(E_K\), so the discrepancy is contained in \(\operatorname{int}K\).

More generally \(b\) disjoint bounded nonzero chambers of a candidate cost \(B_\tau(K)>b(1-2\tau)v_k\) for \(b>0\). For a list of \(L\) connected \(C^2\) candidates matching one column, sort the \(B_\tau\)'s in increasing order. The entry in position \(j\ge2\) must exceed \((j-1)(1-2\tau)v_k\). Apply the connected-list ordering to the \(j\) smallest entries: one of those candidates has at least \(j-1\) disjoint bounded nonzero chambers of its own field. This gives a forward-solution test of the list at its original \(k,d\), even if the spatial diameter is arbitrarily large. [Ordering of connected candidates](finite-list-two-counts.md)
