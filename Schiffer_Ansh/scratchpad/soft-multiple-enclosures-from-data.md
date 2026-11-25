# A sound-soft uniqueness certificate from one measured column and several trial balls

This experiment uses the physical three-dimensional normalization \(u^s(r\omega)=e^{ikr}F(\omega)/r+O(r^{-2})\). Neither the true obstacle nor a rival needs to be known to lie in any of the trial balls. The certificate is exact and sufficient. It may be difficult to verify from noisy data.

## Experiment 1. Split the measured columns about trial centers

Choose a finite list of centers \(c_i\), radii \(0<R_i\le T_i\), and assume the closed \(B_{T_i}(c_i)\) are disjoint. Look for coefficients \(b^i_{\ell m}\) satisfying the identity on the observation sphere
\[
 F(\omega)=\frac1k\sum_i e^{-ik\omega\cdot c_i}
         \sum_{\ell,m}(-i)^{\ell+1}b^i_{\ell m}Y_{\ell m}(\omega).
\]
For an orthonormal spherical harmonic basis write
\[
    M_i=\sum_{\ell\ge0}\sqrt{\frac{2\ell+1}{4\pi}}\,
         |h_\ell^{(1)}(kR_i)|\left(\sum_m|b^i_{\ell m}|^2\right)^{1/2}.
\]
Suppose all these numbers are finite and
\[
 \max_i\left\{\frac{M_iR_i}{T_i}
       +2\sum_{j\ne i}\frac{M_jR_j}{|c_i-c_j|}\right\}<1,\qquad
 kT_i<j_{3/2,1}=4.493409\ldots\ \text{for every }i.
\]
Then \(F\) has **at most one** admissible sound-soft generator. If \(F\) is known to be physical, this determines uniqueness without an enclosure assumption on any possible generator. The threshold \(4.493409\ldots\) is the common-ball second Dirichlet eigenvalue threshold, applied separately in each discovered room.

Indeed set \(r_i=|x-c_i|\) and form \(w_i=\sum b^i_{\ell m}h_\ell^{(1)}(kr_i)Y_{\ell m}((x-c_i)/r_i)\). For real positive \(z\), \(z^2|h_\ell^{(1)}(z)|^2\) is a polynomial in \(z^{-2}\) with nonnegative coefficients, by the [spherical Hankel recurrence](one_sided_small.md). The addition formula on \(S^2\) and Cauchy–Schwarz therefore give \(|w_i(x)|\le M_i R_i/r_i\) when \(r_i\ge R_i\). The series converges uniformly there and smoothly on strictly larger exteriors by interior elliptic estimates; it gives an outgoing solution with the claimed far coefficient, for instance by angular projection on any strictly larger sphere. Choosing a nearest center proves \(|\sum_iw_i(x)|<1\) outside the inflated balls. The constructed field \(I+\sum_iw_i\) is nonzero throughout their connected exterior. By Rellich it equals the physical field of any generator near infinity. Follow a path through that exterior to any proposed first generator wall; agreement continues up to this point and contradicts its zero trace. Thus **every** generator is inside the union of trial rooms. The exterior of the rooms belongs to their unbounded common exterior \(G\).

For unequal generators some connected discrepancy inside one of the rooms supports both independent real phases at eigenvalue \(k^2\). Zero extensions give a two-dimensional min–max test space in that ball, whence \(k^2\ge\lambda_2(B_{T_i})\). This is precisely the contradiction used above. [Discrepancy eigenspace proof](finitely-many.md)

**What worked.** The enclosure is certified by the data decomposition and persistence of nonzero paths. A single large ball enclosing the full array may have many eigenvalues below \(k^2\). **Limit.** Solving the coefficient identity with a weighted tail bound is an infinite-dimensional data condition; a truncated angular fit without a tail estimate is insufficient.

## Experiment 2. Is the admissible decomposition itself ambiguous?

At fixed disjoint \(B_{R_i}\) there is at most one such tuple of outgoing exterior fields. Subtract two tuples. Rellich makes their sum zero outside the union, a connected open set. In a neighborhood of the closed \(i\)-th ball, all the other fields are regular Helmholtz solutions. Their negative extends the \(i\)-th field through its whole ball, since the sum vanishes on an outside collar. This produces an entire outgoing Helmholtz solution, hence zero. Angular projections give zero for every difference coefficient. This argument proves uniqueness of the trial decomposition, without an assertion of stable recovery.

The modulus test can be replaced by any certified nonvanishing estimate for \(I+\sum_iw_i\) on the exterior of the inflated balls. Only the component connected to infinity is used. For example a lower bound on \(\Re(\overline I(I+\sum_iw_i))\) can certify an exterior where the separate absolute-value bounds are too large. Finite source moments without bounds on the remaining modes do not establish such an estimate.

**What worked.** Distinct source rooms are separated, which permits analytic continuation of a single outgoing contribution by means of all the others. **Limit.** The proof does not give a uniform condition number for analytic continuation.
