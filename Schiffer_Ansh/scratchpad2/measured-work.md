# Counting buried rivals with nodal domains of both measured phases

Let the smooth solid \(\overline W\) with connected boundary give the measured far field of one traveling plane at \(k>0\). Let \(L\ge1\) strictly buried admissible sound-soft solids in \(W\) give that same field. Their filled union is \(P\), and \(C=W\setminus P\) is their connected common shell. The two real quadratures \(u,v\) of the common field belong to \(H^1_0(C)\) and solve the real Dirichlet equation there at \(t=k^2\). They are independent on every open ball by continuation to infinity and the traveling incidence. One may choose their common phase rotation. These are the hypotheses of the buried-sublist test. Comparison with the solid \(\overline W\) itself has zero far-field discrepancy in this case. [Signed enclosure work](https://github.com/jma02/schiffers-problem/blob/09e7ed6/scratchpad/unconditional-round/109-signed-enclosure.md) · [One-phase internal screen](https://github.com/jma02/schiffers-problem/blob/f92a541/scratchpad/unconditional-round/118-entrance.md)

## Two nodal partitions

Choose a partition of the nodal domains of \(u\) into \(p\) nonempty groups, all of one sign within each group. Do the same for \(v\), with \(q\) groups. Write \(a_i\) for \(|u|\) on group \(i\), extended by zero, and \(b_j\) for the corresponding pieces of \(|v|\). Each belongs to \(H^1_0(C)\) by nodal truncation. Write \(Q(f,g)=\int_W(\nabla f\cdot\nabla g-tfg)\) on real functions, and define the \(p\)-by-\(q\) matrix
\[
                    B_{ij}=-Q(a_i,b_j).
\]
Then every entry of \(B\) is nonnegative, and
\[
  3\lceil\log_2 L\rceil+p+q-\operatorname{rank}B
                         \ \le\ N_W^<(t).                              \tag{1}
\]
For \(L=1\), violation excludes a buried obstacle with these partitions. Constant sign labels give left and right null vectors of \(B\) when the coefficients are taken as the original signs of each group. In particular the last contribution in (1) is at least \(\max(p,q)+1\).

For the proof, each family separately has zero form matrix, by the eigenfunction equation on each nodal domain and disjoint support. For nonnegative bounded \(b_j\), test the equation on the group of \(a_i\) by \(b_j\min(1,a_i/\epsilon)\). The additional gradient term is nonnegative and the other terms tend to \(Q(a_i,b_j)\), proving its sign. One can first truncate \(b_j\) and pass in \(H^1\). Reassembling either original eigenfunction gives the two signed null relations. On an open intersection of nodal domains a vanishing combination of pieces is an ordinary constant real relation between \(u,v\), so both coefficients vanish. Every group contains such an intersection by analyticity. Thus all \(p+q\) pieces are independent.

In this basis the form has diagonal blocks zero and off-diagonal blocks \(-B,-B^\mathsf{T}\). Its positive and negative indices are both \(\operatorname{rank}B\), as is seen from singular values. There is therefore a nonpositive space of exactly \(p+q-\operatorname{rank}B\) dimensions inside the span. The comparison tree gives another \(3\lceil\log_2 L\rceil\) nonpositive dimensions, with support inside \(P\) disjoint from the shell trials. All trials vanish on an open ball of the native witness solid. A combination orthogonal to the strictly lower \(W\) eigenspace must therefore be a threshold eigenfunction vanishing on that ball. Unique continuation gives zero, proving (1). [Buried comparison tree](https://github.com/jma02/schiffers-problem/blob/09e7ed6/scratchpad/unconditional-round/109-signed-enclosure.md) · [Variational counting with nodal restrictions](https://ems.press/journals/dm/articles/8965099)

## What the measured continuation has to certify

One may use (1) with any upper bound for \(\operatorname{rank} B\) valid for all proposed fillings. For regular nodal faces the entry has the flux expression
\[
       B_{ij}=\int_{\partial\{a_i>0\}\cap C} b_j\,|\nabla u|\,dS.        \tag{2}
\]
Green's formula on the nodal pieces gives (2). Physical inner and outer walls contribute zero since \(b_j=0\) there. For a certificate based on patches, require the regular faces in the integral to exhaust its flux. The weak definition of \(B\) applies without this extra regularity. A labeled face and the value of \(b_j\) on it are measurable when certified by continuation in common fluid. Mere access to part of a face supplies only a lower bound for its integral.

For example, suppose \(h<p\) complete rows are certified, making a matrix \(T\) of rank \(e\). Every unknown row except one can add at most one to the rank. The last row is determined by the signed row relation. The contribution in (1) is consequently at least
\[
                     \max\{p+1,\ q+h-e+1\}.                            \tag{3}
\]
For \(h=p\) it is exactly \(p+q-e\). The column version follows by interchange. This permits grouping unresolved components with the same sign, subject to the stated labeling and row-completeness conditions. A pair of traces that merely look proportional on sampled points does not certify a row dependence.

Internal screens can reduce the index on the right of (1). Let \(\Sigma\) be a finite compact union of smooth patches in certified common fluid with connected \(Y=W\setminus\Sigma\). Prescribe any finite-dimensional space of screen traces containing those of all the \(a_i,b_j\) for every proposed filling. It suffices to know their labels on the screens. Let \(X=H^1_0(Y)+\operatorname{span}\{d_1,\ldots,d_s\}\) in \(H^1_0(W)\), where the \(d_\ell\) lift a basis of those traces. Then (1) holds with \(n_-(Q|_X)\) in place of \(N_W^<(t)\). Indeed every trial lies in \(X\). A candidate threshold vector in the projection proof solves Helmholtz on the connected \(Y\) by testing away from the screens, and vanishes on the same open witness ball. The patches have zero volume. The empty choice of screens gives (1).

The restricted index also has a finite formula at resonance. Put \(m=N_Y^<(t)\) and \(E=\ker(-\Delta_Y^D-t)\). Correct each lift \(d_\ell\) by \(w_\ell\in H^1_0(Y)\cap E^{\perp_{L^2}}\) to be \(Q\)-orthogonal to \(H^1_0(Y)\cap E^{\perp_{L^2}}\). The spectral gap gives the correction. Write \(D_{\ell j}=Q(d_\ell+w_\ell,d_j+w_j)\) and define \(J:\mathbb R^s\to E^*\) by \(Jc(e)=\sum c_\ell Q(d_\ell,e)\). Then
\[
     n_-(Q|_X)=m+\operatorname{rank}J+n_-(D|_{\ker J}).                \tag{4}
\]
After the orthogonal correction, the remaining block on \(E+\mathbb R^s\) has zero \(E\)-diagonal and cross map \(J\). Pairing a complement of \(\ker J\) with an equal-dimensional subspace of \(E\) yields \(\operatorname{rank}J\) positive-negative pairs. Subtracting vectors of \(E\) makes \(\ker J\) orthogonal to those pairs without changing its \(D\)-form. The remaining unpaired vectors of \(E\) are null. This proves (4).

## Two exact checks

* In a concentric spherical shell in three dimensions, fix angular degree \(m\ge2\) and its first radial Dirichlet profile \(R(r)>0\) between the walls. In polar angle \(\vartheta\) and azimuth \(\varphi\), take \(u=R(r)\sin^m\vartheta\cos(m\varphi)\) and \(v=R(r)P_m(\cos\vartheta)\). These are independent modes at the same eigenvalue. There are \(p=2m\) longitudinal sectors and \(q=m+1\) latitude bands. The rotation by \(\pi/m\) cycles the sectors and preserves every band and both absolute values up to permuting their restrictions. Consequently all rows of \(B\) coincide. Each band meets a regular sector face where the integrand of (2) is strictly positive. The rank is one. Both partitions give \(3m\) nonpositive trials, compared with \(2m+1\) from the larger of these two individual partitions and its companion.
* In a planar concentric annulus take \(u=R(r)\cos(m\varphi)\), \(v=R(r)\sin(m\varphi)\) at their first common radial mode. Each family has \(2m\) nodal sectors. A sector has two boundary rays, each in one of the adjacent companion sectors, with the same positive flux. After cyclic labeling \(B=c(I+S)\) with \(c>0\) and \(S\) the cyclic shift on \(2m\) coordinates. Its kernel consists exactly of alternating vectors. The count from both partitions is \(2m+1\), equal to the individual count plus its companion. Integer elimination for \(1\le m\le9\) gives the predicted ranks \(2m-1\) and one for the annular and spherical normalized matrix patterns.

The spherical calculation shows when the rank deduction adds dimensions. The annular calculation rules out a uniform gain from a second partition, even on smooth genuine shell eigenmodes. Neither eigenmode pair is asserted to come from a traveling wave on a matching obstacle. For a measured buried-rival exclusion, the partition labels, flux rank bound, and the index violation must all be certified for the class in question.
