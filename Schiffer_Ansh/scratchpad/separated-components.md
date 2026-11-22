# Exact uniqueness for arrays of widely separated sound-soft obstacles

Fix \(k>0\) and the direction \(d\) of one traveling plane wave in \(\mathbb R^n,\ n\ge2\). This experiment keeps the true obstacle fixed for the measurement. It allows its capacity, total volume and diameter to exceed any prescribed thresholds.

**Theorem.** Let \(D_1,\ldots,D_m\) be a fixed finite list of admissible \(C^2\) obstacles, written in their individual local coordinates. For each let \(U_j\) be its isolated total field for \(I(x)=e^{ikd\cdot x}\). Suppose there are open balls \(B_j\) containing \(\bar D_j\) in their interiors such that

\[
 \inf_{\mathbb R^n\setminus B_j}|U_j|>0,\qquad
 \lambda_1(B_j\setminus\bar D_j)\ \ge k^2,\qquad
 \lambda_3(D_j)>k^2.
 \tag{1}
\]

For sufficiently large minimum pairwise separation of the translation vectors \(c_j\), the actual obstacle \(D=\bigcup_j(c_j+D_j)\) is determined among **all** admissible sound-soft rivals by that one wave. The threshold may depend on the fixed list and the positive margins in (1). There is no separation, component count, size, or shape assumption on the rival. A simpler sufficient condition replaces both spectral requirements by \(\lambda_3(B_j)>k^2\): after confinement below, every discrepancy component in either exterior then fits one such ball. Unlike a bound on the capacity of the complete obstacle, this result allows an arbitrarily large finite number of components whose individual radii are comparable to \(k^{-1}\).

## The measured interacting field stays nonzero outside the containing balls

For each \(D_j\), let \(T_jf\) be the outgoing Helmholtz field in its exterior with prescribed Dirichlet trace \(f\in H^{1/2}(\partial D_j)\). Well-posedness of the direct problem gives a continuous map from that space to \(H^1\) on fixed bounded exterior portions. There is a constant depending on the individual obstacle and \(k\) such that at points a large distance from \(D_j\), the field and its first spatial derivatives are bounded by \(C(1+|x|)^{-(n-1)/2}\|f\|_{H^{1/2}}\). To see this, use interior estimates in an annulus enclosing \(D_j\) and apply the outgoing Green representation on a sphere within that annulus. The kernel and its derivatives in the observation and sphere variables have that decay. On the whole exterior of \(B_j\), including its boundary, the field is also bounded uniformly by \(C_j\|f\|_{H^{1/2}}\), by this far estimate and interior regularity on the remaining compact annulus away from \(\bar D_j\).

In translated local coordinates, use the multiple-scattering representation

\[
 U(x)=I(x)+\sum_{j=1}^m T_j f_j(x-c_j).
\]

For the trace on \(\partial(c_i+D_i)\) to vanish requires

\[
 f_i(y)+\sum_{j\ne i}(T_j f_j)(c_i+y-c_j)
       =-e^{ikd\cdot c_i}I(y).
\]

Put \(L=\min_{i\ne j}|c_i-c_j|\) and \(s=(n-1)/2\). In the product of the fixed trace spaces each off-diagonal operator has norm \(O(L^{-s})\): the far estimates yield that bound on both the value and tangential gradient on the fixed target wall, hence also in \(H^{1/2}\). The finite block system is consequently invertible by a Neumann series for large \(L\). It yields

\[
 \big\|f_j+e^{ikd\cdot c_j}I|_{\partial D_j}\big\|_{H^{1/2}}
 \le C L^{-s}
\]

uniformly in placements of that separation. Uniqueness of the direct exterior problem identifies the represented \(U\) with the physical interacting total field. Writing \(w_j=U_j-I\), the uniform bound off each \(B_j\) consequently gives

\[
 U(x)=I(x)+\sum_j e^{ikd\cdot c_j}w_j(x-c_j)+O(L^{-s})
 \quad \big(x\notin\bigcup_j(c_j+B_j)\big).
 \tag{2}
\]

For clarity, choose \(R\) so large that every \(|w_j(y)|<1/(4m)\) when \(|y|\ge R\), also enclosing all \(B_j\). At a point at distance at least \(R\) from every translation center, (2) has modulus at least \(3/4-O(L^{-s})\). At a point within \(R\) of \(c_i\), the other \(w_j\)'s are \(O((L-R)^{-s})\) by the same far estimates. The physical field there equals \(e^{ikd\cdot c_i}U_i(x-c_i)+O((L-R)^{-s})\). The positive minimum in (1) supplies a uniform nonzero lower bound outside \(c_i+B_i\). It follows that \(U\) is nowhere zero outside the union of the translated containing balls, including their boundaries.

## The rival is localized before applying spectral inequalities

The exterior of the union of the mutually disjoint closed containing balls is path connected for \(n\ge2\). It is free of the true obstacle and of zeros of \(U\). Any rival \(K\) of equal far field is contained in the union of the closed balls. Otherwise follow a path in that exterior from infinity to a rival interior point. At first contact the physical true and rival fields agree on the exterior side by Rellich and continuation. The rival's Dirichlet condition would then force a zero of \(U\). In particular the unbounded joint exterior contains the exterior of all the balls.

If \(K\not\subset D\), there is a nonempty bounded discrepancy component \(C\) inside the true exterior and outside the closure of the unbounded joint exterior. This follows by taking an interior point of \(K\) outside \(\bar D\). The argument in the preceding paragraph places \(C\) in one translated \(B_i\setminus\bar D_i\), since it is connected and open. Both real components of \(U\) give independent \(H^1_0(C)\) Dirichlet eigenfunctions at \(k^2\). Their zero boundary values follow from the true wall condition or a first exterior limit from the unbounded joint exterior, and membership in \(H^1_0\) follows by truncating the positive and negative parts above a positive height. Independence follows by continuation to infinity and the traveling-wave phase. The first Dirichlet eigenvalue is simple on a connected bounded open set, so \(\lambda_1(C)<k^2\), contrary to (1) by domain monotonicity. Thus \(K\subset D\).

If \(K\ne D\) is contained in it, the unbounded joint exterior is the connected true exterior. An omitted open portion of \(D\) similarly supplies a discrepancy component in the exterior of \(K\) and inside one translated \(D_i\). Independence implies \(\lambda_3(C)\le k^2\) because the eigenspace at \(k^2\) has dimension at least two *and* there is a smaller eigenvalue. Its containment contradicts \(\lambda_3(D_i)>k^2\). This proves equality. The same discrepancy reasoning in either ordering yields the alternative sufficient condition \(\lambda_3(B_i)>k^2\).

## Non-generic analytic examples

* **Three-dimensional balls, including wavelengths comparable to the diameter.** Take any finite list of radii \(a_j\) satisfying \(ka_j<j_{3/2,1}=4.493409\ldots\). For a ball of radius \(a\) the single-body result in [the sphere calculation](soft-ball-five.md) gives a strictly positive minimum of its physical field at \(kr\ge ka+3\). Use the containing radius \(a+3/k\). Its spherical shell has first eigenvalue \((\pi k/3)^2>k^2\), with a positive radial eigenfunction proportional to \(r^{-1}\sin(\pi k(r-a)/3)\). The solid ball has \(\lambda_3=j_{3/2,1}^2/a^2>k^2\). Thus one fixed-frequency, fixed-direction column recovers the exact union, with every center and radius unknown and every \(C^2\) rival allowed. The strict conditions persist for small \(C^2\) deformations of the individual walls, as follows from direct-problem continuity and domain monotonicity between slightly smaller/larger concentric balls.
* **A version using only elementary modal bounds.** If \(ka_j\le1\), use containing radius \(5/(2k)\). For a single 3D ball, the spherical partial-wave series gives \(|w(r)|\le(a/r)\sum_{\ell\ge0}(2\ell+1)|j_\ell(ka)|\le (29/12)(a/r)\). The estimates are proved analytically in Experiment 1 of the sphere calculation. On the exterior of the chosen container the upper bound is at most \(29/30\), giving the positive gap \(1/30\). Its first eigenvalue exceeds \(k^2\) because \(5/2<\pi\). This already permits unbounded total volume and capacity by using arbitrarily many equal balls of radius \(1/k\) at sufficiently large separations. For the latter statement, put the sum of the individual equilibrium measures on the union: their total mass is \(m4\pi/k\) and their normalized interaction energy is \(O(m^2/L)\). The capacity variational principle gives convergence to the sum of the isolated capacities for each fixed \(m\) as \(L\to\infty\).
* **Arbitrary component shapes with individual small enclosing balls.** In dimension three, the one-body estimates for \(ka\le1.65\) give \(|w_j|<1\), uniformly, outside a ball of radius \(4.45/k\); its third Dirichlet eigenvalue exceeds \(k^2\). The planar counterpart for \(ka\le0.9\) uses the individual container in [the one-body enclosure proof](soft-enclosure-modes.md) with radius below \(j_{1,1}/k\). The simplified criterion above applies without assuming convexity or analyticity.

**What worked.** Disjoint nonzero exterior regions and a uniform direct multiple-scattering estimate prevent an unrestricted rival from joining distant components. After this confinement, every spectral test takes place in a single small room regardless of the total diameter or volume.

**Where it stops.** The interaction estimate requires separation large relative to the number, sizes and individual trace-operator norms. A proof that an isolated obstacle has a unique far field, without a stable zero-free enclosure or analogous one-sided criterion, is insufficient for this gluing argument. The theorem does not address arbitrary closely spaced bodies outside its spectral hypotheses.
