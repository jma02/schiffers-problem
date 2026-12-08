# Counting chambers whose lowest frequency lies close to the incident frequency

For any fixed upper bound \(a\) on the true planar size \(kR\), a chamber whose first Dirichlet eigenvalue lies sufficiently close to \(k^2\) must use two modes in a slightly enlarged true disk. For one true field the number of such chambers is at most half the Dirichlet eigenvalue count through one in the scaled disk \(B_a\), rounded down. This gives a uniform gap for all the other chambers. [All-size count](#how-many-chambers-can-lack-the-uniform-gap-at-any-planar-size)

Fix \(0<a<j_{1,1}=3.831705\ldots\), the first positive zero of \(J_1\). There is a number \(\delta(a)>0\) such that, whenever a planar sound-soft obstacle fits in a disk of radius \(a/k\), every bounded nonzero chamber \(C\) of its total field for one traveling plane wave satisfies
\[
                       \lambda_1(C)\le (1-\delta(a))k^2 .             \tag{1}
\]
The class consists of bounded solids with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls. The solid may have several components. The gap is uniform over the shapes, incident directions and chambers. It applies to a chamber of the obstacle in the stated disk, whether or not a second candidate has been found. Throughout, a chamber is a connected component of the native exterior where the complex total field is nonzero. [Native chamber eigenfunctions](../../finite_list_short.tex) · [Uniform exterior estimates for this wall class](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar)

Both real quadratures are Dirichlet eigenfunctions on \(C\) at \(k^2\). Simplicity of its positive ground state gives \(\lambda_1(C)<k^2\) separately for each chamber. Above the first disk resonance, the ground mode in the disk can carry large pressure. The proof subtracts one signed quadrature from the modulus. This preserves its negative shifted energy and gives a uniform upper bound for the norm of the trial function. [First-mode concentration](185-resonant-enclosure.md) · [Shifted energy of the modulus](33-phase-splitting.md)

## A definite area outside the true disk carries current

Scale to \(k=1\), put the disk center at the origin and normalize the incident amplitude to one. Rotation and multiplication by a constant phase let us take the incident wave to be \(p=e^{ix_1}\). Write \(U=u+iv=p+w\), \(\rho=|U|\), and \(J=\operatorname{Im}(\overline U\nabla U)\). Fix \(a<r_0<r_1<j_{1,1}\) depending only on \(a\), and put
\[
             L=(r_1-r_0)^{-1},\qquad g=j_{1,1}^2/r_1^2-1>0.
\]
Use the radial cutoff \(\chi\) equal to one through \(r_0\), linear down to zero at \(r_1\), and zero beyond. The second Dirichlet eigenvalue of \(B_{r_1}\) is \(1+g\). There is a common radius \(G>r_1\) outside which \(|w|\le1/2\), so every bounded chamber lies in \(B_G\). Put \(K=\{r_0\le |x|\le G\}\). The family of native fields is precompact in \(C^1(K)\). By local compactness and passage of the outgoing boundary condition on a fixed free circle, each limit extends throughout \(|x|>a\) as the same incident plane plus an outgoing wave. [Far radius and exterior compactness](191-all-size-planar-list.md#flux-conservation-bounds-the-outgoing-wave-and-the-list)

The zero extensions of \(u|_C,v|_C\) are in \(H^1_0(C)\), understood as a subspace of \(H^1(\mathbb R^2)\). Indeed their boundary values are zero and their positive and negative truncations away from zero have compact support in \(C\). They are linearly independent there: a vanishing real quadrature would continue throughout the connected native exterior and contradict its nondecaying incident quadrature at infinity. Choose a unit \(L^2(C)\) vector \(f\) in their real span such that \(\chi f\) is perpendicular to the ground state of \(B_{r_1}\). Testing the chamber eigenfunction equation against \(\chi^2 f\) and using the disk gap gives
\[
       g\|\chi f\|_2^2\le \int_C |\nabla\chi|^2 f^2
                           \le L^2\int_{C\cap K} f^2 .
\]
Here and below the cutoff products, extended by zero, lie in \(H^1_0(B_{r_1})\) by the disk trace theorem. Since \(\|\chi f\|_2^2\ge 1-\int_{C\cap K}f^2\), the exterior squared mass is at least \(g/(g+L^2)\). The Dirichlet heat kernel on \(C\) is dominated by the free planar kernel, including for irregular chamber boundaries. From \(f=e^{1/2}e^{\Delta_C/2}f\), Cauchy–Schwarz and the free time-one diagonal, \(|f(x)|^2\le e/(4\pi)\). Consequently
\[
                  |C\cap K|\ge m:=\frac{4\pi}{e}\frac{g}{g+L^2} .     \tag{2}
\]
This uses the two threshold eigenfunctions directly. [Heat-kernel estimate for cutoffs](310-opposite-caps.md#how-much-fluid-must-reach-each-side)

Choose \(M\ge1\) bounding \(|U|\) on \(K\) for the family. There is a common \(\tau>0\) with
\[
                 |\{x\in K:|J(x)\cdot e_1|\le\tau\}|<m/2 .
\]
Otherwise a sequence of currents converges uniformly on \(K\) while those sublevel sets, at thresholds tending to zero, each have area at least \(m/2\). Every positive sublevel set of the limiting absolute current has at least that area, so its zero set has positive area. The limiting normal current is real analytic on \(|x|>a\). Its value tends to one at infinity because the outgoing field and its first derivatives decay. It therefore has a zero set of area zero. By (2) the chamber phase energy satisfies
\[
              T:=\int_C\frac{|J|^2}{\rho^2}\ge t_0:=\frac{m\tau^2}{2M^2}>0.     \tag{3}
\]

## Subtracting the large signed quadrature

For real functions on \(C\) write \(q(h)=\int_C(|\nabla h|^2-h^2)\). Rotate the quadratures by a constant angle. Choose a real quadrature \(W\) with unit coefficient vector in \((u,v)\) such that \(\chi W\) is perpendicular to the disk ground state, and write \(V\) for its perpendicular unit quadrature. Thus \(V^2+W^2=\rho^2\). Put \(H=|K|M^2\) and \(B=(1+L^2/g)H\). The preceding cutoff identity, now applied without normalizing the spatial norm, gives
\[
        g\|\chi W\|_2^2\le L^2 H,\qquad \|W\|_{L^2(C)}^2\le B .
\]
The last step bounds the squared mass missed by the cutoff by \(\int_{C\cap K}\rho^2\le H\).

Set \(V_+=\max(V,0)\) and \(V_-=\max(-V,0)\). Testing the eigenfunction equation for \(V\) against \(\chi^2V_+\) and \(-\chi^2V_-\), respectively, yields
\[
                q(\chi V_\pm)=\int_C |\nabla\chi|^2 V_\pm^2\le L^2 H .
\]
The two cutoffs have disjoint nonzero sets and zero cross terms for both mass and energy. If both squared cutoff norms exceeded \(L^2H/g\), their two-dimensional span in the disk would have Rayleigh quotients strictly below \(1+g=\lambda_2(B_{r_1})\). Orient \(V\) so that \(V_-\) is a sign part with squared cutoff norm at most \(L^2H/g\). Restoring the mass outside the cutoff gives \(\|V_-\|_{L^2(C)}^2\le B\).

Take the real Dirichlet trial \(F=\rho-V\). Since \(0\le\rho-|V|\le |W|\), we have \(0\le F\le |W|+2V_-\) and \(\|F\|_2^2\le9B\). The sum of the energies of the two real eigenfunctions equals \(\int_C\rho^2\), and the polar gradient identity gives
\[
       |\nabla u|^2+|\nabla v|^2=|\nabla\rho|^2+\frac{|J|^2}{\rho^2}
       \quad\text{in }C .
\]
Hence \(q(\rho)=-T\). The eigenspace equation gives \(q(V)=0\) and zero shifted cross term between \(V\) and \(\rho\in H^1_0(C)\). In particular \(q(F)=-T\), so (3) makes \(F\) a nonzero trial. Its Rayleigh quotient is at most \(1-t_0/(9B)\). This proves (1), for example with \(\delta(a)=\min\{1/2,t_0/(9B)\}\) and the original length scale restored. The exterior compactness argument gives existence of \(M\) and \(\tau\), yielding a qualitative size-only gap.

For a given measurement and enclosing disk, the whole right side can instead be obtained from the exterior field. Still at \(k=1\), put \(H_U=\int_K |U|^2\) and let \(T_m(U)\) be the infimum of \(\int_S |J|^2/\rho^2\) over measurable \(S\subset K\) of area \(m\), with the density defined to be zero at zeros of \(U\). If \(m>|K|\), (2) already excludes a chamber. Otherwise \(T_m(U)>0\) by the zero-set argument used in (3). The least values of that density on area \(m\) give the infimum. Replacing \(t_0,H\) above by \(T_m(U),H_U\) gives
\[
             \lambda_1(C)\le 1-\frac{T_m(U)}{9(1+L^2/g)H_U}.          \tag{4}
\]
The outgoing expansion of the measured far field gives both integrands on \(K\).

By domain monotonicity, the same upper bound for the first eigenvalue holds on every open set enclosing the proposed chamber, even when three eigenvalues already fit through \(k^2\). The count can still consist of one lower ground state and two threshold quadratures. A first angular doublet in a concentric annulus realizes exactly that count for a smooth angular illumination. Abstract, zero-free second-eigenvalue doublets can even have \(\lambda_1/k^2\to1\) on connected three-lobed domains. The traveling incident field and the disk bound enter (1) through the exterior current and the cutoff estimates. The explicit size-only one-wave uniqueness radius remains \(2.3005/k\). [Exact annular doublet](common-sphere-test.md) · [Three-lobed examples](../phase-energy-below-three-resonant-ball-volumes.md#sharpness-for-an-interior-eigenpair-without-common-zeros) · [Explicit uniqueness bound](304-native-radius.md)

## How many chambers can lack the uniform gap at any planar size?

For every finite \(a>0\) there is \(\delta_a>0\) such that, among the bounded nonzero chambers of **one native field** with \(kR\le a\),
\[
 \#\{C:\lambda_1(C)>(1-\delta_a)k^2\}
                  \le \left\lfloor\frac{N^{\le}_{B_a}(1)}2\right\rfloor .       \tag{5}
\]
Here \(B_a\) is the disk in coordinates scaled by \(k\), and each count includes multiplicity. The right side is zero for \(a<j_{1,1}\) and one at \(a=j_{1,1}\). The count concerns the ground states of different chambers of the same obstacle, all at the original incident wave.

Work at \(k=1\). Fix arbitrary \(a<r_0<r_1\) and \(g>0\). Choose the same cutoff as before, a uniform exterior guard \(G>r_1\), and the annulus \(K\). For any chamber put \(O_C=C\cap B_{r_1}\). If \(\lambda_2(O_C)\ge1+g\), all the previous estimates hold with these radii and this \(g\). Indeed every disk cutoff used in the proof belongs to \(H^1_0(O_C)\). To see this, first replace \(\chi\) by \((\chi-\eta)_+\), which leaves a positive margin to the circle, and approximate the factor from \(H^1_0(C)\) by compactly supported tests there. Send \(\eta\downarrow0\) in the form norm. Choose the threshold combination \(f\) and the physical quadrature \(W\) perpendicular after cutoff to one normalized ground state of \(O_C\). Degeneracy or disconnection is harmless since the orthogonal complement of that ground state has spectrum at least \(\lambda_2(O_C)\). The disjoint trials \(\chi V_+,\chi V_-\) use the same second eigenvalue. If \(O_C\) is empty, the cutoff products vanish and every estimate holds directly with \(\lambda_2(O_C)=+\infty\). The exterior guard and normal-current argument hold for every finite native radius. Thus the constants \(m,t_0,B,\delta=\min\{1/2,t_0/(9B)\}\) are uniform over all the chambers satisfying this local eigenvalue condition. [All-size exterior compactness](191-all-size-planar-list.md#compactness-on-any-fixed-exterior-collar)

Consequently \(\lambda_1(C)>1-\delta\) forces \(\lambda_2(O_C)<1+g\). Two Dirichlet trials on \(O_C\) then span a space with Rayleigh quotients strictly below \(1+g\). Different chambers have disjoint supports up to zero values, with zero mass and energy cross terms. Their zero-extended trial spaces therefore add in \(B_{r_1}\). If a closed material set \(M\subset D\) is known, all the trials belong to \(H^1_0(B_{r_1}\setminus M)\) as well. For the chosen parameters this gives
\[
      2\,\#\{C:\lambda_1(C)>1-\delta\}
              \le N^<_{B_{r_1}\setminus M}(1+g)
              \le N^<_{B_{r_1}}(1+g).                                  \tag{6}
\]
Any known open portion \(W\subset D^\circ\cap B_{r_1}\) also supplies \(N^<_W(1+g)\) disjoint material trials. This count can be subtracted from the rightmost upper bound in (6).

To get (5), let \(n=N^{\le}_{B_a}(1)\) and \(\mu=\lambda_{n+1}(B_a)>1\). Choose \(r_1>a\) sufficiently close to \(a\) and \(g>0\) sufficiently small that \((a/r_1)^2\mu>1+g\). With \(a<r_0<r_1\), (6) now gives (5). An eigenvalue exactly at one in \(B_a\) is counted in (5) because it drops strictly below one on the larger disk.

## A material area bound recovers the dipole endpoint

Suppose additionally that the native material has scaled area \(k^2|D|\ge\alpha>0\). There is a gap \(\delta_{a,\alpha}>0\) for which (5) holds with the smaller count \(N^<_{B_a}(1)\). In particular **all** bounded native chambers satisfy (1) at \(a=j_{1,1}\) with this area assumption, since exactly one disk eigenvalue is strictly below one there. The material's location can vary throughout the disk.

Put \(n_-=N^<_{B_a}(1)\). We claim that some \(r_1>a\) and \(g>0\) give \(\lambda_{n_-+1}(B_{r_1}\setminus D)>1+g\) uniformly for these obstacles in scaled coordinates. Otherwise take \(r_j\downarrow a\) and obstacles \(D_j\subset\overline B_a\) with \(|D_j|\ge\alpha\) and \(\lambda_{n_-+1}(B_{r_j}\setminus D_j)\le1+1/j\). Rescale \(B_{r_j}\) to \(B_a\). In the span of the first \(n_-+1\) rescaled modes select a real unit vector \(h_j\) orthogonal to all disk modes of energy strictly below one. Its Dirichlet energy is at most \((r_j/a)^2(1+1/j)\). The vectors are bounded in \(H^1_0(B_a)\). A subsequence converges strongly in \(L^2(B_a)\) and weakly in the form norm to a unit vector \(h\) in the same orthogonal complement, with energy at most one. If \(\lambda_{n_-+1}(B_a)>1\), this is already impossible. Otherwise the equality case of min–max makes \(h\) a disk eigenfunction at one.

Each \(h_j\) vanishes almost everywhere on \((a/r_j)D_j\), whose area is at least \(\alpha/2\) for large \(j\). A nonzero analytic disk eigenfunction has zero set of area zero. Choose \(b>0\) so that \(|\{|h|\le b\}\cap B_a|<\alpha/4\). On the rescaled material this gives \(\int |h-h_j|^2\ge b^2\alpha/4\), contradicting strong convergence. This proves the claim. With \(M=D\) in (6) it gives the asserted strict disk count.

There is also a geometric consequence if the gap degenerates at the exact endpoint with arbitrarily small material area. Suppose \(a=j_{1,1}\), fix the scaled disk center, and let \(\lambda_1(C_i)\to1\) for bounded chambers of a sequence of native obstacles. Choose \(r_j\downarrow a\), \(r_{0,j}=(a+r_j)/2\), and \(g_j\downarrow0\). For each \(j\), take a successive index \(i_j\) so late that the corresponding \(\delta\) in (6) gives \(\lambda_2(C_{i_j}\cap B_{r_j})<1+g_j\). After the dilation to \(B_a\) choose a unit combination \(h_j\) of the first two modes orthogonal to the disk ground state. Its energy lies between one and \((r_j/a)^2(1+g_j)\). As above a subsequence tends weakly to a real normalized disk dipole \(h\). The gradient norms converge as well, giving strong \(H^1_0(B_a)\) convergence.

The nodal diameter of \(h\) divides the disk into two open half-disks. On every compact subset \(K'\) of either open half-disk,
\[
     \operatorname{cap}_{H^1}\!\left(K'\setminus
                       (a/r_j)C_{i_j}\right)\longrightarrow0 .
\]
Indeed \(b=\min_{K'}|h|>0\) and \(h_j\) is zero quasi-everywhere outside the rescaled chamber. The capacity on the left is bounded by \(b^{-2}\|h_j-h\|_{H^1(\mathbb R^2)}^2\) using zero extensions and the variational definition of capacity. Thus a single chamber would have to occupy both open half-disks up to sets of vanishing local capacity after dilations tending to one. Whether such a degenerating physical sequence exists at the endpoint remains open.
