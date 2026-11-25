# A logarithmic angular grid confines all sound-soft rivals to a fixed ball

Fix a nonempty bounded smooth sound-soft obstacle \(K\subset\mathbb R^n\), \(n\ge2\), with connected exterior. Fix an origin and length units. The unknown rival \(D\) may be any bounded \(C^2\) sound-soft solid with connected exterior, including a disconnected solid. Data are full complex far-field columns for individual real incident plane waves at the same positive wavenumber.

For \(k\ge1\) put \(m=\lceil\log(2+k)\rceil\). There is a constant \(R_K<\infty\), independent of \(k\) and of \(D\), with the following property. If \(D\) and \(K\) agree at every point of **any angular \(1/(4m)\)-net** of incident directions, then \(D\subset B_{R_K}\). A net with \(O_n((\log(2+k))^{n-1})\) directions can be fixed before the observations, independently of \(K\). The exterior of \(K\) may be trapping.

Consequently, there is a preset set of at most \(C_K(1+k)^n\) directions identifying this fixed \(K\) among all bounded rivals at \(k\ge1\). It consists of the grid and enough additional distinct directions for the Dirichlet eigenvalue count of \(B_{R_K}\). Only confinement uses the grid. The identification count and the enclosure radius depend on the true obstacle. A fixed-grid-order variant below gives an arbitrarily small positive power of \(k\) in the radius with a frequency-independent bank.

## A distant analytic patch shared by all measured total fields

Write \(U_d=e^{ikd\cdot z}+w_d\) for the physical total of \(K\), and \(\alpha=(n-1)/2\). There are constants \(A,C_K\) such that, for all \(k\ge1\), all \(d\), and \(|z|>2A\),

\[
 w_d(z)=\int_{B_A}\Phi_k^+(z-y)\,g_{k,d}(y)\,dy,
 \qquad \|g_{k,d}\|_1\le C_K k .
\]

Indeed one subtracts from the total the incoming plane wave multiplied by a smooth cutoff equal to one far out and zero near the obstacle. The resulting outgoing Dirichlet field has a forcing of size \(O(k)\) on a fixed distant annulus. The two-sided cutoff resolvent estimate sufficiently far from the core is \(O(k^{-1})\) in physical units. Thus the scattered wave on another fixed distant annulus has bounded \(L^2\) norm and, by Caccioppoli on a slightly smaller annulus, gradient norm \(O(k)\). A free cutoff of the scattered field gives the stated commutator source. Compact positive frequency bands follow by continuity. In particular, \(|w_d(z)|\le C_K(k/|z|)^\alpha\). [Detailed distant-source argument](two-directions-confine-unrestricted-trapping-rivals.md) · [Cardoso and Vodev, (1.5) and Theorem 1.1](https://doi.org/10.4153/CMB-2004-050-3)

If the rival has a point sufficiently far away, take one of its farthest points \(p\). An open wall patch about \(p\) has outer side accessible from the unbounded common exterior. In coordinates over the plane perpendicular to \(p\), its outer side first clears the local graph and then exceeds the global support height \(p\cdot p/|p|\). The whole escape stays away from \(K\). All the measured \(U_d\) vanish on this patch. Each is real analytic as a function of space there, since the patch is in the fluid of \(K\). Take a nonzero real quadrature of any one measured total. Its gradient is nonzero somewhere in every relatively open subpatch. Otherwise both Cauchy data vanish on a patch, and zero extension from one side and unique continuation force that quadrature to vanish in the exterior of \(K\), contradicting the incident wave at infinity. Near a point with nonzero gradient the implicit function theorem makes the rival wall itself an analytic hypersurface \(\Sigma\). Thus one can take such a regular point \(x\) arbitrarily close to \(p\). The remaining argument is pointwise at \(x\) and has no dependence on the chart radius or its derivatives.

## The dimension of wall jets

Write \(r=|x|,\ N=x/r\). In taking derivatives with respect to \(z\) hold \(N\) fixed. For a physical total \(U\) define its modulated order-\(m\) tensor at \(x\) by

\[
   T_m(U)=k^{-m}D_z^m\!\left[e^{-ikN\cdot(z-x)}U(z)\right]_{z=x}
           \in\operatorname{Sym}^m(\mathbb C^n).
\]

The space of order-through-\(m\) jets at \(x\) of Helmholtz functions with zero trace on the same \(\Sigma\) has complex dimension at most

\[
          D_m=\binom{n+m-2}{n-1}.
\]

In flattened analytic wall coordinates, all purely tangential derivatives of the function vanish there. The independent entries are among the tangential derivatives, through order \(m-1\), of its first transverse derivative. The transformed equation has a nonzero coefficient at its pure second transverse derivative by ellipticity. Differentiating the equation expresses each derivative with two or more transverse factors in these Cauchy data, recursively in total order and then transverse order. The number of monomials of degree at most \(m-1\) in \(n-1\) variables is \(D_m\). The rank assertion survives any invertible coordinate change and multiplication by the common phase, since extraction of \(T_m\) is a linear map from the complete jet.

The dimension of the tensor target is \(\binom{n+m-1}{n-1}>D_m\). There is therefore a nonzero complex symmetric \(m\)-linear functional \(L\) whose contraction with every measured \(T_m(U_d)\) vanishes. Normalize its diagonal homogeneous polynomial \(P(u)=L(u,\ldots,u)\) by \(\max_{u\in S^{n-1}}|P(u)|=1\). This is a norm on the complex coefficients by polarization on real vectors. Each coordinate component of \(L\) has magnitude at most \(m^m/m!\le e^m\), by the real polarization identity

\[
 L(v_1,\ldots,v_m)=\frac1{2^m m!}
     \sum_{\epsilon_j=\pm1}(\epsilon_1\cdots\epsilon_m)
               P\!\left(\sum_j\epsilon_j v_j\right)
\]

for real unit \(v_j\). Thus contraction of a symmetric tensor costs at most \((ne)^m\) times its largest coordinate entry. The incident contribution to this contraction is **exactly**

\[
    L:T_m(e^{ikd\cdot z})= e^{ikd\cdot x}i^m P(d-N).
\]

## A quantitative angular lower bound

There is an absolute \(\gamma\in(0,1)\) such that, for every unit \(N\) and normalized \(P\), some measured \(d\) satisfies \(|P(d-N)|\ge\gamma^m/2\). Choose a real unit vector \(v\) with \(|P(v)|=1\). The polynomial \(t\mapsto P(-N+tv)\) has leading coefficient \(P(v)\). The monic Chebyshev bound on the interval \([-1/4,1/4]\) gives maximum modulus at least \(2(1/8)^m\). For complex coefficients apply the real bound after rotating the leading coefficient to \(1\) and taking the real part. At a maximizing \(t\) put \(u=(-N+tv)/|-N+tv|\). One has \(-N\cdot u\ge3/5\), \(|-N+tv|\le5/4\), and \(d=N-2(N\cdot u)u\) has length one. Homogeneity then gives

\[
 \max_{d\in S^{n-1}} |P(d-N)|
 \ \ge\ 2(1/8)^m\left(\frac{6/5}{5/4}\right)^m
 \ =\ 2(3/25)^m .
\]

On every great circle \(d\mapsto P(d-N)\) is a complex trigonometric polynomial of degree at most \(m\). Bernstein's trigonometric inequality bounds the derivative on the circle by \(m\) times its supremum there. For complex coefficients rotate the derivative at the point being tested and apply the real inequality. Between a spherical maximum and the nearest point of a \(1/(4m)\)-net, the loss is at most one quarter of the global maximum. This proves the desired lower bound, for instance with \(\gamma=3/25\).

## Uniform derivative estimates when the order grows

Fix a positive numerical constant \(L_0\) to be chosen below. For large \(k\) the complex polydisc

\[
    \mathcal P=\{z\in\mathbb C^n:\ |z_i-x_i|\le s,\ 1\le i\le n\},
        \qquad s=L_0m/k,
\]

has \(\sqrt n\,s\le1\). Take \(r\) larger than \(4(A+2)\). For each \(y\in B_A\) use the branch \(\ell_y(z)=\sqrt{(z-y)\cdot(z-y)}\) positive at \(x\), with the bilinear dot product. On this polydisc \(\ell_y(z)\) has real part comparable to \(r\) and lies in a fixed narrow sector about the positive real axis. Moreover

\[
 \left|\nabla_z\big(\ell_y(z)-N\cdot(z-x)\big)\right|
       =\left|\frac{z-y}{\ell_y(z)}-N\right|
       \le C_n(A+1)/r .
\]

This follows from \(z-y=x+O(A+1)\) and \(\ell_y(z)=r+O(A+1)\), uniformly in the polydisc. The phase at \(x\) is real. Its exponential \(e^{ik(\ell_y(z)-N\cdot(z-x))}\) therefore has magnitude at most \(\exp(C_n L_0m(A+1)/r)\), which is at most \(e^m\) when \(r\ge C_nL_0(A+1)\).

The outgoing fundamental solution with \(e^{ik\ell}\) removed is bounded by \(C_n k^{(n-3)/2}r^{-\alpha}\) for these complex \(\ell\). This is the fixed-order large-argument expansion of \(H^{(1)}_{(n-2)/2}\) in a closed sector about the positive real axis. The order of the Hankel function depends only on dimension, even as the differentiation order increases. Multiplication by the source norm and the exponential bound gives

\[
 \sup_{\mathcal P}|e^{-ikN\cdot(z-x)}w_d(z)|
       \le C_K(k/r)^\alpha e^m .
\]

For a multi-index \(\beta\) of length \(m\), Cauchy's inequality on that polydisc bounds its derivative by \(\beta!\,s^{-m}\) times the supremum. Since \(\beta!\le m!\le m^m\), every entry of \(T_m(w_d)\) has magnitude at most \(C_K(k/r)^\alpha(e/L_0)^m\). After contraction with \(L\), the upper bound is \(C_K k^\alpha(ne^2/L_0)^m\) for \(r\ge1\). [NIST DLMF, Hankel expansion and sector of validity, §10.17](https://dlmf.nist.gov/10.17)

Since \(k^\alpha\le e^{\alpha m}\), choose \(L_0\) so large, depending only on \(n\), that \(ne^{2+\alpha}/L_0<\gamma/4\). Then for all sufficiently large \(k\) this contraction has magnitude below \(\gamma^m/2\) simultaneously for every measured \(d\). For the \(d\) given by the angular lower bound it cannot cancel the incident contribution. This contradicts the common-wall jet constraint. Hence no analytic patch point, and therefore no farthest rival point, can have radial distance greater than a fixed \(R_K\) at sufficiently large \(k\). On the remaining compact band \(1\le k\le k_0(K)\), the one-wave bound \(r\le C_K k\) allows an enlargement of the same radius. This proves the asserted confinement.

The fixed ball has Dirichlet eigenvalue count through \(k^2\) at most \(C_K(1+k)^n\), for example by enclosure in a fixed cube. Add arbitrary distinct illuminations to the grid until their number exceeds this count. Under a distinct match, a fixed nonempty discrepancy component in the ball supports an independent Dirichlet eigenfunction at \(k^2\) for every matching direction, contrary to Dirichlet domain monotonicity. [Stefanov and Uhlmann, proof of Proposition 1](https://www.math.purdue.edu/~stefanop/publications/obst.pdf)

## Fixed order and the planar choice of arbitrary directions

For each fixed positive integer \(m\), suppose the directions \(d_j\) are chosen so that \(\{(d_j-N)^{\otimes m}\}_j\) spans the symmetric tensor space for every \(N\in S^{n-1}\). This holds for the preceding net with this fixed order. Compactness in \(N\) and in the normalized coefficient sphere gives \(\max_j|P(d_j-N)|\ge c>0\) for this bank. In the plane **any \(m+2\) fixed distinct directions** suffice. After deleting the possible \(d_j=N\), each remaining chord from \(N\) lies on a different projective line. A nonzero binary form of degree \(m\) has at most \(m\) distinct real projective zeros. This fixed-bank constant can depend on the directions.

At a prospective distant analytic point the one-wave estimate ensures \(r\le C_Kk\). Use Cauchy's argument with polydisc radius \(s=\delta r/k\), for fixed \(\delta>0\) small enough that \(\sqrt n\,s\le1\). Then \(ks(A+1)/r=\delta(A+1)\), so the modulated exponential has uniformly bounded modulus. At fixed \(m\) the contraction of the scattered tensor is bounded by \(C_{K,m}(k/r)^\alpha r^{-m}\). Comparing with the fixed-bank lower bound proves

\[
                D\subset B_{C k^{\alpha/(\alpha+m)}}\qquad(k\ge1).
\]

The constant here includes the choice of directions. This provides a frequency-independent preset bank for any desired positive exponent in the confinement radius. The logarithmic grid above gives a constant radius while allowing the direction count to grow with \(k\).
