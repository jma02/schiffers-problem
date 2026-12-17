# Resonances forced by a two-wave match near the fifth ball level

Let $D,H$ be bounded sound-soft obstacles with $C^2$ boundaries and connected exteriors, $\overline D\subset H$, both in a ball of radius $R$ in $\mathbb R^n$, $n\ge3$. Scale lengths by $R$, and use the dimensionless frequency $\kappa=kR$. Write $B$ for the unit ball, $C=H\setminus\overline D$, $L=\lambda_5(B)$ and $s=\kappa^2-L$.

**Theorem.** Suppose $D,H$ have the same two full complex far fields for two distinct incident directions. For all sufficiently small $s>0$ the **smaller obstacle alone** has at least $r$ exterior Dirichlet scattering resonances in
$$
              |z-\kappa|\le\exp(-c s^{-1/(n-1)}),\qquad \Im z<0,   \tag{1}
$$
counting algebraic multiplicities. Here $z$ is in the scaled frequency units.

* In every dimension $n\ge4$ take $r=4$.
* In dimension three take $r=1$, or $r=p$ if $\lambda_p(C)\le L-\epsilon$ with $1\le p\le4$ and $\epsilon>0$.

The constants depend only on $n$ and, in the last conditional assertion, $\epsilon$. In particular the result is uniform in the directions. It excludes a match when $D$ has too few poles in this neighborhood. The poles concern radiation to infinity, with no outer Dirichlet wall present.

The principle of passing from approximate eigenfunctions to resonances has a substantial literature, including [Tang and Zworski](https://intlpress.com/api/bgcloud-front/resource/pdf/volume/1806607030582407169-1806607030582407169-7f6fd2750627f0b8d5e692317a29b1d2.pdf) and [Stefanov](https://www.math.purdue.edu/~stefanop/publications/res.pdf). Here the real frequency stays bounded and the **obstacle varies**. We give the uniform estimate needed in this regime, including multiplicities, directly.

## 1. Cutting off the measured fields

The gap $C$ is connected for all sufficiently small $s$ in such a match. Otherwise two disjoint components would each fill $B$ in measure along a sequence, by [Section 1 of the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md). For the smaller obstacle use the real map
$$
 T(a,b)=\Re\left(a\frac{U_1+U_2}{2}
          +b\frac{U_2-U_1}{i|d_2-d_1|}\right)
$$
on its entire exterior, where $U_j$ are the two total fields. In the gap, [the three-dimensional estimate](quadratic-sign-obstruction-in-three-dimensions.md) and [the higher-dimensional estimate](four-large-fields-in-every-higher-dimension.md) give a real coefficient space of dimension $r$ on which
$$
        \|T(a,b)\|_{L^2(C)}\ge \exp(c_0 s^{-1/(n-1)}) |(a,b)| .
$$
In contrast the $H^1$ norm on $3/2<|x|<2$ is at most $K|(a,b)|$, uniformly for all matches under consideration. There the fields agree with the larger obstacle's fields. Uniformity follows by taking a hypothetical failing sequence, extracting converging incident frames and using [Section 3 of the opening theorem](one-opening-at-the-fifth-ball-eigenvalue.md).

Multiply by a fixed smooth radial cutoff equal to one for $|x|\le3/2$ and zero for $|x|\ge2$. The error consists only of the two terms differentiating the cutoff. Complexify the resulting real space. The dimension is $r$ over $\mathbb C$ because its original basis was real, and the squared norms of real and imaginary parts add. Thus we obtain $r$ independent functions in the exterior of $D$, vanishing on $\partial D$ and supported in $\overline B_2$, such that **every** member $v$ of their complex span satisfies
$$
     \|(-\Delta-\kappa^2)v\|_{L^2}
             \le \delta\|v\|_{L^2},\qquad
          \delta=K_1\exp(-c_0 s^{-1/(n-1)}) .                       \tag{2}
$$

## 2. Uniform reduction to a fixed matrix size

We prove a separate statement. Fix $\alpha>0$, dimension $n\ge3$ and $r\ge1$. For every such sound-soft $D\subset B$, if (2) holds with some $\delta>0$ on an $r$-dimensional space of $H^1$ functions as above, there are at least $r$ outgoing poles counted with multiplicities within $K_2\delta$ of $\kappa$, for $|\kappa-\alpha|$ and $\delta$ sufficiently small. All constants are independent of $D$. In this statement (2) means just the residual inequality, with the PDE taken weakly in the exterior.

Use the complex Hilbert space $V_D$ of functions in $H^1(B_3\setminus\overline D)$ vanishing on $\partial D$, identified by zero extension with a subspace of $H^1(B_3)$. The outgoing exterior normal derivative map on $|x|=3$, taken in the increasing radial direction, will be denoted by $\Lambda(z)$. In angular degree $l$, for $\nu=n/2-1$, its multiplier is
$$
  -\frac{l+n-2}{3}+z\frac{H^{(1)}_{l+\nu-1}(3z)}{H^{(1)}_{l+\nu}(3z)} . \tag{3}
$$
This is the logarithmic radial derivative of $r^{-\nu}H^{(1)}_{l+\nu}(zr)$ by the [Hankel recurrences](https://dlmf.nist.gov/10.6#i). The map is holomorphic from $H^{1/2}$ to $H^{-1/2}$ in a fixed disk about $\alpha$ and its correction to the first term in (3) is bounded on $L^2$ uniformly there. To see this, the quotient $b_l$ in (3) is $O(1/l)$ at $\alpha$ by [large-order asymptotics](https://dlmf.nist.gov/10.19#i). Choose a large starting index at which $|b_l|<1/2$, then a disk with $|b_l|<1$ there and no zeros of the finitely many lower denominators. The latter are nonzero at $\alpha$ by the Bessel Wronskian. The recurrence
$b_{l+1}=1/(2(l+\nu)/(3z)-b_l)$ now bounds all higher quotients by $O(1/l)$ after choosing the start sufficiently large. This also gives norm convergence of the truncated correction. Use the branch through the positive axis.

Define $A(z):V_D\to V_D^*$ using the sesquilinear form
$$
   \langle A(z)u,v\rangle
      =\int_{B_3\setminus\overline D}
          (\nabla u\cdot\nabla\bar v-z^2 u\bar v)
            -\langle\Lambda(z)\gamma u,\gamma v\rangle,             \tag{4}
$$
where $\gamma$ is trace on the sphere. By (3) and the trace inequality on the **fixed ball**,
$$
       \Re\langle A(z)u,u\rangle
            \ge c_1\|u\|_{H^1}^2-C_1\|u\|_{L^2}^2 .                \tag{5}
$$
Indeed the leading boundary term is nonnegative and the remaining trace norm squared is bounded by an arbitrarily small multiple of the gradient norm squared plus a fixed multiple of the volume norm squared. The estimates on zero extensions introduce no constant from the inner walls.

Let $P:V_D\to\mathbb C^N$ take the first $N$ Neumann coefficients on the full ball $B_3$ of the extension, multiplied by $\sqrt{C_1}$. Choose $N$ so large that $C_1$ times the omitted squared $L^2$ norm is at most $c_1\|u\|_{H^1}^2/2$, using the Neumann eigenvalues tending to infinity. Increase $N$ to at least $r$. Then $B_D(z)=A(z)+P^*P$ is uniformly coercive and has a holomorphic inverse uniformly bounded by $2/c_1$. Put
$$
                 F_D(z)=I_N-P B_D(z)^{-1}P^*,\qquad
                 f_D(z)=\det F_D(z).                               \tag{6}
$$
These matrices are uniformly bounded and have uniformly bounded derivatives on a smaller disk.

The zeros of (6) are the outgoing resonances, with the algebraic multiplicity of the outgoing boundary problem. Indeed block elimination on
$$
                  \begin{pmatrix} B_D &P^*\\P&I_N\end{pmatrix}
$$
gives either $\operatorname{diag}(A,I_N)$ or $\operatorname{diag}(B_D,F_D)$ by holomorphic invertible operations. The outer boundary condition (3) is exactly the continuation of the outgoing one. In particular for upper half-plane $z$ the solution for a source in $B_3\setminus\overline D$ is the restriction of the exterior resolvent. The identity
$$
       A^{-1}=B_D^{-1}+B_D^{-1}P^* F_D^{-1}P B_D^{-1}
$$
continues it meromorphically. A singular point cannot disappear for all compactly supported smooth sources, since these are dense in $V_D^*$ by duality, and a holomorphic inverse at a singular point of $A$ is impossible. A nonzero pole coefficient is detected by restriction to some compact subset of the open fluid.

For precision, multiplicity here is the sum of the partial multiplicities, not just the order of the pole of the inverse. Near a zero $\zeta$, invertible holomorphic row and column operations reduce $F_D$ to diagonal powers of $z-\zeta$ by choosing an entry of least vanishing order, dividing out its unit factor and clearing its row and column successively. The sum of the powers is the order of $f_D$. It is unaffected by either block elimination: the dimension of the kernel on Taylor polynomials modulo $(z-\zeta)^m$ is the sum of the minima of these powers with $m$, unchanged by invertible operations and invertible direct summands. For large $m$ this gives the claimed sum. The choice of truncation in (6) therefore does not introduce extra multiplicity.

## 3. Counting poles by comparing two heights

In the upper half of the disk, $\Im\langle\Lambda(z)h,h\rangle\ge0$. For finite harmonic sums integrate the decaying exterior solution by parts outside $B_3$ to get $\Im(z^2)$ times its squared exterior norm. Then use continuity. We take the disk in $\Re z>\alpha/2$. Thus (4) gives
$$
 \alpha\,\Im z\,\|u\|_{L^2}^2
   \le |\langle A(z)u,u\rangle|.
$$
Together with (5) this implies injectivity and an inverse bound $K/\Im z$ in the energy spaces. Surjectivity follows from the finite matrix reduction. For real positive $z$ injectivity is exterior uniqueness. Since $F_D^{-1}=I_N+P A^{-1}P^*$, every zero is strictly below the real axis and
$$
             s_{\min}(F_D(z))\ge c_2\Im z\qquad(\Im z>0).            \tag{7}
$$

For $v$ in (2) the outer trace and derivative are zero, so $\|A(\kappa)v\|_{V_D^*}\le\delta\|v\|_{H^1}$. Coercivity of $B_D$ gives $\|Pv\|\ge c_3\|v\|_{H^1}$ for small $\delta$. Since
$$
              F_D(\kappa)Pv=P B_D(\kappa)^{-1} A(\kappa)v,
$$
the $r$ smallest singular values of $F_D(\kappa)$ are at most $K_3\delta$.

Suppose the uniform pole assertion of Section 2 failed. Choose a sequence $\kappa\to\alpha$, $\delta\to0$, with fewer than $r$ zeros in $|z-\kappa|\le h$, where $h\to0$ but $h/\delta\to\infty$. This is possible by taking the proposed constants $K_2$ successively larger and the allowed errors smaller than $1/K_2^2$. Compare the matrices at $\kappa+i\delta$ and $\kappa+ih$.

* The $r$ smallest singular values at the lower point are $O(\delta)$ by the derivative bound, and at the higher point all singular values are at least $c_2 h$ by (7).
* Every other singular value at the lower point is at most the corresponding one at the higher point plus $K_4h$, hence at most a fixed multiple of it, again by (7).

Taking products, with fixed matrix size $N$, proves
$$
             \frac{|f_D(\kappa+ih)|}{|f_D(\kappa+i\delta)|}
                       \ge c_4(h/\delta)^r .                       \tag{8}
$$

The determinants have a locally uniformly converging subsequence on a fixed disk by boundedness. The limit is not identically zero by (7) at a fixed upper point. Choose a smaller circle centered at $\alpha$ on which the limit never vanishes. Inside that circle the determinants eventually have the same finite number $M$ of zeros counted with multiplicity, by the argument principle. These zeros stay a fixed distance from the circle by convergence. Dividing each determinant by its $M$ monic linear factors gives functions uniformly bounded above and away from zero in the disk, by the boundary estimates and the maximum principle applied also to the reciprocals.

A zero $\zeta$ with $|\zeta-\kappa|>h$ contributes at most two to the ratio (8), because $\Im\zeta<0$ implies $|\kappa+i\delta-\zeta|\ge|\kappa-\zeta|$. Each closer zero contributes at most $h/\delta$ by comparing the distances to the two heights in the upper half-plane. There are at most $r-1$ closer zeros by assumption. Thus (8) is bounded above by a fixed constant times $(h/\delta)^{r-1}$, a contradiction. This proves the uniform assertion and hence (1) by (2), absorbing constant factors by reducing the exponent. $\square$

**What worked.** The large real solutions become independent complex approximate eigenfunctions after cutoff and complexification. Using Neumann modes of the fixed enclosing ball bounds the matrix dimension without controlling the moving boundaries. Comparing two positive imaginary parts preserves the count even for a multiple pole.

**Limits.** This gives a test on the smaller obstacle and its continued exterior problem. It permits coincident poles and does not rule out a cluster of the required size. The [checks](check_resonance_count.py) test the radial identities and the determinant estimate on dissipative matrices with repeated eigenvalues. The uniform assertion is proved analytically.
