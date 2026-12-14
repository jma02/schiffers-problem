# Two moving walls with weak sources on branching curves

Use the planar circular crossing of angular orders $1,n=20$ at $k=1$ from [the annulus calculation](two-prescribed-annulus.md). Let $a<b$ be its radii, $\lambda=a/b$ and $c=\lambda^{-2}>1$. Use real radial functions
$$
 Z_j=c_jJ_j+s_jY_j,\quad Z_j(a)=Z_j(b)=0,\quad c_j^2+s_j^2=1,
 \qquad j=1,n .
$$
The order-one radial solution has a zero strictly between $a$ and $b$ and the order-$n$ one has none. Thus with $q_{j,d}=Z_j'(d)$,
$$
                     q_{1,a}/q_{1,b}>0,\qquad q_{n,a}/q_{n,b}<0 .
$$
The reference regular inputs are $p_j^0=(c_j+i s_j)J_j(r)e^{ij\theta}$. The corresponding total fields $Z_j(r)e^{ij\theta}$ vanish on both circles.

Let $S$ be compact outside $\overline B_L$, $L>b^2/a$. Here are two example classes of supports. A finite tree in these examples is a connected finite union of simple rectifiable arcs, meeting only at their ends after subdivision, with no cycle. We use piecewise real analytic regular arcs, including line segments.

* $S$ lies in a finite tree $P$ away from zero such that $P\cup cP$ has no cycle and is a finite forest after subdivision. Entire overlapping branches of the two copies are allowed.
* $S\cup cS$ lies in a finite tree away from zero and $S\cap cS$ has length zero. The tree need not consist of dilates of the same branches.

For example the first case includes an arbitrarily long radial segment with several shorter side branches such that the copies of the side branches do not meet. The second includes finitely many disjoint, nonconcentric curved segments whose dilates remain disjoint. A path condition below gives a more general version.

**Theorem.** Consider two incident perturbations
$$
 f_j(x)=\int_{\mathbb S^1}e^{i d\cdot x}\,d\mu_j(d)
              +\int_S H_0^{(1)}(|x-y|)\,d\nu_j(y)
$$
with finite complex measures. Suppose the same two real wall displacements $h_a,h_b$ work at both inputs to first order. Precisely, there are outgoing solutions $v_j$ outside the inner circle satisfying
$$
       (f_j+v_j)(d,\theta)=-q_{j,d}e^{ij\theta}h_d(\theta),
                    \qquad d=a,b,\quad j=1,n.                   \tag{1}
$$
Use continuous displacements and outgoing solutions with continuous traces. Then **both $\nu_j$ vanish** and neither $\mu_j$ has atoms. The same conclusion holds if the Fourier equations at the two walls hold only for all sufficiently large absolute orders.

Thus the first-order test of the [incomplete rings argument](weak-arrays-on-incomplete-rings.md) works on these supports. In particular its small-capacity interpolation exclusion holds with these $S$ provided $Z_1,Z_n$ have no common zero on the radii used. The proof there of the small-array expansion, equations (10)–(12), needs only compact support away from the central disk. The purpose of using (1) directly is to allow another application in which the displacements are obtained only after taking a limit of fixed angular orders.

## 1. A choice of paths

It suffices to have a compact set $T$ of area zero in $\overline B_R\setminus\{0\}$, containing $S\cup cS$ strictly within the disk, with $B_R\setminus T$ connected. From each $w\in S\cup cS$ use a simple rectifiable path $\gamma_w$ on $T$ to its first meeting with $\partial B_R$, parametrized by Euclidean arclength from $w$. Require a Borel choice of paths of uniformly bounded length, and a bounded real Borel function $s$ on $T$ with
$$
 s(\gamma_w(t))\le s(w)-\delta t,\qquad \delta>0.                 \tag{2}
$$
In addition require either
$$
      s(cy)\le s(y)\quad(y\in S),\qquad\text{or}\qquad
      \mathcal H^1(S\cap cS)=0.                                  \tag{3}
$$
The paths need not avoid one another. The condition $B_R\setminus T$ connected will allow a single continuation from zero.

For the second example class, attach an exit arc from the tree to a large circle, meeting the tree only at its starting point. Take $s$ to be length to the exit along the tree with this arc attached. The same works for disjoint $P,cP$ after joining them by a single arc, since there is no overlap. These plane tree constructions can be done away from zero. A finite embedded tree does not separate the plane, and an arc to the exterior from a prescribed point can start in a free sector between the finitely many incident arcs, using a short curved path if necessary, then continue in the connected complement. A sufficiently large enclosing circle can be met just once by a final radial segment. A tree with one exit at the rim leaves the open disk connected off the tree, as is also seen by detouring around its finitely many branches from the leaves inward.

Here is the point when $P$ meets $cP$ and $P\cup cP$ is a tree. Give the union the path metric with length element $|dz|/|z|$, so dilation preserves length. Both subtrees contain the unique path between any two of their own points. Let $\pi$ be nearest point projection to $P$. The map $z\mapsto\pi(cz)$ on $P$ has a fixed point $z_0$. To see this, projection to a subtree is nonexpanding, since the path between distinct projections is part of the path between the original points. The map is therefore nonexpanding. Follow it by contraction towards a fixed vertex, taking the point at fraction $1-\epsilon$ along the path from that vertex. This has Lipschitz constant $1-\epsilon$ by splitting two paths at their last common point. Apply the contraction theorem and take a convergent subsequence as $\epsilon\downarrow0$.

Put the exit arc at $r=cz_0$. We have $r\notin P$, since otherwise $z_0=r$ would be zero. Every path from $P$ to $r$ passes through $z_0$. Consequently for the length $s$ to the exit in the indicated metric,
$$
                   s(y)-s(cy)=\operatorname{dist}(z_0,r)>0
                                  \qquad(y\in P).              \tag{4}
$$
Indeed the path from $cy$ to $r$ in $cP$ is the dilation of the path from $y$ to $z_0$. This proves (2) with $\delta=1/R$ and proves (3) even on a shared subarc.

## 2. Two copies of the same leading coefficient

We use the real vector measure
$$
           \mathbf v=(\Re\nu_1,\Im\nu_1,\Re\nu_n,\Im\nu_n)^t .
$$
Let $D\mathbf v$ denote its pushforward by $y\mapsto cy$. We derive the following identity of measures on $T$ inside $B_R$,
$$
       A(w)\,d(\mathbf v-D\mathbf v)(w)+d\tau(w)=0,              \tag{5}
$$
where $A$ is uniformly injective on real vectors on $S\cup cS$ and
$$
 |\tau|(E)\le C\int_{S\cup cS}\int_{\gamma_w}
      1_E(z)\,|dz|\,d\big(|\mathbf v|+D|\mathbf v|\big)(w).       \tag{6}
$$
The exact equality of the leading matrices at coincident points of the two copies matters in (5).

Use row labels $m=1,-1,n,-n$, with the negative labels obtained by complex conjugation. For $l>n$ put $N=l+m$. Let
$$
 \begin{aligned}
 y_N(r)&=-\pi(r/2)^N Y_N(r)/(N-1)!,&
 g_N(r)&=N!(2/r)^N J_N(r),\\
 H_N^\pm(r)&=H_N^{(1,2)}(r),&
 h_N^\pm(r)&=(r/2)^N H_N^\pm(r)/(N-1)! .
 \end{aligned}
$$
For a triple $I$ of distinct labels use $B_m^I(l)$ for the signed cofactor in the third column obtained by adjoining a column to the rows
$$
                 (q_{|m|,b}y_N(a),-q_{|m|,a}\lambda^m y_N(b)).
$$
Denote the limits of the cofactors by $B_m^I$. Write $\sigma_m=\nu_m$ for $m>0$ and $\sigma_m=\overline{\nu_{-m}}$ for $m<0$.

Take order $N$ of row $m$ in (1). Eliminate the singular radial Bessel term between the two walls and then the two wall coefficients by the three-row determinant. By [equations (5), (6) and (8) of the crossing proof](plane-wave-terms-at-the-crossing.md), after multiplication by $l/b^l$ the resulting source term is
$$
 \sum_{m\in I}\int_S B_m^I(l)\frac lN h_N^{\operatorname{sgn}m}(|y|)
 \left[
   y^{-l}(b/y)^m y_N(a)g_N(b)
   -(cy)^{-l}(b/(cy))^m y_N(b)g_N(a)
 \right]d\sigma_m(y).                                           \tag{7}
$$
The other terms give an entire power series in $u$ when summed against $u^l$. Indeed the plane coefficients are bounded and gain the factor $(b/2)^N/N!$, and the regular Bessel coefficients of the outgoing terms are bounded by $C^N/(N-1)!$ from a fixed exterior trace. Deleting finitely many initial orders has no effect.

The limiting matrix acting on a real vector $v$, identified with two complex numbers $v_1,v_n$ and $v_{-j}=\overline{v_j}$, is
$$
              (A(w)v)_I=\sum_{m\in I} B_m^I
             \frac{-i\,\operatorname{sgn}m}{\pi}(b/w)^m v_m .   \tag{8}
$$
It is the **same** matrix at $w=y$ and $w=cy$, with opposite signs in (7). By [equation (6) of the rings proof](weak-arrays-on-incomplete-rings.md), $|A(w)v|\ge\epsilon_0|v|$ for a uniform $\epsilon_0>0$. In that calculation substitute $|w|$ for the radius and $\arg w$ for the angle. The only radius condition is $|w|>b^2/a$. The opposite signs of the two radial derivative ratios force the two unknowns of the limiting linear system to vanish. Uniformity follows by compactness.

## 3. Moving the integrals to the tree

For either contribution in (7), factor out $w^{-l}$ and the sign between the two terms. Its remaining matrix has the expansion, for any fixed $\eta>0$,
$$
           A(w)+\int_0^\eta e^{-lt}D_*(t,w)\,dt+O(e^{-\eta l}).
                                                                    \tag{9}
$$
The two kernels may differ. They are entire in $t$ and uniformly bounded on compact sets of $t$ for the indicated sources. Here and below $\eta$ can be taken as large as needed, before letting $l$ tend to infinity.

For details use the beta integrals of [the rings calculation, Section 3](weak-arrays-on-incomplete-rings.md). With $B=r^2/4$ the kernels in the expansions of $g_N,y_N$ after their leading ones are respectively
$$
 \sum_{p=1}^\infty\frac{(-B)^p e^{-t}(1-e^{-t})^{p-1}}{p!(p-1)!},
 \qquad
 \sum_{p=1}^\infty\frac{B^p e^t(e^t-1)^{p-1}}{p!(p-1)!}.
$$
They converge normally on compact complex sets. To get (9) with the indicated exponent, first use cutoff $4\eta$ in the beta integrals. For $y_N$ discard $p>N/2$ in the finite Bessel sum with superexponentially small error. The tail of the remaining integrals beyond $4\eta$ costs $O(e^{-2\eta N})$, since $e^{-Nt}e^t(e^t-1)^{p-1}\le e^{-Nt/2}$ there. On the bounded interval one can restore all kernel terms. The regular part of $h_N^\pm$ has superexponentially small size and its singular part is $\mp i y_N/\pi$. Shifts by $m$ multiply the kernels by $e^{-mt}$ and $l/N=1-m/(l+m)$ uses kernel $-m e^{-mt}$. Products use convolution from $0$ to $t$, which preserves entire dependence by integrating on the straight segment. Discarding total integration parameter above $\eta$ gives (9), uniformly since only bounded intervals and finitely many products occur.

Take $\eta$ so large that $|w|e^\eta>2R$ for all source points of both copies. The errors in (9) now sum to a holomorphic function on $B_R$. Put
$$
                  K(q)=\sum_{l\ge l_0}q^l=q^{l_0}/(1-q)
$$
with $l_0$ large enough for (7). For small $|u|$, the integral part in the generating series is
$$
             \int_0^\eta D_*(t,w)K\big(u/(we^t)\big)\,dt .        \tag{10}
$$
Replace the path of $t$ by the continuous lift of $z=we^t$ along $\gamma_w$ starting with $t=0$, followed by the straight segment from the final lifted value to $\eta$. This preserves (10). Indeed for $|u|<\min_{z\in T}|z|$ both paths lie in the half-plane $\Re t>\log(|u|/|w|)$ where the integrand is holomorphic. The final straight segment always has $|we^t|\ge R$ and contributes a holomorphic function on $B_R$. All the lifts stay in a bounded set since their lengths are bounded by the path lengths divided by $\min_T|z|$.

On the first part of the new path the integrand is $K(u/z)$ times a bounded matrix times $dz/z$. Integrating over the sources and adding both copies yields a measure $\tau$ satisfying (6). All integrations here are absolutely convergent for small $u$. Consequently
$$
               \int_T K(u/z)\,d\big(A(\mathbf v-D\mathbf v)+\tau\big)(z)
$$
extends holomorphically to $B_R$. Divide by $u^{l_0}$, removing the singularity at zero. This gives the Cauchy transform with kernel $1/(z-u)$ of the same measure multiplied by $z^{1-l_0}$. Its integral agrees with the extension throughout $B_R\setminus T$ by connectedness. It is locally integrable in $u$ by the local integrability of $1/|u|$ and agrees almost everywhere in the disk since $T$ has area zero. Taking the distributional $\bar\partial_u$ derivative gives (5). Explicitly $\bar\partial_u(1/(z-u))=-\pi\delta_z$, by integrating around a small circle. No mass occurs at the rim by (6) and the first-exit choice of paths.

## 4. Eliminating the sources

Set $\rho=|\mathbf v|+D|\mathbf v|$ and $\mu=\mathbf v-D\mathbf v$. From (5), (6), (8) and (2), for every $h>0$,
$$
 \epsilon_0\int e^{hs}\,d|\mu|
       \le C\int\int_{\gamma_w}e^{hs(z)}|dz|\,d\rho(w)
       \le \frac{C}{h\delta}\int e^{hs}\,d\rho .                  \tag{11}
$$
We prove that the last integral is bounded by a constant times the first integral without $\epsilon_0$, **independently of $h$**.

If the length of the overlap is zero, (6) gives $|\tau|\ll\mathcal H^1$, hence $|\mu|\ll\mathcal H^1$. On $S$ one has $\mathbf v=\sum_{j=0}^{J}D^j\mu$ restricted to $S$ for any $J$ with $c^{J+1}\min_S|y|>\max_S|y|$, by telescoping. Therefore $\mathbf v$ and $D\mathbf v$ are also absolutely continuous with respect to length. They are mutually singular since their supports overlap only on a length-zero set. Thus $\rho=|\mu|$.

Under the first alternative of (3), let $P_S$ restrict measures to $S$. In weighted total variation with weight $e^{hs}$, $D$ on measures supported on $S$ has norm at most one. Write
$$
        \mathbf v=P_S\mu+P_S D\mathbf v
                  =\sum_{j=0}^J (P_S D)^j P_S\mu .
$$
The final equality follows from the same radial cutoff. Thus $\int e^{hs}\,d\rho\le 2(J+1)\int e^{hs}\,d|\mu|$. Restriction at **each** step ensures (3) is used only on $S$.

Now take $h$ sufficiently large in (11). It forces $\mathbf v=0$. With no exterior sources the plane-wave atom test following [equation (6) of the first variation proof](plane-wave-terms-at-the-crossing.md) applies directly. In the triples $(-1,1,n)$ and $(-n,1,n)$ divide by the first row multiplier. Its smaller shifted order makes the other two multiplier ratios tend to zero. Thus the positive Fourier coefficients of each reflected conjugate measure tend to zero. Their Cesàro averages after translation recover each point mass by dominated convergence. This proves the theorem.

**What worked.** In (10) the path may be bent because only the germ at zero needs to agree. The choice of exit in (4) controls cancellation between coincident sources of the two copies. The [checks](check_branching_sources.py) compare two choices of integration path and test the weighted elimination on overlapping radial segments.

**Limit.** A full ring separating the origin from the outside need not admit these paths. The statement concerns the two-wall linear equations (1). For actual incident plane waves one must first justify a reduction to those equations.
