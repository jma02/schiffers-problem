# Divergent second ratios in even dimensions

We use the [general complex infinity theorem](complex-infinity-all-dimensions.md) and the [odd-dimensional proof](odd-null-infinity.md). Suppose $n\ge2$ is even. For a joint hypersurface germ continued along an escaping path with
\[
 X/\lambda\to h,\qquad h^2=0,\qquad d\cdot h\ne0,
\]
one cannot have $|X^2/\lambda|\to\infty$.

Here the continuation on the final coordinate product is within one irreducible common hypersurface on the log cover. This includes continuation of a single germ, and allows singular points. We do not permit switching between unrelated components at their intersections. The obstacle itself is arbitrary in the admissible class, with no connectedness condition on the solid.

There are two difficulties relative to odd dimensions. The radial Hankel factors no longer have terminating expansions, and a change of the log sheet can be arbitrarily large. We construct a single analytic equation of controlled growth which contains all the joint hypersurfaces for fixed relative layer shifts. We then bound the actual turns on a stopped path.

## 1. Exact transfer from one radius

Use the coordinates of §1 of the odd-dimensional proof:
\[
 \xi=d\cdot X,\quad r^2=X^2,\quad s=\xi/r,\quad v=\xi/r^2,\quad
 Y=X/\xi=F(s^{-2},\beta),\quad r=s/v,\quad \xi=s^2/v.
\]
The tail has $|s|\to\infty$, $v\to0$, and $\beta$ tending to an interior value of its chart. Write $p=(n-1)/2$ and $\nu=(n-2)/2$. In the product $|s|>s_0$, $0<|v|<v_0$, $\beta$ in a small ball, use one logarithm of $r$. Each source distance has the form $r D_y$ with
\[
                D_y=(1-2vY\cdot y+v^2 y^2/s^2)^{1/2}
\]
near one, with a fixed additional integer $m_j$ of half-turns on source component $j$. Indeed the small logarithms of the $D_y$ are single valued, so these offsets are constant along the lifted tail.

Let $G$ have columns consisting of $\sqrt r H^{(1)}_\nu(kr)$ and $\sqrt r H^{(2)}_\nu(kr)$, respectively, with the derivatives in the second row. Thus
\[
             \partial_r G=M(r)G,\quad
             M=\begin{pmatrix}0&1\\-k^2+(\nu^2-1/4)/r^2&0\end{pmatrix},
             \qquad \det G=\Delta\ne0 .
\]
The determinant is constant by the Bessel Wronskian. With $E=e^{ik\xi}$ the totals are
\[
                   U=E+r^{-p}A,\qquad U^*=E^{-1}+r^{-p}B,            \tag{1}
\]
where $A,B$ are linear forms in the four entries of $G$. Their coefficients are holomorphic through $v=0$ and bounded by $\exp(C|s|)$ on smaller products.

In fact transfer $G$ from $r$ to $rD_y$ along the straight segment using $M$. Its length is $O(|s|)$ and its complex displacement is holomorphic through $v=0$. The matrix at each point on the segment is bounded and holomorphic through $v=0$ by its formula in $1/r$. The integral series gives the asserted bound, uniformly in the source. Use the first row of the transfer and the factor $D_y^{-p}$. The half-turns of $s_1^{-\nu}H^{(1,2)}_\nu(ks_1)$ at $s_1=rD_y$ replace the direct columns by combinations with weights
\[
                    (1-m_j,-m_j),\qquad (m_j,1+m_j)
\]
respectively. This follows by the integer-order logarithmic series. Integrating against the physical densities including the kernel constants gives (1).

## 2. A common analytic equation for all log shifts

We prove there is an $H(s,v,\beta)$ holomorphic through $v=0$, bounded by $\exp(C|s|)$, with $H(s,0,\beta)\not\equiv0$, vanishing on every joint hypersurface for these offsets. All products below can be shrunk by increasing $s_0$, decreasing $v_0$ and shrinking the companion ball about its limiting point.

### Differential identities on a curve

Let $K_0$ be the fraction field of the ring of germs on such products of holomorphic functions through $v=0$ with the indicated exponential bound, with constants allowed to depend on the germ. It is stable under the commuting partial derivatives at fixed $\beta$
\[
 \partial_r=-v\partial_s-(2v^2/s)\partial_v,\qquad
 \partial_\xi=(v/s)\partial_s+(v^2/s^2)\partial_v
\]
by Cauchy estimates. These are the derivatives at fixed $\xi$ and fixed $r$, respectively.

At a generic smooth point of any joint hypersurface, fix $\beta$ and take a regular curve on the hypersurface in the remaining two coordinates. The constant rank theorem applied to the $\beta$ projection gives such a curve, since its fibers have dimension at least one. Parametrize by $r$ or by $\xi$. To allow both choices use two polynomial rings over $K_0$, with four indeterminate entries of $G$ and countably many indeterminates $l_0,l_1,\ldots$. In each equip the ring with the derivation
\[
 D|_{K_0}=\alpha\partial_r+\gamma\partial_\xi,\qquad
 DG=\alpha M G,\qquad D l_j=l_{j+1},
 \qquad (\alpha,\gamma)=(1,l_0)\ \text{or}\ (l_0,1).
\]
The $l_j$ model the derivatives of the remaining graph coordinate, starting with its first derivative. Generate a differential ideal by
\[
 \det G-\Delta,\quad AB-r^{2p},\quad
 DA-(p\alpha/r+ik\gamma)A,\quad
 DB-(p\alpha/r-ik\gamma)B .                                       \tag{2}
\]
Indeed on a curve of joint zeros these equations and all their successive derivatives hold directly by (1).

### Formal reduction of the radial equation

Embed $K_0$ in the formal Laurent field in $v$ with coefficients meromorphic germs in $(s,\beta)$ on the corresponding exterior products. This is injective by the Taylor expansion at $v=0$. The two partial derivatives still act by the formulas above. It suffices to prove that the ideal containing (2) and their derivatives is the whole polynomial ring after this scalar extension, by faithful flatness of a field extension.

There is a formal matrix
\[
     P(r)=\begin{pmatrix}1&1\\ik&-ik\end{pmatrix}+O(r^{-1}),\qquad
     P'=MP-P\,\mathrm{diag}(ik,-ik),\qquad \det P=-2ik .
\]
Indeed substitute $e^{\pm ikr}\sum_{j\ge0}c_jr^{-j}$ into the scalar radial equation, taking $c_0=1$. At order $r^{-j-2}$ the coefficient for $c_{j+1}$ is $\mp2ik(j+1)$, giving a unique recursion. The second row comes from differentiation with the exponential factored out. The determinant is constant by the displayed matrix equation. We use formal series only. Put $G=P\binom{x}{y}$ with two row vectors $x,y$. In this notation
\[
 Dx=ik\alpha x,\quad Dy=-ik\alpha y,\qquad
 A=a\cdot x+b\cdot y,\qquad B=e\cdot x+c\cdot y .
\]
All four coefficient vectors have nonnegative $v$-order. The two determinants $\det(b,e)$ and $\det(a,c)$ are **units in the formal power series ring**.

To see this, put $\omega=X/r=sF(s^{-2},\beta)$, so $\omega^2=1$. The limiting transfer at $v=0$ acts on the two constant columns of $P$ with first entries $\exp(\mp ik\omega\cdot y_{\rm src})$, since the displacement tends to $-sY\cdot y_{\rm src}$. For real $\omega$ write $F_j(\omega)$ for the Fourier integral of the $j$th outgoing density against $\exp(-ik\omega\cdot y_{\rm src})$, absorbing any common kernel factor. Put $F_{\rm tot}=\sum F_j$, $F_m=\sum m_j F_j$. Up to a common nonzero factor, $\det(b,e)$ at leading order is
\[
 (F_{\rm tot}-F_m)(\overline{F_{\rm tot}}+\overline{F_m})+F_m\overline{F_m}
\]
evaluated at $-\omega$, by the two half-turn weight pairs. For $\det(a,c)$ use $\omega$. The real part is $|F_{\rm tot}|^2$, not identically zero since the measured column is nonzero. These identities at real angles test holomorphic Fourier integrals on the connected complex unit quadric, with the reflected density used for the conjugates. The $(s,\beta)$ chart parametrizes an open part of this quadric, since $s=d\cdot\omega$. Hence the leading determinants are nonzero as meromorphic coefficient functions. They need not be nonzero at every angle.

### Contradiction in a differential field

If the extended ideal is proper, take a minimal prime above it. This prime is stable under $D$, including for this polynomial ring in infinitely many variables. Indeed localize at the prime. The radical of the localized ideal is the localized prime and is differential in characteristic zero. If $f^N$ is in the ideal, differentiating $N$ times leaves $N!(Df)^N$ modulo $(f)$, which gives the radical assertion. Contract back. Pass to the fraction field of the resulting integral domain.

Here $\det\binom{x}{y}=\Delta/(-2ik)\ne0$. Each projective row ratio, obtained by dividing by a nonzero entry of that row, is killed by $D$. Adjoin a maximal algebraically independent selection of these ratios to the formal base as indeterminates constant for both partial derivatives. Both row directions are now algebraic over this enlarged base. We can write
\[
                    x=L u,\qquad y=L^{-1}w
\]
where $u,w$ are algebraic over it, using the known determinant to fix their relative scales. The identity $AB=r^{2p}$ makes $L$ algebraic too. In fact if $L$ were transcendental, comparing the powers $L^2,L^{-2},1$ would give
\[
  (a\cdot u)(e\cdot u)=(b\cdot w)(c\cdot w)=0,\qquad
  (a\cdot u)(c\cdot w)+(b\cdot w)(e\cdot u)=r^{2p}.
\]
If the first summand is nonzero, $e\cdot u=b\cdot w=0$. Take perpendicular vectors to $e,b$ and scale to the prescribed determinant using the unit $\det(b,e)$. The product $(a\cdot u)(c\cdot w)$ is unchanged by reciprocal rescaling and has nonnegative $v$-order, incompatible with $r^{2p}$. The other summand is zero in this case. The second possibility uses the unit $\det(a,c)$ in exactly the same way.

Every nonzero algebraic element $f$ of this enlarged Laurent field has both logarithmic partial derivatives of strictly positive $v$-order. More precisely embed the finite collection of algebraic elements in Puiseux series with algebraically closed coefficient field, taking the selected independent ratios to be new coefficient indeterminates. The rational function extension embeds by expanding denominators in $v$. Characteristic zero gives unique extensions of the partial derivatives to the algebraic elements, agreeing with termwise differentiation in these series. Each partial raises the order by at least one, by its explicit formula. In the full quotient field the action on the algebraic subextension is $D=\alpha\partial_r+\gamma\partial_\xi$ by uniqueness of differentiation of algebraic relations, even if $\alpha,\gamma$ themselves belong to a larger field.

Choose a nonzero $x_j$. The two equations
\[
 \begin{split}
 (\partial_r\log x_j-ik)\alpha+(\partial_\xi\log x_j)\gamma&=0,\\
 (\partial_r\log A-p/r)\alpha+(\partial_\xi\log A-ik)\gamma&=0
 \end{split}
\]
have determinant with constant term $(-ik)^2$, so $\alpha=\gamma=0$. This is impossible in either curve chart.

We have proved that one belongs to the differential ideal for each of the two choices of graph coordinate. Each identity for one uses only finitely many differentiated equations and finitely many denominators in $K_0$. Clear the denominators to obtain a nonzero holomorphic function of $(s,v,\beta)$ of the stated growth, vanishing on every regular joint curve using that choice of coordinate. The identities after clearing are identities of holomorphic coefficients, hence also hold at zeros of the denominators. Multiply the two functions. Density of the generic smooth points gives vanishing on the joint hypersurfaces. Divide out the largest common power of $v$, preserving the growth bound on smaller products by the maximum principle. This gives $H$. The formal fundamental matrix was used only to rule out a proper ideal. The cleared identity is over the original convergent coefficient ring.

## 3. Projecting the sheets

Let $Z$ be the reduced projection of the continuing irreducible common hypersurface on the log cover of $r$. It is a closed analytic union of local factors of $H$ on $v\ne0$. In fact on each small simply connected coordinate ball take its disjoint lifts. On a lift the common component is a union of whole local factors by equality of dimensions and the identity theorem, and there are only finitely many factors after shrinking the ball. If two determinations on this component share an open hypersurface piece, subtracting gives zero logarithmic jumps there. They vanish on the entire component by irreducibility. Then all determinations satisfy the identities there and we can use bounded local turns. Otherwise projection is generically one-to-one and integration over the lifted component counts each projected piece once. Lower-dimensional intersections do not affect volume.

For fixed compact $(s,\beta)$ ranges, $Z$ stays away from $v=0$. Otherwise one local irreducible factor of $H$ through a cluster point carries a joint piece on some determination. Continue the two identities along that factor off $v=0$, lifting the log along paths. Its regular locus off $v=0$ is connected locally as an irreducible germ. Take a generic analytic curve through the cluster point in the factor with $v$ nonconstant, regular in the factor off its center. Such a curve exists since $H(s,0,\beta)$ is not identically zero. On it $r=s/v$ has a pole. Along an inverse access with $r$ large positive real the continuing logarithm has fixed turn number. All $r_y-r=O(1)$ there because $s$ stays bounded. The large-real-argument Hankel bounds, allowing these fixed shifts, give $W,W^*=O(r^{-p})$, contradicting $WW^*=1$.

At any point on the chosen cover the direct Hankel estimates on a bounded range of arguments and the integer turn formula give
\[
         |\Im\xi|\le C\big(|r|+\log(2+|\Im\log r|)\big).             \tag{3}
\]
The source distances have moduli comparable to $|r|$ and one can also use the absolutely convergent regular and logarithmic series. We require a bound on the turns only up to the first hitting of $|\xi|=T$ along a fixed tail. The initial determination on that tail is fixed. Until the hit, $|s|\le C\sqrt T$, $|v|\ge c/T$ by $\xi=s^2/v$. If the jumps vanish on the component no turn bound is needed. Otherwise each full turn crosses the same ray on a new sheet when counting successively larger positive or negative argument levels. At those points take balls in $(s,v,\beta)$ of radius $c'/T$. The tail starts sufficiently far inside the product that these balls stay in it, and $r$ stays in a small sector about the ray on each ball.

Each distinct level contributes volume at least $c'' T^{-2(n-1)}$ by analytic volume monotonicity. No open pieces on distinct levels overlap, by the preceding jump alternative on that sector. The total unscaled volume of the divisor of $H$ in this region is $O(T^{3/2})$ by summing the scaled divisor bound of [§3 of the odd-dimensional argument](odd-null-infinity.md) over dyadic $s$-annuli. Only one coordinate is scaled. Thus on the stopped tail
\[
                       |\Im\log r|\le M=T^{2n+2}                    \tag{4}
\]
for all sufficiently large $T$.

## 4. Counting the change in the incident coordinate

Use scaled base $b=(\tau,\beta)$, $\tau=s/R$, on nested fixed annuli with innermost $1\le|\tau|\le2$. We use the complex area forms of [the general proof](complex-infinity-all-dimensions.md). On smaller products the bounds proved by Poincaré–Lelong and Jensen in the [odd case, §3](odd-null-infinity.md) apply to the projected $Z$:
\[
 \int_{Z,\,|v|<v_1}(\omega_b+\omega_v)^{n-1}\le CR,\qquad
 \int_{Z,\,|v|<2\delta}\omega_b^{n-1}\le CR/\log(1/\delta)
                                                                    \tag{5}
\]
for $0<2\delta\ll v_1$. We will also use
\[
                \int_{Z,\,|v|<v_2}\omega_{\log v}\wedge\omega_b^{n-2}
                        \le CR^2,\qquad v_2<v_1 .                    \tag{6}
\]
Here $\omega_{\log v}$ uses $dv/v$ and is single valued. Jensen bounds the sum of $1+|\log|v||$ over roots in a fixed smaller $v$-disk for almost every base point by $CR+C\log^-|H(R\tau,0,\beta)|$. This upper bound has local $L^2$ norm $O(R)$. Indeed the scaled logarithms divided by $R$ have local upper bounds and local $L^1$ bounds as in the proof of (5). Choose a center with controlled lower value in any small subball. On every complex line through that center the one-variable subharmonic restrictions have uniform local $L^2$ bounds on smaller concentric disks. To see this use the disk Riesz formula on an intermediate circle. The common upper and center lower bounds control the interior Riesz mass by Jensen. Translated logarithms have bounded local $L^2$ norm, and the remaining harmonic part is controlled by Harnack applied to its difference from an upper bound. Integrating over lines in polar coordinates and using a finite cover proves the assertion. Therefore the integral of $(\log |v|)^2\omega_b^{n-1}$ over $Z$ is $O(R^2)$ by bounding the sum of squares by the square of the sum. Use $i\partial\bar\partial(\log|v|)^2=\omega_{\log v}$ and integrate by parts with fixed base and $v$ cutoffs. On the support of derivatives of the $v$ cutoff the logarithm is bounded, so (5) handles those terms. Section 3 justifies integration away from $v=0$ for each fixed annulus. This proves (6).

In the unique-lift case use a smooth cutoff in $\Im\log r/M$, equal to one through absolute value two and supported below four. In the zero-jump case omit this cutoff and use bounded local turns. The following regularized logarithm handles the growth error in (3) even on the small annuli:
\[
                 A_0=B_0 R\log T,\qquad
                 w=\frac R2\log\big(1+(\xi/A_0)^2\big).
\]
Choose $B_0$ large and the starting threshold for $R$ large. On the cutoff support, (3) implies $|\Im\xi|\le C(|\xi|+A_0)/R$ since $|r|=|\xi/s|$. Thus the log argument lies in a sector of angle $C'/R$ about the positive ray. Use its principal branch, giving $|\Im w|\le C''$ uniformly. It suffices that this function be holomorphic on an open neighborhood of the relevant part of the hypersurface.

Applying the integration by parts of [the odd case, §4](odd-null-infinity.md) to $(\Im w)^2$ with base, $v/\delta$ and turn cutoffs gives the bound
\[
 \int_{\rm inner}\omega_w\wedge\omega_b^{n-2}
 \le \frac{CR}{\log(1/\delta)}
   +C\delta^{-2}\int_{Z,\,\delta<|v|<2\delta}\omega_v\wedge\omega_b^{n-2}
   +\frac{CR^2}{M^2}.                                                \tag{7}
\]
The inner range has $|v|<\delta$ and turns through $2M$ if needed. The intermediate integral is on the enlarged base, restricted to the support in turns. The last term uses (6) and $d\log r=d\tau/\tau-dv/v$. Mixed cutoff derivatives are controlled by the corresponding two squared forms. The lifted cutoffs have compact support on the relevant enlarged charts by §3. The projection multiplicity for these integrals is one almost everywhere.

For $R\ge C_3\log T$ with $C_3$ sufficiently large, $|\xi|/A_0\ge2$ throughout the fixed $v$-disk. Now
\[
              \frac{dv}{v}=2\frac{d\tau}{\tau}
                   -\frac{dw}{R(1-e^{-2w/R})}.
\]
Hence the middle term of (7) is bounded by $CR/\log(1/\delta)$ plus $C/R^2$ times the $w$ energy on its cutoff annulus. This latter energy is $O_\delta(R)+O(R^2/M^2)$ by applying (7) with a larger fixed cutoff on $v$ and enlarged turn cutoff, and using (5). The same growth estimate for the log is valid on any fixed enlargement in turns. By (5) the full Euclidean hypersurface volume in $(b,w)$ on the inner range obeys
\[
       C R/\log(1/\delta)+O_\delta(1/R)+O(R^2/M^2).                   \tag{8}
\]
For $R<C_3\log T$ we need only $O_\delta(R)+O(R^2/M^2)$ from (5) and (7).

## 5. Contradiction on the stopped path

Between the last preceding hit of $\sqrt T$ and the first hit of $T$ by $|\xi|$, the attained $\log|\xi|$ values cover an interval of length $(\log T)/2$. On this path segment $|\xi|/A_0\ge c\max(\sqrt T/R,R)/\log T\to\infty$ uniformly, by $|\xi|=|s|^2/|v|$. Take $T$ large enough for $|v|<\delta/4$ and the smallest companion ball on this segment. The turn bound (4) is valid.

A fixed small ball in $(b,w)$ about each path point in the dyadic range $R\le|s|\le2R$ is a legitimate local volume chart. Indeed
\[
                   \xi=\pm A_0\sqrt{e^{2w/R}-1},\qquad v=s^2/\xi
\]
on a chosen inverse. The base stays in a slightly enlarged chart, $|v|<\delta$, and the log turn changes by a bounded amount. The inverse image of the joint hypersurface is relatively closed in the ball. Distinct centers separated in $\Re w$ by more than twice the ball radius cost disjoint positive amounts of volume by analytic monotonicity. This remains true if inverse signs differ since the balls are disjoint in the displayed coordinates and volume is bounded by the integral over the lifted chart. A maximal separated collection suffices. Each bin of bounded width in $\Re w$ covers an interval of length $O(1/R)$ for $\log|\xi|$, by bounded $\Im w$ and
\[
             d\log\xi/dw=1/[R(1-e^{-2w/R})].
\]
This derivative bound holds on the entire bin rectangle for the path values since $|\xi|/A_0\to\infty$ there. The two inverse signs give the same modulus.

By (8) the length of the cover per large dyadic annulus is at most
\[
        C/\log(1/\delta)+O_\delta(R^{-2})+O(R/M^2).
\]
For small annuli the cost is $O_\delta(1)+O(R/M^2)$. There are $O(\log T)$ annuli through $C\sqrt T$ and only $O(\log\log T)$ small ones. Thus the total length is at most $C\log T/\log(1/\delta)+O_\delta(\log\log T)$, impossible on choosing $\delta$ sufficiently small and then $T$ large. This proves the theorem.

Together with [the contact theorem](analytic-contacts-at-infinity.md), this excludes an accessible meromorphic end of a continued rival hypersurface in even dimensions when the leading pole vector pairs nontrivially with $d$ and the true wall is analytic. For arbitrary $C^2$ walls the finite, nonanalytic contact case remains, as do paths with oscillating second ratio and the problem of finding any accessible path.
