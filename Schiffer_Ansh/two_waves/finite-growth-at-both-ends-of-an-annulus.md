# Nested planar walls with finite growth at both ends of the annulus

Let $K,W$ be bounded planar Jordan domains with $\overline K\subset W$. Let $F$ map $a<|t|<b$ conformally onto the gap $W\setminus\overline K$, with the inner circle going to $\partial K$. Suppose $F$ is regular and one-to-one on a neighborhood of the closed annulus, continues holomorphically to $\mathbb C^*$, and for some finite $C,N>0$ satisfies
$$
        \log^+|F(t)|\le C(1+|t|^N+|t|^{-N}).                        \tag{1}
$$
Allow any common auxiliary obstacle $A$ consisting of finitely many separated bounded Jordan domains outside $\overline W$ with positive gaps, or take $A$ empty. Require the usual admissibility conditions on both obstacles, including $C^2$ walls and connected exteriors.

**Theorem.** For every $k>0$ and every $d\in S^1$, the full complex sound-soft far fields satisfy
$$
                u^\infty_{A\cup K}(\cdot,d)\ne
                u^\infty_{A\cup W}(\cdot,d).
$$
In particular the two prescribed waves distinguish the obstacles separately. Condition (1) allows essential singularities at **both** ends. For instance take
$$
               F(t)=t+\epsilon e^{t+1/t}
$$
on any fixed closed annulus with $0<a<b<\infty$, for sufficiently small nonzero $\epsilon$. On a slightly larger closed annulus the divided difference of the exponential term extends continuously to the diagonal and is bounded on the compact product. This gives injectivity and regularity.

The [earlier argument for a meromorphic end](two-zeros-at-an-essential-end.md) allows arbitrary growth at the other end. We handle the case where neither end is meromorphic under (1). Two ingredients are useful. At complex points where both projected coordinates are large, the plane wave prevents either coordinate from dominating in a growing phase sector. The only remaining angular behavior forces a self-intersection of a continued zero curve with incompatible tangent slopes.

## 1. The coordinate supplied by the physical fields

Assume a matching wave exists. Rescale the parameter so $b=1$ and put $L=-2\log a>0$. By the meromorphic-end result assume both ends of $F$ essential. We use [the surface construction for a continued annulus](one-component-of-a-continued-annulus.md), which applies to the common auxiliary components as well. It provides holomorphic maps
$$
 G:\mathbb C^*\to\mathbb C^*,\qquad H:\mathbb C^*\to\mathbb C,\qquad
 F=H\circ G,\qquad H(\xi)=c\xi+c_0+O(1/\xi)\quad(\xi\to\infty),
 \quad c\ne0.
$$
The winding of $G$ around zero on a parameter circle is $m=0$ or $1$. On the annulus $G$ is the physical section applied to $F$. In particular its images of the parameter circles are positively oriented Jordan curves. This last sign follows because the section is injective on the exterior of the exceptional component and fixes infinity, by the filling argument in Section 2 there. It carries the exterior side of a Jordan curve to the exterior side. The orientation persists at the two rims by regularity, or one can compute the turning on interior circles and take limits since $F'=H'(G)G'$ does not vanish at the rims.

Since $|G|\le C'(1+|F|)$, we have
$$
   G(e^z)=e^{\ell(z)},\qquad
   \ell(z)=c_*+mz+P(e^z)+Q(e^{-z})                                \tag{2}
$$
for polynomials $P,Q$ without constant term. Indeed $G(t)t^{-m}$ has a single-valued holomorphic logarithm on $\mathbb C^*$. The real part of that logarithm has constant circular mean and is bounded above by the right side of (1) with a changed constant. Its absolute circular mean is therefore $O(1+r^N+r^{-N})$. If the logarithm has Laurent coefficients $c_j$, twice the Fourier coefficient of its real part at $j>0$ is $c_j r^j+\overline{c_{-j}}r^{-j}$. Taking $r\to\infty$ and $r\to0$ excludes indices $j>N$ at both ends. The polynomial $P$ is nonconstant since otherwise $G$ is finite nonzero or tends to infinity like a linear function at infinity, and $F$ is meromorphic there.

For a holomorphic function $f$ write $f^\#(z)=\overline{f(\bar z)}$. The [entire continuation in logarithmic coordinates](annulus-with-an-entire-positive-part.md), Section 1, gives a nonzero entire function $\mathcal T(Z,Y)$ in two independent variables, representing the total field on the surface. Write $h(Z)=H(e^Z)$. We have
$$
\begin{aligned}
 \mathcal T_{ZY}&=-(k^2/4)h'(Z)(h^\#)'(Y)\mathcal T,\\
 \mathcal T(Z+2\pi i,Y-2\pi i)&=\mathcal T(Z,Y),\\
 \mathcal T(\ell(z),\ell^\#(2\log r-z))&=0,\qquad
                  z\in\mathbb C,\quad r=a,1 .                      \tag{3}
\end{aligned}
$$
The equation and period come from the real slice $Y=\bar Z$. For the zero identities first use $\Re z=\log r$ and then the identity theorem. Only the continuation step of the cited section is used here. It requires $H$ holomorphic on $\mathbb C^*$ and a real analytic solution on that surface, both supplied by the surface construction.

For $\Re Z,\Re Y$ sufficiently large, with unrestricted imaginary parts, the physical Green formula gives
$$
 \mathcal T(Z,Y)
  =\exp(\beta h(Z)+\gamma h^\#(Y))
    +O\left((1+|Z|+|Y|)\exp(C e^{(\Re Z+\Re Y)/2})\right),           \tag{4}
$$
where $\beta=ik(d_1-i d_2)/2$, $\gamma=ik(d_1+i d_2)/2$ for the components of the single direction $d$. Indeed the section is the inverse of $H$ near infinity. On a large fixed source circle the continued squared distance has the form $(h(Z)-s)(h^\#(Y)-\bar s)$. Its physical logarithm is $Z+Y+\log|c|^2$ plus bounded terms from the two small logarithms. As in Section 3 of the cited proof, the Hankel series and its source derivative give the bound by summing terms dominated by a constant times $(1+j)^2 C^{j+1} e^{j(\Re Z+\Re Y)}/(j!)^2$ with the displayed logarithmic factor. The formula extends from the real slice to the product of the two right half-planes. We use the actual lifts in (3), so the prefactor in (4) costs at most a power of $|e^z|$ for $\Re z$ large and bounded $\Im z$.

## 2. The negative polynomial cannot be absent

Suppose $Q=0$. If $m=0$, then $G$ has a nonzero limit at zero and $F$ extends there. We therefore have $m=1$. Write $p=\deg P$ and let $A_p\ne0$ be its leading coefficient. We claim
$$
              \log^+|H(\xi)|\le C(1+|\log|\xi||)^{C}
                              \quad(0<|\xi|\le1/2).                \tag{5}
$$
Indeed for any sufficiently large $s=\log(1/|\xi|)$, solve
$$
                c_*+\log t+P(t)=-s+i\arg\xi
$$
with bounded $\arg\xi$ on the right. On a disk of radius $\epsilon s^{1/p}$ around one root of $A_p t^p=-s$, choose a bounded-argument logarithm. For a small fixed $\epsilon$, the leading equation has modulus at least $c_\epsilon s$ on the rim and the omitted terms are $o(s)$. Rouché's theorem gives a solution there. Since $G(t)=\xi$, (1) applied to $F(t)$ proves (5).

Put $\mathcal V(z,v)=\mathcal T(\ell(z),\ell^\#(v))$ and $J(z)=F(e^z)$. We recall the rectangular estimate (5) of the [two-line calculation](annulus-with-an-entire-positive-part.md). For fixed $v_0$, $X\ge1$ and bounded $\theta$,
$$
 \log^+|\mathcal V(X+i\theta,v_0)|
   \le C(1+X)(1+\sqrt{D_1D_2}),
\quad
 D_1=1+\int_0^X |J'(x+i\theta)|\,dx,\quad
 D_2=1+\int_0^{X+L}|J'(-x+i\theta)|\,dx .                         \tag{6}
$$
This estimate only uses the equation with product coefficient $-(k^2/4)J'(z)(J^\#)'(v)$ and the two zeros $v=-z,-z-L$. It follows by propagating across rectangles of width at most $L$, where the ordered integrals in the two variables supply two factorials. No pole bound on $F$ was used to obtain (6).

Take $R=e^X$ and choose $\theta_0$ with $A_p e^{ip\theta_0}=|A_p|$. For $\theta=\theta_0+O(R^{-p})$ one has $\Re\ell(X+i\theta)=(|A_p|+o(1))R^p$. Choose the bounded adjustment so that $\beta c\exp(\ell(X+i\theta))$ is positive real. Indeed the derivative of $\Im\ell$ in angle equals $(p|A_p|+o(1))R^p$ uniformly on such intervals. Fix $v_0$ with $\Re\ell^\#(v_0)$ sufficiently large. Then (4) gives
$$
             \log|\mathcal V(X+i\theta,v_0)|
                          \ge \exp((|A_p|+o(1))R^p).
$$
On the whole positive radial segment $\Re\ell(x+i\theta)$ is bounded below independently of $R$, by dominance of the leading term at large $x$. Thus $h'$ there is bounded by $C(1+e^{\Re\ell})$ and $D_1\le\exp((|A_p|+o(1))R^p)$. On the negative segment $\Re\ell(-x+i\theta)=-x+O(1)$, so (5) and Cauchy's estimate in fixed small disks give $D_2\le\exp(C(1+X)^C)$. The right side of (6) is at most $\exp((|A_p|/2+o(1))R^p)$, a contradiction.

## 3. Aligning the two polynomial parts

Both $P,Q$ are now nonconstant. Use the two zero identities in (3) at $t=e^z$, $|t|=R\to\infty$, with bounded arguments. At a fixed rim $r$ put
$$
 Z=\ell(z),\qquad Y=\ell^\#(2\log r-z),\qquad
                 B_r(t)=Q^\#(t/r^2).
$$
Then
$$
         Z=P(t)+O(\log R),\qquad Y=B_r(t)+O(\log R).                \tag{7}
$$
We give the precise growth test used below. Suppose along a sequence both real parts are at least $c_1R^\delta$ and differ by at least $c_1R^\delta$ for some $\delta>0$. Suppose the polynomial governing the larger real part has degree $s$ at least as large as the other degree. This is impossible. If $Z$ is larger, perturb $t$ by $O(R^{1-s})$ so that $\beta c e^Z$ is positive real. Indeed on a disk of radius $D R^{1-s}$ the linear part of $P$ around $t$ covers a disk of fixed large radius for sufficiently large fixed $D$, and the nonlinear remainder and change of the logarithm are $o(1)$. Both complex coordinates change by at most a bounded amount. The logarithm of the modulus of the plane term in (4) is now at least $c_2 e^{\Re Z}$, while the logarithm of the error bound is $o(e^{\Re Z})$. This contradicts (3). For $Y$ larger use $\gamma\bar c e^Y$.

Let $p=\deg P$ and $q=\deg Q$. On the angular circle the positive sets of the two leading real harmonics both have length $\pi$. If they are disjoint, the two must have the same zero set and opposite signs, hence $p=q$ and the leading coefficients are negative real multiples of one another. If $p\ne q$, an open overlap gives the forbidden growth test on a fixed ray, with the higher degree larger. If $p=q$ and the positive sets overlap, their leading real parts must coincide on the overlap and hence everywhere, since otherwise the growth test again applies. Coincidence of the leading coefficients is possible for at most one of $r=a,1$ because $B_r$ has leading coefficient $\overline{Q_p}r^{-2p}$. The overlap does not depend on $r$. Using the other rim excludes it.

Thus $p=q$ and for each $r$ the leading term of $B_r$ is $-\lambda_r$ times that of $P$ with $\lambda_r>0$. In fact
$$
                         B_r=-\lambda_r P .                         \tag{8}
$$
Otherwise let $D=B_r+\lambda_r P$ have degree $j$ with $0<j<p$. On the $2p$ rays where the leading real part of $P$ vanishes, the leading real part of $D$ is positive on at least one. Its values at unit radius sum to zero by equally spaced sampling and cannot all vanish since $j<p$. Let the positive value be $d_0$. Choose angles tending to that ray so that $\Re P(t)=\epsilon R^j$ for a small fixed $\epsilon>0$. This is possible by the simple angular zero of the leading harmonic, applying the intermediate value theorem after division by $R^p$. Then $\Re B_r(t)=(d_0-\lambda_r\epsilon+o(1))R^j$. Choose $\epsilon$ so $d_0-\lambda_r\epsilon>2\epsilon$. The growth test with equal polynomial degrees gives a contradiction.

Comparing coefficients in (8) at $r=a,1$ shows there is just one nonzero power in $P$. Indeed each such power $i$ would require $\lambda_a/\lambda_1=a^{-2i}$. After rotating the parameter and changing $c_*$ in (2), the only possibility is
$$
                  \ell(z)=c_*+mz+A e^{pz}-B e^{-pz},
                   \qquad A,B>0 .                                  \tag{9}
$$

## 4. The remaining curve intersects itself at incompatible slopes

Choose either rim $r$ for which $u=A r^p$ and $v=B r^{-p}$ differ. At least one works. In the shifted parameter $z=\log r+s$, the pair in (3) becomes
$$
 Z=c_*+m\log r+ms+u e^{ps}-v e^{-ps},\qquad
 Y=\bar c_*+m\log r-ms+u e^{-ps}-v e^{ps}.
$$
Write $S=(Z+Y)/2$ and $D=(Z-Y)/2$. Up to additive constants,
$$
                  S=(u-v)\cosh(ps),\qquad
                  D=ms+(u+v)\sinh(ps).                             \tag{10}
$$

At any zero of the nontrivial $\mathcal T$, the first nonzero homogeneous Taylor term in the two displacements is
$$
                         c_1(\Delta Z)^j+c_2(\Delta Y)^j,
                         \qquad j\ge1 .
$$
For $j\ge2$ this follows by comparing terms of degree $j-2$ in the mixed derivative equation (3). In particular if a parametrized zero has nonzero tangent $(b_1,b_2)$ there, a second tangent proportional to $(b_2,b_1)$ requires $|b_1|=|b_2|$. Otherwise the determinant $b_1^{2j}-b_2^{2j}$ is nonzero. The same argument works when the two parameter values have images differing by the period $(2\pi i,-2\pi i)$ times an integer. Translate one germ by that period. We need no nonvanishing of $H'$ at the intersection.

**Winding one.** Suppose $m=1$. We have
$$
                               p(u+v)<1 .                           \tag{11}
$$
Indeed the tangent of the positively oriented regular simple closed curve $G(r e^{i\theta})$ has winding one by the turning theorem. Dividing the tangent by $iG$ gives winding zero. This quotient is
$$
           1+p(u+v)\cos(p\theta)+ip(u-v)\sin(p\theta).
$$
If equality held in (11) it would vanish. For $p(u+v)>1$ the ellipse surrounds zero and is traversed $p$ times in one orientation, again impossible.

There is a positive solution of $x=(u+v)\sinh(px)$ by (11) and strict convexity. At $s=x+i\pi/p$ and $s=-x+i\pi/p$, both $S$ and $D$ have the same values by (10). The two $S'$ values are negatives of one another, nonzero and real. The two $D'$ values are the same real number $1-p(u+v)\cosh(px)<0$, by the strict slope inequality at the positive root. Thus $(Z',Y')=(S'+D',S'-D')$ has entries of different moduli and the second tangent is its negative interchange. This is the forbidden intersection.

**Winding zero.** Suppose $m=0$. Take a positive integer $l$ so large that $(u+v)\cosh(px)=\pi l$ has a positive real solution $x$. Use $s=x+i\pi/(2p)$ and $-s$. Now $S$ is unchanged and the difference in $D$ is $2\pi i l$, giving exactly an allowed period. Here $S'=ip(u-v)\cosh(px)$ and $D'=ip(u+v)\sinh(px)$ at the first point. Both are purely imaginary and nonzero. At the second point $S'$ changes sign and $D'$ is unchanged. Again the entries of the tangent have different moduli and are interchanged up to sign. This gives the final contradiction.

The [numerical check](check_annulus_intersections.py) evaluates the intersection and differentiated tangent formulas at 60 decimal digits. In eleven examples covering both winding numbers, the largest position or tangent residual after the required period shift was below $10^{-58}$ and the smallest gap between the two tangent moduli exceeded $0.08$. The argument above uses exact identities.

**What worked.** Polynomial growth of the logarithm constrains the coordinate $G$ even though the physical projection $H$ can itself have an essential singularity. Using both radii removes every lower power in (8). The period of the actual field, rather than separate periodicity in the two coordinates, is exactly what the winding-zero intersection needs.

**What remains.** A general annulus map need only exist near the physical annulus. Even among maps holomorphic on the punctured plane, unrestricted growth at both essential ends can leave transcendental functions in (2). This proof uses neither a probabilistic assumption nor any selection of an incident direction after measurement.
