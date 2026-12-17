# Linear angular factors at rank three

For one planar sound-soft obstacle with $C^2$ boundary and connected exterior, let $F_1,F_2$ be the complex far fields at $k>0$ for distinct plane wave directions $a_1,a_2$. Set $JF(\theta)=\overline{F(-\theta)}$.

**Theorem.** If $\dim_{\mathbb C}\operatorname{span}\{F_1,F_2,JF_1,JF_2\}=3$, the four functions
$$
           \theta_1 F_1,\quad\theta_2 F_1,\quad
           \theta_1 F_2,\quad\theta_2 F_2
$$
are independent on every open observation arc. The independence also holds at opposite incidence regardless of the rank.

Writing $\zeta=\theta_1+i\theta_2$, this excludes a fractional linear ratio in $\zeta^2$, with the equation understood after clearing denominators. The [earlier test](fractional-linear-ratios-of-two-patterns.md) concerns $\zeta$ itself and requires two different matching obstacles. Here we use the dependence involving the reflected conjugates and need only one obstacle.

## 1. A differential identity on the wall

Scale to $k=1$. By analyticity a relation on an arc holds on the circle. The two patterns are independent since a nonzero combination of two distinct plane waves cannot vanish on the boundary of a bounded open set, by taking lines perpendicular to the difference of directions. For opposites, a homogeneous linear relation in $\theta$ forces the two rows of the measurement matrix at $\theta=a_1,a_2$ to be dependent. Indeed the two linear forms in the relation are independent, or the patterns themselves would be dependent. The matrix must be nonsingular. Otherwise the far field of some nonzero incident combination would vanish at both incident directions. The optical identity then gives zero norm of that far field. Explicitly, apply unitarity of $I+c_k F_D$ as in [the measured-pattern proof](four-measured-patterns-and-entire-fields.md) to smooth approximations of the two point masses, subtract the squared norm of the input, and pass to the limit in the remaining two terms by continuity of the kernel. This contradicts independence.

Take nonopposite directions from now on, and write $U=(U_1,U_2)^t$ for the total fields, $p=(p_1,p_2)^t$ for the incident plane waves. In any real orthonormal coordinates $s,t$, put
$$
        z=s+it,\quad w=s-it,\qquad
        \partial_z=(\partial_s-i\partial_t)/2,\quad
        \partial_w=(\partial_s+i\partial_t)/2 .
$$
Thus $H_{zw}=-H/4$ for every Helmholtz solution here. A homogeneous linear relation of the patterns gives two independent constant rows $L,M$ such that
$$
     (LU)_z+(MU)_w=P,\qquad P=(Lp)_z+(Mp)_w.                     \tag{1}
$$
Indeed the outgoing part has zero far field, hence vanishes. The derivative symbols are independent linear forms in the observation coordinates.

At rank three, [the measured-pattern theorem](four-measured-patterns-and-entire-fields.md) gives a row $q\ne0$ such that
$$
       F=qU+(qU)^\#=F_0+H_f,\qquad F_0=qp+(qp)^\#                 \tag{2}
$$
extends to a real mixed entire field, with $H_f$ an angular integral with nonzero analytic density. Here $\#$ means complex conjugation on real space, followed by analytic continuation when used off real space. Write $q=\alpha L+\beta M$. We have
$$
                              |\alpha|\ne|\beta|.                  \tag{3}
$$
In fact let $u(\theta),v(\theta)$ be the derivative symbols of $\partial_z,\partial_w$, respectively $i(\theta_s-i\theta_t)/2,i(\theta_s+i\theta_t)/2$. The combinations by $L,M$ of the far-field column vector are $v h,-u h$ for one analytic function $h$ by (1), since neither symbol vanishes on the circle. The pattern for $q$ is $(\alpha v-\beta u)h$, fixed by $J$ up to a constant factor from normalization. If the moduli agree, $\alpha v-\beta u$ is proportional to its $J$ image, since $J$ exchanges the symbols. Thus $Jh$ is proportional to $h$, and the whole pattern span is $J$-invariant, giving rank two. This proves (3).

Put
$$
       P_1=\alpha P+\bar\beta P^\#,\qquad
       P_2=\beta P+\bar\alpha P^\# .
$$
On a curved regular piece of the wall with complex equation $w=W(z)$ there are functions $A,B$ along the curve satisfying
$$
 F_z=A-W'B,\qquad A'=(P_1)_z,\qquad B'=W'(P_2)_w .                \tag{4}
$$
To check this, write $X=LU,\ Y=MU$. Their traces vanish. The derivatives along the graph of $X_z,Y_w$ equal $P_z,W'P_w$ respectively by (1), since both mixed partials vanish at a zero. For the conjugate pair use $Y^\#,X^\#$ in that order. Thus take
$$
  A=\alpha X_z+\bar\beta (Y^\#)_z,\qquad
  B=\beta Y_w+\bar\alpha (X^\#)_w .
$$
Tangential differentiation of the zero traces gives the first equation in (4). There is a curved regular piece by (2), the codimension-two covering of critical zeros and boundedness of the obstacle. The graph is real analytic there by the implicit function theorem. The calculation uses only derivatives at the wall. One can take them from the exterior by local regularity on this analytic piece. Equivalently, the first derivatives along the real arc obtained above by differentiating $X_z,Y_w$ in the tangent direction are analytic since they are given by derivatives of $P$ and $P^\#$. This gives analytic traces for $A,B$.

Crucially, (4) needs no continuation of $U$ through the obstacle. Wherever $W''\ne0$ it determines
$$
 B=\frac{(P_1)_z-(W')^2(P_2)_w-F_{zz}}{W''},\qquad
 A=F_z+W'B .                                                        \tag{5}
$$
Indeed $F_{zw}=0$ on $F=0$. Substitution in the last equation of (4) gives an identity of meromorphic functions on the complex zero curve of the **entire** field $F$. Continue on the irreducible curve through the physical patch. Where the quotient in (5) is defined, all of (4) follows. This also justifies the calculation by differentiating the exterior traces on the real arc first. The expressions remain valid in rotated or reflected orthonormal coordinates using the corresponding rows in (1).

## 2. The limiting curve of the incident terms

We use [Sections 1–2 of the one-field proof](one-mixed-field-for-all-directions.md) and [Section 1 of the frequency comparison](at-most-one-frequency-for-rank-three.md) for this curve of $F$. For clarity, the construction uses the second equation only to carry an identity along the chosen component. Here we take the irreducible component of the plane curve $F=0$ through our patch, on which (4) holds by (5). The real arc ensures conjugation preserves the component. It is not a line.

Those sections give orthonormal coordinates $s,t$ and a simple graph on the right of a horizontal strip with large fixed negative imaginary part of $s$. The graph of $F$ there returns under large positive real shifts of $s$ to the simple graph $t=T(s)$ of the incident terms $F_0$, choosing shifts returning all atom phases to one. The latter graph extends to a lower half-plane. In brief, along the complex curve one first finds points escaping with bounded imaginary parts by projection in a strip. The minimum of the real part of the sum of the two squared coordinates in translated balls then gives arbitrarily large fixed imaginary displacements, still with real parts escaping. The largest two plane terms must have comparable modulus. Their difference in frequency is parallel to $t$, and their binomial has a simple root. The simple root contour gives the two graphs. The integral terms decay on every fixed horizontal strip. We can require return of the phases of $P_1,P_2$ as well. On every nonstraight limiting curve, (4)–(5) pass to the limit at regular points by local holomorphic convergence, then hold by meromorphic continuation.

There are either one or two unoriented lines in $F_0$. If two, the top pair has frequency vectors $(\lambda,\pm\mu)$, with
$$
              \lambda>0,\qquad \mu>0,\qquad \lambda^2+\mu^2=1,
$$
and the other two are their negatives. If one, $\lambda=0,\ \mu=1$ and there is just the top pair.

Suppose first $T$ is nonconstant, which requires two lines. Write
$$
 X_0=e^{2i\mu t},\qquad H=e^{i\lambda s-i\mu t}.
$$
The pure equation $F_0=0$ has the form
$$
               e^{2i\lambda s}=C\frac{X_0-b}{X_0-a},               \tag{6}
$$
with $a,b,C$ nonzero and $a\ne b$. Indeed the two groups are affine in $X_0$ after removing their common transverse factor, and coincident roots would give only straight components. We abbreviate $x=X_0$ in the calculation. On (6), each of the four incident exponentials divided by $H$ belongs to
$$
                    \operatorname{span}\{1,x,1/(x-b)\}.
$$
This follows by substituting $e^{-2i\lambda s}$ from (6). Moreover
$$
 \frac{dH}{H}=E\,dx,\quad
 E=\frac12\left(\frac1{x-b}-\frac1{x-a}-\frac1x\right),\quad
 2i\lambda\,\frac{dz}{dx}=\frac1{x-b}-\frac1{x-a}+\frac{i\lambda}{\mu x}.
                                                                    \tag{7}
$$
For $dw/dx$ reverse the sign of the last term.

By (5), $A=H r(x)$ for a rational function $r$. Indeed the derivatives of the exponential sums stay in the same span before restriction, and $W',W''$ are rational by (7). The first differential identity for $A$ gives
$$
                  r'+Er=H^{-1}(P_1)_z\,dz/dx .                    \tag{8}
$$
Only in this calculation the prime on $r$ is differentiation in $x$. Pole comparison implies $r$ itself lies in $\operatorname{span}\{1,x,1/(x-b)\}$. Away from $0,a,b$ any pole would raise the order by one on the left and the right is regular. At $0,a$ the right has at most a simple pole and at $b$ at most a double pole. The residues of $E$ are half-integers, so a pole of $r$ cannot cancel its differentiated leading term. At infinity $E\sim-1/(2x)$ and the right is bounded, giving degree of growth at most one.

The numerator of $dz/dx$ over $x(x-a)(x-b)$ has degree two with no root at those three points. At its two roots, counting multiplicity, $r'+Er$ must vanish. On the quotient by this quadratic, $E=-(1+i\lambda/\mu)/(2x)$. Thus the images of $1,x$ under $r\mapsto r'+Er$ are nonzero multiples of $1/x,1$ and are independent, including at a double root in the quotient ring. These are two independent conditions, leaving at most a line. The nonzero choice $(F_0)_z/H$ belongs to the line since $d(F_0)_z=(F_0)_{zz}dz$ on the graph. The same reasoning for $w$ gives
$$
                   A=c(F_0)_z,\qquad B=d(F_0)_w,\qquad c+d=1 .
$$
The sum follows from the first identity in (4) and the zero trace of $F_0$. Neither derivative vanishes identically on the simple nonstraight graph.

The four exponentials on (6) have dimension three by the displayed span and (6). Thus the only relation between them is $F_0=0$. Applying (4) gives, as identities of entire exponential sums for constants $C_1,C_2$,
$$
            (P_1)_z=c(F_0)_{zz}+C_1F_0,\qquad
            (P_2)_w=d(F_0)_{ww}+C_2F_0 .                         \tag{9}
$$
Conjugation in real space gives $d=\bar c$ and $C_2=\overline{C_1}$ since the squares of the two incident $z$ symbols are distinct. In particular $c\ne0$.

For the two original incident directions put $u_j=u(a_j)$, $v_j=v(a_j)$ and $p_j^*=L_j u_j+M_j v_j$. Both $q_j$ are nonzero. Compare coefficients in (9) to get
$$
       \alpha p_j^*/q_j=c u_j+C_1/u_j,\qquad
       \beta p_j^*/q_j=\bar c v_j+\overline{C_1}/v_j .
$$
Here $u_j v_j=-1/4$. Multiply the first equality by $\beta$ and the second by $\alpha$ and subtract. Independence of the two vectors $(u_j,v_j)$ yields
$$
       \beta c=-4\alpha\overline{C_1},\qquad
       -4\beta C_1=\alpha\bar c .
$$
If either $\alpha$ or $\beta$ were zero these equations are impossible. Taking moduli gives $|\alpha|=|\beta|$, contradicting (3).

## 3. When the limiting graph is a line

In this case translate $t$ to place the line at zero. The offset is real since otherwise the real plane sum vanishes at both the offset and its conjugate, impossible for the transverse binomial. Constant phases from translation are understood in the plane waves, without changing the rows of (1)–(2). We first explain a second limit used for (4).

Use [Section 3 of the frequency comparison](at-most-one-frequency-for-rank-three.md). Put $D=1-\lambda$. If $a_0$ is the first unrestricted exponent of the angular integral in that section, take
$$
           s=S+r,\qquad S=N-i(a_0/D)\log N,\qquad e^{iDN}=1,
                        \quad N\to+\infty .
$$
After division by the **constant** $e^{i\lambda S}$ the limiting field is
$$
          e^{i\lambda r}c_0\sin(\mu t)+e^{ir}U(t),\quad c_0\ne0,
$$
where $U$ is a nonzero polynomial of degree at most one. For $\lambda>0$, the limits of the other plane sums after the same division are their top two terms with $s$ replaced by $r$. For $\lambda=0$ we will specify separately a faster growth from the second incidence if present.

In this limit (4) holds on the nonstraight graph
$$
                      e^{iD r}=-c_0\sin(\mu t)/U(t).               \tag{10}
$$
Here and below (4) is applied to the limiting fields using the same constant divisor on all of $F,P_1,P_2$. To justify it, clear denominators in (5) and $B'=W'(P_2)_w$ using $W'=-F_z/F_w$ and tangential differentiation $\partial_z+W'\partial_w$. This gives a holomorphic identity on the chosen curve, linear in the data of (4) for fixed graph. In taking limits one can compute the graph quantities using a separately normalized defining equation and use the common data divisor in the numerator of (5). All these expressions converge locally with their derivatives before restriction after clearing the denominators. The branch argument following (9) in the linked proof applies to **any** such additional holomorphic equation: it uses only vanishing on the displaced graph and local uniform convergence. In particular when $U(0)=0$, vanishing on the limiting line alone is insufficient. If the limiting equation failed on (10), the simple small root would extend across the crossing disk, but its leading rescaled boundary values have a pole of nonzero residue, contradicting Cauchy's theorem. This proves (4)–(5) on (10) wherever the graph is regular and $W''\ne0$, hence meromorphically along it.

We can further take $U$ to be constant in the limiting calculation. Parametrize (10) by $t$, so $r'=(\mu\cot(\mu t)-U'/U)/(iD)$. All derivatives in (4)–(5) are meromorphic in $t$ after removing the common exponential factor and using (10). Equivalently one can work on continued logarithm branches along paths avoiding the discrete exceptional points. Translate $t$ by positive multiples of $2\pi/\mu$, and $r$ by constants $r_N$ such that $e^{iD r_N}=1/U(2\pi N/\mu)$. After dividing the data by $e^{i\lambda r_N}$ the first field converges to
$$
                   H(s,t)=c_0e^{i\lambda s}\sin(\mu t)+e^{is},     \tag{11}
$$
where we rename the translated coordinate $s$. Its zero graph has $e^{iDs}=-c_0\sin(\mu t)$. The top atoms in the other data are unchanged. When only a single faster atom occurs in the other data, divide those data by their own common phase and amplitude instead, with the first field in (4) already zero, retaining (11) as the defining graph. More explicitly the equation for $A,B$ then has $0=A-W'B$ on this graph. The convergence follows in local graph charts off the sine zeros by choosing the logarithms consistently. For $\lambda=0$ we use the period $2\pi$ of both the sine and the original pair of transverse exponentials.

We give the calculation on (11). First assume that the data in place of $P_1,P_2$ are supported on $(\lambda,\pm\mu)$, allowing zeros, and the first field is $H$. Denote the two data by $G_1,G_2$. Put
$$
 x=e^{2i\mu t},\quad h=e^{i\lambda s-i\mu t},\quad a=\lambda/D .
$$
On the graph of (11),
$$
 \frac{ds}{dx}=\frac1{iD}\left(\frac1{x-1}-\frac1{2x}\right),\quad
 \frac{dt}{dx}=\frac1{2i\mu x},\quad
 \frac{h'}h=E=\frac{a}{x-1}-\frac{a+1}{2x}.                       \tag{12}
$$
Both $z',w'$ (now in $x$) have a single simple zero away from $0,1$, and these zeros are distinct. Their ratio is a nonconstant fractional linear function, so $W''$ is not identically zero. As before $A=h r(x)$ with rational $r$ by (5), using (11) to replace $e^{is}/h$ by a constant times $x-1$. The derivative condition is
$$
               r'+Er=(c_1x+c_2)\,dz/dx,                            \tag{13}
$$
for constants $c_1,c_2$ from $(G_1)_z/h$.

Suppose $a\ne1$. At $0$ no pole of $r$ is possible by the negative residue of $E$. At $1$ at most a simple pole is possible **by (5)**: $W'$ tends to one there and $W''=(dW'/dx)/(dz/dx)$ vanishes simply, while all data in the numerator divided by $h$ are regular. A simple pole in (13) would require $a=1$. No other finite poles are possible by (13), and at infinity $E\sim(a-1)/(2x)$ so a polynomial of degree at least two is impossible. Thus $r$ is affine. At the zero of $dz/dx$ one linear condition on $r$ is required, and it is nontrivial since $r=1,x$ cannot both have $r'+Er=0$ there. The solution line contains $H_z/h$ since $H_{zw}=0$ on the graph. Applying the same calculation to $B$ gives
$$
      A=c H_z,\qquad B=d H_w,\qquad c+d=1 .                        \tag{14}
$$

If $a=1$, then $h$ is a nonzero constant times $(x-1)/x$. Thus $A$ is rational, and the differential $h(c_1x+c_2)\,dz$ must have zero residue at zero. This is one nontrivial linear condition on $(c_1,c_2)$, since $h x\,dz$ has nonzero residue there. The allowable line contains $H_{zz}/h$ as a choice of affine right-hand coefficient. It is nonzero by (11) and the distinction of the squared derivative symbols of $(1,0)$ and $(\lambda,\pm\mu)$. Thus $A=c H_z+C_3$, and similarly $B=d H_w+C_4$. The first equation of (4) becomes
$$
                 (1-c-d)H_z=C_3-W'C_4 .
$$
At $x=\infty$ the right side stays bounded whereas $H_z$ has a nonzero linear term, from the difference of the $z$ symbols of $(\lambda,\mu)$ and $(1,0)$. Thus $c+d=1$ and $C_3=C_4=0$ by nonconstancy of $W'$. This proves (14) in the exceptional case as well.

If $\lambda>0$, each of the original two directions, or its negative, supplies one of the two top terms in (11). At such a term let $u,v$ be its two derivative symbols, and let $L_*,M_*,\alpha_*,\beta_*,q_*$ denote the corresponding coefficients. For the original orientation these are $L_j,M_j,\alpha,\beta,q_j$, and for a reversed orientation they are
$$
        \bar M_j,\quad\bar L_j,\quad\bar\beta,\quad\bar\alpha,\quad\bar q_j
$$
respectively. Common translation phases cancel. Set $p_*=L_*u+M_*v$. Comparing the coefficients of $(G_1)_z=cH_{zz}$ and $(G_2)_w=dH_{ww}$ on (11) gives
$$
       \alpha_*p_*=c q_*(u-v),\qquad
       \beta_*p_*=-d q_*(u-v).                                    \tag{15}
$$
Indeed replacing $e^{is}$ by the negative of the top sum on the graph subtracts $(i/2)^2=uv$ from the squared symbols. The two remaining exponential terms are independent on the graph. Subtract (15) and use $q_*=\alpha_* L_*+\beta_* M_*$ to obtain
$$
                       (L_*+M_*)(\alpha_* v-\beta_* u)=0.
$$
Since $|u|=|v|$ and (3) holds, the second factor is nonzero. Each orientation thus gives $L_j+M_j=0$. This contradicts independence of the rows.

## 4. A single line in the entire field

It remains to justify the reduction in the case $\lambda=0$. Here just one member of $q$ is nonzero, say $q_1$. The other incident direction has nonzero longitudinal frequency since the directions are nonopposite and distinct. Its coefficient $L_2u_2+M_2v_2$ in (1) cannot vanish: this equation and $q_2=\alpha L_2+\beta M_2=0$ would force $L_2=M_2=0$ by (3). Thus among $P_1,P_2$ there is a single growing atom $(\sigma,\tau)$ from that incident direction or its negative, with $0<\sigma\le1$, $\sigma^2+\tau^2=1$. Divide the data in (4) by $e^{i\sigma S}$ in the first limit of Section 3. The first field in (4) tends to zero, and the remaining data are constant multiples of $h_*=e^{i\sigma s+i\tau t}$, at least one nonzero. The defining graph is still given by (11) with $\lambda=0$, as explained there.

In (5) the functions $A/h_*, B/h_*$ are rational functions of $x=e^{2it}$. For $A=h_* r(x)$ we have
$$
        r'+\left(\frac{\sigma}{x-1}+\frac{\tau-\sigma}{2x}\right)r
                             =c_5\,dz/dx .                        \tag{16}
$$
The corresponding equation for $B$ has $c_6\,dw/dx$, and at least one constant is nonzero. If $\sigma<1$, no pole is possible at $1$ since the residue is strictly between zero and one. No pole is possible at zero since $|\tau-\sigma|/2<1$. Other poles are impossible as before. At infinity $|\sigma+\tau|/2<1$, forcing $r$ constant. But $i\sigma\,ds+i\tau\,dt$ cannot be a nonzero multiple of $dz$ or $dw$ because $\sigma,\tau$ are real and $ds,dt$ are independent over the constants in (12). This rules out the nonzero right-hand side.

If $\sigma=1$, then $h_*=e^{is}$ and $\tau=0$. The term at $1$ in (16) permits a simple pole, but $r$ is regular at zero and bounded at infinity as above. Hence $r$ is a linear combination of $1,1/(x-1)$. Write $\xi=e^{it}$, so $e^{is}$ on (11) is a nonzero constant times $\xi-\xi^{-1}$. Thus $A$ and $B$ are linear combinations of $\xi,\xi^{-1}$. As in (13), vanishing of their derivatives at the respective zeros of $dz/dx,dw/dx$ gives $A=cH_z$, $B=dH_w$. Since the first field in (4) is now zero, $c+d=0$. On the other hand $(G_1)_z/h_*$ and $(G_2)_w/h_*$ are proportional to $\alpha_*,\beta_*$ with the **same** nonzero factor, using the orientation convention of (15) and $u=v=i/2$ for this atom. On (11) with $\lambda=0$, both $H_{zz}/h_*$ and $H_{ww}/h_*$ equal $-1/2$ since the transverse sine has squared symbols $1/4$. Consequently $c+d=0$ requires $\alpha_*+\beta_*=0$, contrary to (3). This proves the theorem.

**What worked.** The normal derivatives of the two unknown total fields disappear after differentiating along the shared zero curve. On the limiting graphs, the remaining differential equations are rational after an exponential change of coordinate. Their possible poles and their derivatives at the critical points determine the two primitives up to constants.

**Check.** The first symbolic test compared an unsimplified complex product directly to one. Reducing the difference as a rational function gives zero. The script uses exact arithmetic for the graph checks.

**Limit.** At rank four for nonopposite directions this proof has no entire field (2) to continue. The theorem tests a homogeneous linear angular relation. It does not force such a relation for a proposed match or settle the general two-wave question.

[Checks](check_linear_angular_factors.py) verify the differential identities on the limiting graphs, the pole comparisons at the exceptional parameter and the final coefficient elimination.
