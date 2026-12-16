# Two prescribed directions in three dimensions with only one radius bounded

**Theorem.** Let $D\subset\mathbb R^3$ be a nonempty bounded open sound-soft obstacle with $C^2$ boundary and connected exterior. Suppose $D$ lies in a ball of radius $a_{\rm phys}$ with
$$
                              k a_{\rm phys}\le 11/4 .
$$
Choose **any two distinct incident directions** at that frequency before seeing the data. If another admissible sound-soft obstacle $D'$ has the same complete complex far field at each incidence, then $D'=D$. The size, location and number of components of $D'$ are unrestricted. Either obstacle may be disconnected.

This is a computer-assisted proof. The [checker](check_one_sided_three_dimensions.py) uses python-flint, tested with version 0.9.0. The [planar theorem](one-sided-two-wave-radius.md) uses an angular difference quotient. In three dimensions the incident angles can vary in two independent directions. We use a real symmetric two-by-two derivative matrix to control all pairs, even as their separation tends to zero.

## 1. Equations at the farthest point

Translate the center to zero and scale lengths by $k$. Write $a=11/4$, $r_0=144/25=5.76$ and take the wavenumber to be one. The constant phase of each wave due to translation can be divided out.

Suppose $D\ne D'$. Then the largest radius $r$ of $\overline{D'}$ is greater than $r_0$. Indeed if both obstacles fit inside that closed ball, pick a nonempty connected component of an individual exterior outside the closure of the unbounded common exterior. It lies in the open ball. The [four independent real fields argument](two-prescribed-eigenspaces.md) gives four independent Dirichlet modes there at eigenvalue one. To recall the point for opposite waves, any real dependence continues through the individual exterior. Its real incident combination decays at infinity and so vanishes. The resulting purely imaginary outgoing combination must vanish as well. The complex incident combination would then vanish on the native wall, which is impossible by following lines perpendicular to the difference of the directions through the solid. The first Dirichlet eigenvalue of the connected region is simple, so its fifth eigenvalue is at most one. This contradicts monotonicity, since the fifth Dirichlet eigenvalue of the ball of radius $r_0$ is greater than one, as checked in Section 4.

Let $re$ be a farthest point, $|e|=1$. Write $U_d$ for the total field of $D$ for incident wave $\exp(ix\cdot d)$, and rotate its phase by setting
$$
                   F_d(s,\theta)=e^{-is}U_d(s\theta),\qquad
                        \theta\in S^2 .
$$
Near $re$ the competing wall is a $C^2$ radial graph $s=R(\theta)$ with a maximum at $e$. Its local exterior is in the unbounded common exterior by the outward ray and local connectedness. Rellich's lemma and continuation give $F_d(R(\theta),\theta)=0$ for both incidences. The fields of $D$ are smooth here. At $(r,e)$ we have
$$
 F_d=0,\qquad \nabla_{S^2} F_d=0,\qquad
             \Delta_{S^2} F_d=\tau\,\partial_r F_d,\qquad
                      \tau=-\Delta_{S^2}R(e)\ge0 .                  \tag{1}
$$
The angular operators act on the unit sphere at fixed radius.

## 2. The constraints on a single direction

Use orthonormal spherical harmonics $Y_{mj}$ for surface area measure, $m\ge0$, $-m\le j\le m$. Denote the spherical Bessel functions by $j_m,y_m$ and put $H_m=j_m+i y_m$. Expand the incident and outgoing parts in $j_m(s)Y_{mj}$ and $H_m(s)Y_{mj}$ respectively, with coefficients $p_{mj}$ and $g_{mj}$. The [plane-wave expansion](https://dlmf.nist.gov/10.60.E7) and [addition theorem](https://dlmf.nist.gov/14.30.E9) give
$$
 p_{mj}(d)=4\pi i^m\overline{Y_{mj}(d)},\qquad
 \sum_j Y_{mj}(\theta)\overline{Y_{mj}(d)}
                =\frac{2m+1}{4\pi}P_m(\theta\cdot d)
$$
for the Legendre polynomials $P_m$.

Put $q_m=-y_m(a)/j_m(a)$. For every linear combination of the incident waves, and any real $\eta$ with all $q_m+\eta>0$, the [energy inequality](../scratchpad/soft-enclosure-modes.md) gives
$$
 \sum_{m,j}(q_m+\eta)
    \left|g_{mj}-\frac{(-i-\eta)p_{mj}}{2(q_m+\eta)}\right|^2
             \le\frac{1+\eta^2}{4}\sum_{m,j}\frac{|p_{mj}|^2}{q_m+\eta}.
                                                                        \tag{2}
$$
Indeed extend the scattered part $w$ by minus the incident part through $D$. On a ball $B_b$ with $a<b<\pi$, integration by parts against the total field gives
$$
  \int_{B_b} (|\nabla w|^2-|w|^2)-\int_{\partial B_b}\bar w\,\partial_\nu w
                         =i\sum_{m,j}g_{mj}\overline{p_{mj}} .
$$
The imaginary part on the left is $-\sum |g_{mj}|^2$. Its real part is at least $\sum (-y_m(b)/j_m(b))|g_{mj}|^2$ by minimizing the volume term with its boundary trace fixed. Both formulas use the radial Wronskian $1/b^2$. Let $b$ decrease to $a$, using monotonicity of the multipliers, subtracting the convergent series at a fixed larger radius first. The resulting inequality and the imaginary part give (2) by completing the square.

Define, with all single sums over $m\ge0$,
$$
 \begin{aligned}
 \lambda_m&=m(m+1),&
 h_m&=e^{-ir}i^m H_m(r),&
 b_m&=\frac{2m+1}{q_m+\eta},&
 c_m&=\tfrac12(-i-\eta)b_m h_m,\\
 K&=\tfrac14(1+\eta^2)\sum b_m,&
 V&=\sum b_m |h_m|^2,&
 T&=\tfrac12\sum\lambda_m b_m |h_m|^2 .
 \end{aligned}                                                       \tag{3}
$$
For a single direction, the right hand side in (2) is $4\pi K$. Write
$$
        \mu=e\cdot d,\qquad t=d-\mu e,\qquad
        P=\exp(ir(\mu-1)),\qquad Z(\mu)=P+\sum c_m P_m(\mu).          \tag{4}
$$
The center of (2) gives $Z$ as the center value of $F_d$ including its incident part, with angular gradient $Z' t$. Here primes on $Z$ denote $\mu$ derivatives.

In the dual of the weighted coefficient space of (2), the value functional has squared norm $V/(4\pi)$ and each of the two orthonormal tangential derivative functionals has squared norm $T/(4\pi)$. They are pairwise orthogonal. Indeed differentiate the addition theorem in the two sphere variables at $(e,e)$, using $P_m'(1)=\lambda_m/2$. A single tangent derivative of the dot product vanishes there, while the mixed derivative gives the tangent inner product. Consequently (1) requires
$$
                L=K-|Z|^2/V-(1-\mu^2)|Z'|^2/T\ge0 .                \tag{5}
$$
For the Laplacian and radial derivative put
$$
 \begin{aligned}
 A_\Delta&=\sum\lambda_m^2 b_m|h_m|^2-4T^2/V,\\
 M&=\frac1V\sum b_m h'_m\bar h_m,\qquad
 A_r=\sum b_m|h'_m|^2-V|M|^2 ,
 \end{aligned}
$$
where $h_m'$ is the radial derivative. Both functionals are orthogonal to both tangent functionals. Their projections onto the value functional have multipliers $-2T/V$ and $M$ by (3). After imposing the first two constraints in (1), the remaining squared norm in (2) is at most $4\pi L$. Cauchy–Schwarz gives
$$
 \begin{aligned}
 |\Delta_{S^2} F_d-(Z_\Delta+2TZ/V)|&\le\sqrt{L A_\Delta},\\
             |\partial_r F_d-(Z_r-MZ)|&\le\sqrt{L A_r},\\
 Z_\Delta&=(-2ir\mu-r^2(1-\mu^2))P-\sum\lambda_m c_m P_m(\mu).
 \end{aligned}                                                       \tag{6}
$$
Here $Z_r$ is the partial derivative of (4) at fixed $\mu$. Since $\tau\ge0$, (1) is impossible if
$$
 \Im[\bar P(Z_\Delta+2TZ/V)]>\sqrt{L A_\Delta},\qquad
              \Im[\bar P(Z_r-MZ)]<-\sqrt{L A_r}.                     \tag{7}
$$

For $r\ge16$ the calculation at $\eta=4$ gives $4KV<1$ by monotonicity from $16$. This prevents a zero since (2) gives $|F_d-P|\le2\sqrt{KV}$. For $r_0\le r\le16$ the interval calculation uses $\eta=7/2$. It certifies that for every $-1\le\mu\le1$ at least one of the following holds.

* $\mu>\mu_0=1-16/(5r^2)$.
* $|Z-P|+\sqrt{KV}<1$.
* $L<0$.
* The signs (7) hold with $L\ge0$, or the box is already excluded by (5).

Thus both directions must satisfy $\mu>\mu_0$.

## 3. Why the remaining cap cannot contain two directions

Change to $\eta=5/2$ in (2)–(4). The center and all bounds are recalculated for this value. Define $B\ge0$ by
$$
                 B^2=\tfrac14(1+\eta^2)\,T\sum_m b_m\lambda_m/2 .
$$
For the difference of the two plane waves the right hand side of (2) equals
$$
       4\pi \tfrac14(1+\eta^2)\sum_m 2b_m(1-P_m(d_1\cdot d_2))
              \le \frac{4\pi B^2}{T}|d_1-d_2|^2
$$
by the addition theorem and $|P_m'|\le\lambda_m/2$ on $[-1,1]$. The angular gradient functionals are orthogonal with the same squared norm $T/(4\pi)$, so their joint operator norm is $\sqrt{T/(4\pi)}$. Both gradients vanish in (1). Therefore
$$
        |Z'(\mu_1)t_1-Z'(\mu_2)t_2|\le B|d_1-d_2| .                 \tag{8}
$$
In particular this estimate uses just the two measured waves.

Identify the tangent plane with $\mathbb R^2$. On the disk $|t|^2\le1-\mu_0^2$ use $\mu=(1-|t|^2)^{1/2}$ and set
$$
   W(t)=\Re[-i e^{9i/25}Z'(\mu)]\,t .
$$
The factor of modulus one is fixed. Its purpose is to project the complex gradients onto two real coordinates in which both eigenvalues of the derivative are positive. Indeed $DW$ is symmetric. Its eigenvalues in the directions perpendicular and parallel to $t$ are respectively
$$
 \Re[-i e^{9i/25} Z'],\qquad
 \Re\left[-i e^{9i/25}
       \left(Z'-\frac{1-\mu^2}{\mu}Z''\right)\right].               \tag{9}
$$
At zero they agree. The interval calculation proves that both quantities in (9) are strictly greater than $B/\mu_0$ throughout the disk for every $r_0\le r\le16$.

Since $d(t)=t+\mu e$ has derivative of norm $1/\mu\le1/\mu_0$, integration on the segment between $t_1$ and $t_2$ gives $|d_1-d_2|\le|t_1-t_2|/\mu_0$. The same segment integral for $DW$, paired with $t_1-t_2$, yields
$$
 |W(t_1)-W(t_2)|>\frac B{\mu_0}|t_1-t_2|\ge B|d_1-d_2|.
$$
Here $t_1\ne t_2$ since both directions are in the forward cap. Taking a rotated real part cannot increase the norm in (8), a contradiction. This proves the theorem.

## 4. Verification details

Run `python check_one_sided_three_dimensions.py` with assertions enabled. The numerical comparisons are made with outward-rounded real and complex balls at 112-bit precision.

**Ball eigenvalues.** Separation of variables gives squared frequencies $(j_{m+1/2,l}/r_0)^2$ with multiplicity $2m+1$, where $j_{\nu,l}$ is the $l$-th positive zero of the ordinary Bessel function $J_\nu$. Radial eigenvalues increase with angular order by the radial Rayleigh quotient. Every second frequency is at least $2\pi/r_0>1$. The first frequency of order $m=2$ exceeds one. Indeed set $y=r_0^2/4$ and use the series
$$
       S_\nu(x)=\sum_{l=0}^\infty\frac{(-x)^l}{l!(\nu+1)\cdots(\nu+l)} .
$$
For $\nu=5/2,\ldots,5/2+5$ in unit steps the sums through term 31 at $y$ are positive lower bounds by the alternating remainder. For $\nu=5/2+6$ positivity throughout $[0,y]$ follows from $1-y/(\nu+1)>0$. Descend in unit steps by $S_\nu'=-S_{\nu+1}/(\nu+1)$ to obtain positivity throughout for $\nu=5/2$. The function $S_\nu(x)$ has the sign of $J_\nu(2\sqrt x)$ for $x>0$. Thus only the first modes with $m=0,1$ can be at or below one, a total of at most four.

**Angular factors.** Cauchy–Schwarz in the addition formula gives $|P_m|\le1$. From $P_{m+1}'=P_{m-1}'+(2m+1)P_m$ and $P_1'=1$ one obtains bounds by the endpoint values for successive derivatives by induction. For the first three the bounds are
$$
       \lambda_m/2,\qquad
       \lambda_m(\lambda_m-2)/8,\qquad
       \lambda_m(\lambda_m-2)(\lambda_m-6)/48 .
$$
The code evaluates the polynomials and first two derivatives at the midpoint of each cosine interval by the Legendre and differentiated recurrences. It widens each result by the next derivative bound times the interval radius. The midpoint is checked to lie in $[-1,1]$, and only points in that physical range need be covered.

**Infinite sums.** Put $N=24$ and $f=1-a^2/(2(2N+3))$. The leading term and first alternating correction to $j_m(a)$ give
$$
        f\frac{a^m}{(2m+1)!!}\le j_m(a)\le\frac{a^m}{(2m+1)!!}
                            \qquad(m\ge N).
$$
From $-y_{N-1}(a)>0$ and $y_N(a)/y_{N-1}(a)>N/a$, the [spherical recurrence](https://dlmf.nist.gov/10.51.E1) propagates $y_{m+1}(a)/y_m(a)\ge(m+1)/a$ since $m^2\ge a^2$. Hence $q_m>0$ and
$$
                q_m/q_{m+1}\le a^2/((m+1)(2m+3)f).
$$
The lower-order denominators are checked separately. By [Nicholson's integral](https://dlmf.nist.gov/10.9.E30) at half-integer order and the spherical factor $\sqrt{\pi/(2r)}$, the moduli $|h_m|$ decrease with radius and increase with order. The recurrence gives $|h_{m+1}|\le ((2m+1)/r+1)|h_m|$ and
$$
               h'_m=(m/r-i)h_m+i h_{m+1}.
$$
In particular $|h'_m(r)|\le m|h_m(r_0)|$ in the tail. Set
$$
 U_m=\frac{2m+1}{q_m}m^4(1+|h_m(r_0)|)^2,\qquad
 \rho=\frac{2N+3}{2N+1}\frac{a^2}{2f}
             \left(\frac{2+1/N}{r_0}+\frac1N\right)^2(1+1/N)^4 .
$$
The bounds imply $U_{m+1}/U_m\le\rho$. The script checks $\rho<9/10$ and $U_N/(1-\rho)<10^{-7}/20$. The absolute value of each omitted summand in the code before the outside factors is at most $20U_m$. This includes the variances with $\lambda_m^2$, the radial derivatives, and the second Legendre derivatives in (9). Indeed $\lambda_m^2\le4m^4$, $|P_m''|\le m^4$ and the prefactor $|-\eta-i|/2$ is less than three. Thus the error $10^{-7}$ added to each real or imaginary component of each truncated sum suffices.

**Radial intervals.** At the midpoint $s$ use $h_0=-i/s$, $h_1=-i/s+1/s^2$ and $h_{m+1}=i(2m+1)h_m/s+h_{m-1}$. The phase-rotated radial equation is
$$
             h_m''=-(2i+2/r)h_m'+(\lambda_m/r^2-2i/r)h_m .
$$
On $[s-d,s+d]$ with left endpoint $l$, take $A=2+2/l$ and $E=\lambda_m/l^2+2/l$. The supremum of $|h_m'|$ is at most
$$
                  V_1=\frac{|h_m'(s)|+dE|h_m(s)|}{1-dA-d^2 E}.
$$
This follows by integrating the differential equation and bounding the function by its midpoint value in modulus plus $d$ times the derivative supremum. The code checks each denominator and widens the two midpoint values by $dV_1$ and $d(AV_1+E(|h_m(s)|+dV_1))$, respectively.

**Coverage and outcome.** Use radial widths $0.005,0.02,0.05$ on $[5.76,6]$, $[6,8]$, $[8,16]$, respectively. At each radial interval the two tests cover $-1\le\mu\le1$ and $0\le r^2(1-\mu)\le16/5$ by repeated bisection in the given variable. Any unresolved box raises an error. For (7) use nonnegative upper bounds for the products under the square roots after excluding negative $L$.

At 112 bits the calculation excluded 1608 boxes by the value, 7911 by the value and tangent, and 395 by curvature. It placed the remaining 407 boxes inside the forward cap and verified (9) on 551 boxes covering that cap for the entire radial range. A second run with 160 bits and all radial steps halved passed as well.

**What worked.** The joint norm of the two tangential measurements uses orthogonality, avoiding a loss from bounding the coordinates separately. The lower bound for the symmetric derivative is uniform in the angular separation of the prescribed waves.

**What did not suffice.** The value and tangent estimates for a single wave still allow a forward cap at the tested radius. The contradiction there uses both directions. No estimate here excludes all larger true obstacles.
