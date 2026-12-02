# A sixth-power area and list bound for one planar wave

Let $A=\max(1,kR)$, where the native obstacle fits in a disk of radius $R$. The hidden set $H_F$, the complement of the unbounded nonzero chamber of the physical field, satisfies
\[
                 k^2|H_F|\le C A^6,\qquad \log_2 L\le C A^6.
\]
Here $L$ is the number of admissible obstacles producing the same complex far field for the one prescribed traveling plane wave. The constant is absolute. The area estimate also bounds the union of the matching solids and all their bounded nonzero chambers, including those of competitors of unrestricted size. The fourth-power bound on the largest radius is retained. The improvement over the eighth-power area of its enclosing disk comes from estimating how many angles can actually have a distant pressure zero. [All-size coefficient and radius bounds](191-all-size-planar-list.md) · [Common hidden set and chamber-volume theorem](../../finite_list_short.tex) · [Independent current proof for the hidden area](194-current-area.md)

Normalize $k=1$, center the native disk at zero, and write $w=U-p$ for the scattered field. We use the integer $m=O(A^2)$ supplied by the all-size bound and $S^2=\sum_{n\in\mathbb Z}|b_n|^2\le C m$. In the outgoing expansion $w=\sum_n b_n H_{|n|}^{(1)}(r)e^{in\theta}$ its orders $|n|>m$ have total absolute contribution at most $C\sqrt{m/r}$ at $r\ge2(m+1)$. The entire field has no zero at $r\ge C_0m^2$ for an absolute $C_0$.

## The radial Hankel phases

For integer $n\ge0$ put $\beta=n^2-1/4$, $c_n=(2/\pi)^{1/2}e^{-i(n\pi/2+\pi/4)}$. Uniformly for $r\ge2(n+1)$,
\[
 \left|\sqrt r H_n^{(1)}(r)-c_n e^{ir+i\beta/(2r)}\right|
       \le C\left(\frac{1+n^2}{r^2}+\frac{1+n^4}{r^3}\right).       \tag{1}
\]
To see this, the first function solves $v''+qv=0$ with $q=1-\beta/r^2\ge3/4$. Applying this operator to the second function multiplies it by $i\beta/r^3-\beta^2/(4r^4)$. The error $e$ and its derivative tend to zero at infinity for each fixed $n$, by the outgoing Hankel asymptotic. For the forced error equation $e''+qe=f$, the energy $E=|e'|^2+q|e|^2$ has derivative $2\Re(\bar e'f)+q'|e|^2$. Hence $(\sqrt E)'\ge-|f|-(|q'|/(2q))\sqrt E$ on intervals of positive energy, or by regularizing the square root. The integral of $|q'|/q$ from $r$ to infinity is uniformly bounded since $q$ is monotone and $3/4\le q\le 2$. Backward integration gives $|e(r)|\le C\int_r^\infty |f(s)|ds$, which proves (1). This only invokes the fixed-order asymptotic at infinity; its uniform remainder here follows from the energy estimate. [Bessel equation](https://dlmf.nist.gov/10.2.E1) · [Outgoing Hankel function and derivative](https://dlmf.nist.gov/10.17)

Put $u_n=c_{|n|} b_n$ for $|n|\le m$. After removing the common unit phase $e^{ir-i/(8r)}$, the leading sum in $w$ is $r^{-1/2}\sum_{|n|\le m}u_n e^{in\theta+in^2/(2r)}$. The omitted high orders and the total error from (1) have absolute sum at most
\[
 C\sqrt{m/r}+C\frac{m}{\sqrt r}
         \left(\frac{1+m^2}{r^2}+\frac{1+m^4}{r^3}\right),
\]
because $\sum_{|n|\le m}|b_n|\le\sqrt{2m+1}\,S\le Cm$. On $r\ge K m^{3/2}$ this bound is less than $1/2$ for an absolute $K$ chosen sufficiently large, uniformly for $m\ge1$. At any total-field zero in this region $|w|=|p|=1$, so the modulus of the quadratic-phase sum is at least $\sqrt r/2$.

## Angular maximal estimate on one radial interval

Fix $R_0\ge K m^{3/2}$. For every complex sequence $v_n$ supported on $|n|\le m$,
\[
 \int_{-\pi}^{\pi}\sup_{R_0\le r\le2R_0}
       \left|\sum_{|n|\le m} v_n e^{in\theta+in^2/(2r)}\right|^2 d\theta
       \le C\left(1+\frac{m}{\sqrt{R_0}}\right)\sum_{|n|\le m}|v_n|^2.        \tag{2}
\]
Here is a direct kernel proof. Take a fixed real smooth cutoff $\psi$ supported on $[-2,2]$ and equal to one on $[-1,1]$. Linearize the supremum by choosing $s(\theta)$ in $[1/(4R_0),1/(2R_0)]$ and setting
\[
 Tv(\theta)=\sum_n\psi(n/m)v_n e^{in\theta+in^2s(\theta)}.
\]
A uniform bound for all measurable choices proves (2), by first taking the maximum over finite grids of $s$ and then using continuity. The kernel of $TT^*$ is $\sum_n\psi(n/m)^2e^{inx+in^2t}$ with $x=\theta-\varphi$ reduced to $[-\pi,\pi]$ and $t=s(\theta)-s(\varphi)$ of absolute value at most $1/R_0$. By Poisson summation it is a sum of integrals
\[
 I_l=m\int \psi(y)^2e^{im(x-2\pi l)y+i m^2ty^2}\,dy,\qquad l\in\mathbb Z.
\]
When $|x-2\pi l|\ge 8m|t|$, two integrations by parts give $|I_l|\le C m(1+m|x-2\pi l|)^{-2}$. The derivative of the exponent divided by $i$ has modulus at least $m|x-2\pi l|/2$ on the cutoff support, and its second derivative has modulus at most $m|x-2\pi l|/4$. The terms $l\ne0$ sum to $O(1/m)$ since $R_0\ge K m^{3/2}$. For $l=0$ use the trivial $Cm$ if $|x|\le1/m$. For $1/m<|x|\le 8m/R_0$, the same integration bound applies when $|x|\ge8m|t|$. Otherwise complete the square and use the bounded primitive of $e^{iz^2}$, whose tails are bounded by an integration by parts. The fixed cutoff has bounded variation, giving $|I_0|\le C|t|^{-1/2}\le C\sqrt{m/|x|}$. The nonstationary bound in this middle region is also at most $C\sqrt{m/|x|}$. Beyond $8m/R_0$ use the two integrations by parts. The resulting even majorant for the kernel has integral at most
\[
       C+C\int_0^{8m/R_0}\sqrt{m/x}\,dx\le C(1+m/\sqrt{R_0}).
\]
The bound is independent of both choices of $s$ in the kernel. The Schur test gives this bound on $\|TT^*\|_{2\to2}$, proving (2).

## The angular measure of the hidden set

Let $E_{R_0}$ be the set of angles at which $U$ has a zero at some radius between $R_0$ and $2R_0$. This is a compact projection of the closed zero set on the closed annulus. Apply (2) to the coefficients $u_n$. The lower bound at a zero and $S^2\le Cm$ give
\[
             |E_{R_0}|\le C\frac{m}{R_0}
                              \left(1+\frac m{\sqrt{R_0}}\right).          \tag{3}
\]
Outside the native disk, a point from which the outward radial ray passes through no zero belongs to the unbounded nonzero chamber. Thus $H_F$ lies in the disk of radius $K m^{3/2}$ together with the sectors $\{0\le r\le 2R_j,\ \theta\in E_{R_j}\}$, taking $R_j=2^jK m^{3/2}$ up to $R_j\le C_0m^2$. This covering allows multiple radial zeros. The disk costs $O(m^3)$ and the sum of the sector areas is at most
\[
        C\sum_j (mR_j+m^2\sqrt{R_j})\le C m^3.
\]
In physical units the area scales by $k^{-2}$. Each bounded nonzero chamber of any candidate has area at least $2\pi j_{0,1}^2/k^2$ by the two physical quadratures and Faber–Krahn. The comparison-tree theorem places at least $\lceil\log_2 L\rceil$ disjoint bounded chambers of one matching obstacle in the common hidden set. This proves both assertions. [Chamber cost and comparison tree](../../finite_list_short.tex)

## Explicit constants for the whole radial shadow

The proof gives $k^2|H_F|<1.3\times10^{24}A^6$ and $\log_2 L<4\times10^{22}A^6$. Here are bounds for each step. The integer in the all-size theorem is $m=64\lceil4096A^2\rceil$, so $262144\le m\le262208A^2$, $S\le3\sqrt m$ and the zero-free radius $64(m+1)^2$ is at most $256m^2$. In (1) the energy estimate gives the error of the normalized Hankel function at most $(4/3)(|\beta|/(2r^2)+\beta^2/(12r^3))$. Indeed $q$ remains between $3/4$ and $17/16$, tends monotonically to one, and the factor from $\exp(\int|q'|/(2q))/\sqrt{q(r)}$ is at most $4/3$. The residual computation uses $|c_n|<1$. The high-order tail is at most $4\sqrt{m/r}$, by the same Nicholson bound used in the all-size proof. The total field error at $r\ge256m^{3/2}$ is at most
\[
    4\sqrt{m/r}+6m r^{-1/2}(m^2/r^2+m^4/r^3)<1/2.
\]

In (2) take $\psi=1$ through $|y|=1$ and $\psi=10t^3-15t^4+6t^5$ at $1\le|y|\le2$ with $t=2-|y|$, then zero. The compactly supported $C^2$ cutoff suffices for Poisson summation by the two integrations by parts. For $a=\psi^2$, $\|a\|_1\le4$, $\|a'\|_1=2$ and $\|a''\|_1\le80$, using $|\psi'|\le2$ and $|\psi''|\le6$. In the nonstationary region with $D=m|x-2\pi l|>0$, the two integrations by parts therefore give $|I_l|\le344m/D^2$. Specifically the three terms before multiplication by $m$ are bounded by $320/D^2$, $12/D^2$ and $12/D^2$ using the derivative bounds of the phase above. The aliases $l\ne0$ sum to at most $86/m$ by $|x-2\pi l|\ge\pi(2|l|-1)$. Their integral is at most $172\pi/m$. The $l=0$ contribution for $|x|\le1/m$ has integral at most eight. The nonstationary part of $|x|>1/m$ integrates to at most 688. In the remaining region the bounded Fresnel primitive has norm at most four, by splitting at $-1,1$ and integrating the tails by parts. Thus $|I_0|\le8\sqrt{8m/|x|}$ there, with integral at most $256m/\sqrt{R_0}$. The kernel bound in (2) is consequently at most $1600(1+m/\sqrt{R_0})$.

Equation (3) now holds with constant $4\times1600\times9=57600$. In the dyadic covering $\sum R_j\le512m^2$ and $\sum\sqrt{R_j}\le55m$. Counting the initial disk and full sectors gives area at most $[\pi256^2+2\times57600(512+55)]m^3<7\times10^7m^3$. Substitution of the stated upper bound on $m$ gives the claimed area constant. Division by $2\pi j_{0,1}^2>36$ gives the list constant.

## What the amplitude estimate can detect

The power $m^3$ is necessary for estimates based solely on the region $|w|\ge1$, the modal budget $S^2\le Cm$, and the optical identity. For instance take $J=\lfloor m/8\rfloor$ and incident coefficients $a_n=i^{|n|}$, with $b_n=-a_n$ for $|n|\le J$ and all other scattered coefficients zero. The optical identity holds exactly. At $J^2\le r\le 1.05J^2$, $|\theta|\le 1/(10J)$, all quadratic phases $n\theta+n^2/(2r)$ lie between $-0.1$ and $0.6$. Their sum after aligning the Hankel factors thus has modulus at least $(2J+1)\sqrt{2/\pi}\cos(0.6)/\sqrt r$ in the field. Formula (1) makes the error $o(1)$ as $J\to\infty$. The scattered modulus exceeds one throughout this sector, of area comparable to $m^3$. These coefficients illustrate the limitation of amplitude-only estimates; no scattering obstacle realizing them is needed for that statement. Actual zero walls satisfy additional phase and derivative conditions.

## Direction of a farthest contact

Suppose the farthest point of a rival is at $r>A$ and $r\ge2(m+1)$. Equality from the exterior gives $U=U_\theta=0$ at this point, by the one-sided $C^1$ wall and its tangent to the containing circle. The angular derivative of the plane has modulus $r|\sin\theta|$, measuring $\theta$ from the incidence axis. The orders $|n|\le m$ of $w_\theta$ contribute at most $C m^2/\sqrt r$ by Cauchy–Schwarz, the coefficient bound, and $|H_n(r)|\le r^{-1/2}$ there. For $n>m$ the individual scalar majorants with Hankel factors in the all-size proof decrease by at least a factor two with each next order. Multiplying by $n$ and summing the geometric majorant bounds both high tails by $C(m+1)(1+S)/\sqrt r$. It follows that
\[
          |\sin\theta|\le C m^2/r^{3/2},\qquad
          |r\sin\theta|\le C m^2/\sqrt r.
\]
Thus a farthest contact with $r$ comparable to $m^2$ has transverse displacement at most $Cm$ from the incidence axis. This restriction applies to the farthest smooth contact; the angular shadow estimate (3) controls all pressure zeros on a radial interval.

## A farthest-point jet can occur at radius proportional to $m^2$

The second-order contact tests also permit this radius scale at a single point. For every sufficiently small fixed $\tau>0$ and every sufficiently large integer $J$ there are even modal coefficients $z_{-n}=z_n$ with $b_n=i^{|n|}z_n$ supported on $|n|\le J$, satisfying the optical identity and, for the incident plane $p=e^{ix}$, the exact relations
\[
 U=U_\theta=0,\qquad U_{\theta\theta}=U_r
       \quad\text{at }(r,\theta)=(\tau J^2,0).                       \tag{4}
\]
This last relation implies $U_{tt}=(r+1)U_r/r^2$ for a unit tangent $t$ to the circle. It has the inward curvature sign of a wall achieving a radial maximum, even with strictly more curvature than the enclosing circle. Taking $J=\lfloor m/8\rfloor$ keeps every order below the high-order tail threshold of the all-size bound. These model coefficients are an obstruction to further radius gains from a single second-order contact, the optical identity, and that tail bound alone.

Write $x_n=n/J$ and use the norm $\|z\|^2=J^{-1}\sum_{|n|\le J}|z_n|^2$ on even sequences. At $r=\tau J^2$ set
\[
 h_n=\sqrt r\,e^{-ir}i^{|n|}H_{|n|}^{(1)}(r),\qquad
 g_n=\sqrt r\,e^{-ir}i^{|n|}(H_{|n|}^{(1)})'(r).
\]
For fixed $\tau$, (1) gives $h_n=c_0 e^{ix_n^2/(2\tau)}+o(1)$ uniformly for $|n|\le J$. The same energy estimate bounds the derivative of the normalized radial error, so $g_n$ stays uniformly bounded. Evenness enforces $U_\theta=0$. Since $p_{\theta\theta}=-ir e^{ir}$ and $p_r=i e^{ir}$, (4) reduces exactly to the two equations
\[
 \frac1J\sum h_n z_n=-\sqrt\tau,\qquad
 \frac1J\sum (x_n^2 h_n+J^{-2}g_n)z_n=-i\sqrt\tau(\tau+J^{-2}).
\]
The Gram matrix of these two functionals on the even subspace converges, by Riemann sums, to $|c_0|^2$ times the Gram matrix of $1,x^2$ on $[-1,1]$. This positive matrix is independent of $\tau$. Replace $z_n$ by $-1/2+u_n$. The adjustments to the two right-hand sides are, in the limit $J\to\infty$, fixed multiples of $\int_{-1}^1 x^{2j} e^{ix^2/(2\tau)}dx$ for $j=0,1$. These integrals are $O(\sqrt\tau)$ by the bounded Fresnel primitive and the bounded variation of the weights. Hence, taking $\tau$ small first and $J$ sufficiently large afterward, the least-norm solution for $u$ has norm less than $1/2$. The optical equality is exactly $\|u\|^2=(2J+1)/(4J)$. The even nullspace of the two moment rows has positive dimension, and adding a vector from it perpendicular to the least-norm solution reaches this sphere. This proves the exact contact construction. Whether a continued physical field vanishes on an entire wall remains additional information.

More generally fix any finite integer $d\ge1$. Impose vanishing of the Taylor coefficients through degree $2d$ of $\theta\mapsto U(r-\theta^2/2,\theta)$ at zero. This prescribed test arc has a strict local maximum of its radius. Odd derivatives vanish by evenness. The scattered row for derivative $2j$, after scaling the equation by $\sqrt r\,e^{-ir}/J^{2j+1}$ and writing the sum with factor $1/J$, has entries
\[
      (-1)^j x_n^{2j}h_n+O_{d,\tau}(J^{-2}),\qquad 0\le j\le d.
\]
Indeed every term differentiating the radial factor loses at least two angular derivatives of $e^{in\theta}$. Each fixed radial derivative of $H_{|n|}^{(1)}$ has size $O_{d,\tau}(r^{-1/2})$ at $r=\tau J^2$, by (1), its first-derivative energy estimate and the Bessel ODE. For the incident field the $2j$-th derivative divided by its phase $e^{ir}$ is a polynomial in $r$ of degree at most $j$, since $(r-\theta^2/2)\cos\theta-r$ starts at degree two. Thus the normalized right-hand side has limit $O_d(\sqrt\tau\,\tau^j)$ for each $j$, including order zero. The limiting Gram matrix now comes from $1,x^2,\ldots,x^{2d}$, and the centering integrals are again $O_d(\sqrt\tau)$. Taking $\tau$ small depending on $d$ and using the same nullspace completion enforces every one of the exact finite Taylor equalities and flux conservation. No fixed finite Taylor order at a single putative contact, even on a prescribed locally smooth extremal arc, improves the power $m^2$ using these coefficient constraints.
