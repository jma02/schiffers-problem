# Signed high-frequency transfer through a circular collar with a gap

The circular dipole gives an exactly solvable test for controlling a detached nodal wall with one real function of angle. Distributed infinitesimal sources on a full offset circle can realize all sufficiently high angular harmonics. Their transfer factors decay geometrically. Removing a fixed open angular sector creates another obstruction, even to matching one specified low harmonic through consecutively higher orders. This section computes the rate and distinguishes it from the exact ordinary-obstacle [collar exclusion](one-accessible-satellite-excludes-the-explicit-dipole-insertion.md).

Take $r>0$ with $kr=j_{1,1}$ and reference field $J_1(k|x|)e^{it}$. Its normal phase on the nodal circle is $e^{it}$ up to constant sign. At this state the signed variation of the best radial minimum at $r$ is a constant sign times $\Im(e^{-it}V(r,t))$. Place a source density $h(\phi)e^{i\phi}$, with real $h$, on the concentric circle of radius $R>r$, and use the outgoing free single layer. A passive Born perturbation from this reference field has the additional real factor $-J_1(kR)$. We assume this factor is nonzero when discussing passivity. Signed controls are allowed in all the impossibility conclusions below.

Set $\rho=r/R$ and $\tau=\log(R/r)$. Graf addition gives the scalar single-layer multipliers
\[
 S_m=\frac{i\pi R}{2}J_{|m|}(kr)H^{(1)}_{|m|}(kR).
\]
Reality of $h$ and the angular phase shift give the signed-trace multipliers
\[
 T_\ell=\frac{S_{\ell+1}-\overline{S_{1-\ell}}}{2i},\qquad T_{-\ell}=\overline{T_\ell}.
\]
In particular $T_0=0$. For fixed positive gap and $\ell\to+\infty$,
\[
 T_\ell=\frac{R(\rho-\rho^{-1})}{4i\ell}\rho^\ell\,[1+O(1/\ell)].
\]
Indeed $J_m(kr)Y_m(kR)=-\rho^m(1+O(1/m))/(\pi m)$ by the two fixed-argument Bessel expansions, and $J_m(kr)J_m(kR)$ is superexponentially small. Thus there are only finitely many exceptional orders where $T_\ell=0$. For the self-circle single-layer test, after dividing out the vanishing passive prefactor and allowing unit source density, the leading order is $iR/(2\ell^2)$. This follows from the next product term $(k^2R^2-k^2r^2)/(4m)$, which vanishes at $R=r$. The positive and negative dipole sidebands cancel at leading order on the same circle. [Graf addition](https://dlmf.nist.gov/10.23) · [Bessel power series](https://dlmf.nist.gov/10.8)

A version with true Dirichlet boundary data uses the bounded resonator $B_R$, with $kR=j_{1,p}$, $p>1$. For a shape tangent at a fixed double eigenvalue the boundary value of the eigenfunction variation is proportional to $h e^{it}$ on this circle. Restricting $h$ to have vanishing mean and second harmonics ensures its data are orthogonal to the two dipole conormals, as required by the Dirichlet Fredholm alternative. On the inner nodal circle the homogeneous ambiguity vanishes. The same signed multiplier formula holds with $S_m=J_{|m|}(kr)/J_{|m|}(kR)$ for $|m|\ne1$, and the missing input dipoles set to zero. Now $T_\ell\sim(\rho-\rho^{-1})\rho^\ell/(2i)$. This is a bounded eigenfunction shape-derivative model. A sealed outer circle does not supply a physical exterior traveling wave to its interior.

## Unavailable arcs and the cost of matching one low mode

Consider either multiplier above and suppose the real control is supported outside a fixed arc $|t-t_0|<a$, $0<a<\pi$. Write $E$ for the finite set of nonnegative exceptional orders and include zero in it. Take any fixed $M\notin E$, $M>0$, and set $g(t)=\cos(M(t-t_0))$. If $Th$ and $Tg$ agree through orders $|\ell|\le N$, then for large $N$
\[
 \|h\|_{\rm TV}\ \ge\ cN^{-b}\exp\!\left(2\lfloor N/2\rfloor\,2\operatorname{asinh}(\tan(a/2))\right),
\]
where $b,c$ may depend on the fixed gap and multiplier. Densities are identified with signed measures on the circle. The lower bound is valid even for angular point controls and both signs. As the gap shrinks, the exponent per added order is asymptotic to its half-width $a$. The constants in this fixed-gap bound have no asserted uniformity as $a\downarrow0$.

Let $n=\lfloor N/2\rfloor$, $Y(t)=(2\cos(t-t_0)+1-\cos a)/(1+\cos a)$ and $L=\operatorname{arcosh}Y(t_0)=2\operatorname{asinh}(\tan(a/2))$. With $C_n$ the Chebyshev polynomial put $P=(C_n(Y(t))/C_n(Y(t_0)))^2$. This nonnegative polynomial has angular degree $2n$, is at most one everywhere, and is at most $4e^{-2nL}$ outside the gap. Set $D=\prod_{m\in E}(\partial_t^2+m^2)$, of order $b_0$. On the control support $|DP|\le C n^{2b_0} e^{-2nL}$ by Markov's polynomial derivative inequality on $[-1,1]$ applied to $C_n^2$ and the chain rule. Since $DP$ has no exceptional Fourier coefficients,
\[
 \int DP\,dh=\int g\,DP\,dt=\int (Dg)P\,dt.
\]
Here the Fourier convention for a density is $dh=h(t)dt$. The function $Dg$ is a nonzero constant multiple of $g$. On a sufficiently short fixed interval about $t_0$ it has a fixed strict sign. The mass of $P$ there is at least $c/\sqrt n$, because $\operatorname{arcosh}Y(t)\ge L-C(t-t_0)^2$ near $t_0$. Its mass outside that interval is exponentially small since $Y(t)$ achieves its unique maximum at $t_0$. Comparing the two sides yields the bound with $b=2b_0+1/2$.

There is also an exact obstruction for any finite number of staggered circular controls at distinct radii $r<R_1<\cdots<R_s$. Assume the control on each radius leaves some open gap, with possibly different gaps in different rows. A nonzero trigonometric polynomial cannot be their combined signed output. For large $m$, divide the equation by $T^{(1)}_m$. The output has finitely many coefficients and $T^{(j)}_m/T^{(1)}_m=O((R_1/R_j)^{|m|})$ for every $j>1$ in the single-layer family. Consequently the Fourier coefficients of $h_1$ decay exponentially if the other controls are finite signed measures. The first control is real analytic and vanishes on its open gap, hence is zero identically. Repeating gives the assertion. For controls on the same radius the hypothesis applies to their combined support. Weak-* compactness of bounded measures also excludes convergence to such a nonzero polynomial with a uniform total-variation bound when the number of fixed gapped rows is finite. This last obstruction concerns a specified class of target data and a circular linear model. The nonlinear field of an extended native sector, or a target carrying precisely the branch singularities of its controls, has additional structure.
