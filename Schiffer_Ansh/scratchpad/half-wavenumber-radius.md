# A sound-soft obstacle in three dimensions with $ka\le 1/2$

**Theorem.** Fix $k>0$ and one incident direction. If one of two admissible sound-soft obstacles lies in a ball of radius $a$ with $ka\le 1/2$, then equality of the full complex far fields implies equality of the obstacles. The second obstacle can have any size, location, shape, and number of components allowed in Problem 1.

The original [one-sided estimate](one_sided_small.md) gave $ka\le 1/200$. The following calculation improves three of its estimates and uses the same common-enclosure theorem of [Colton and Sleeman](https://doi.org/10.1093/imamat/31.3.253). The numerical constant here is sufficient. Its optimal value is unknown in this experiment.

## 1. Estimate the field of the small candidate

Translate and scale so that $k=1$, the enclosing ball is centered at the origin, and its radius is $a\le 1/2$. A constant phase can be removed from both fields. Put $u^i=e^{ix\cdot d}$ and extend $w=u^s$ through the obstacle by $-u^i$. The matching traces give $w\in H^1(B_1)$.

Let $T$ be the outgoing Dirichlet-to-Neumann map on the unit sphere, with radial derivative taken in the increasing direction. The exact modal bound $-\operatorname{Re}\langle Tf,f\rangle\ge\|f\|_{L^2(\partial B_1)}^2$ is proved from the spherical Hankel recurrence in [the initial estimate, part 1](one_sided_small.md). Use the form

$$
A(v,z)=\int_{B_1}(\nabla v\cdot\nabla\bar z-v\bar z)
      -\langle T(v|_{\partial B_1}),z|_{\partial B_1}\rangle .
$$

Write $P=\|\nabla v\|_2^2$, $M=\|v\|_2^2$ and $S=\|v\|_{L^2(\partial B_1)}^2$. Consider the positive radial polynomial

$$
h(r)=1-\tfrac56r^2+\tfrac16r^4 .
$$

It satisfies $-\Delta h-5h=\tfrac56r^2(1-r^2)\ge0$ and $h'(1)=-3h(1)$. Integration by parts with $v=h(v/h)$ gives

$$
P+3S=\int_{B_1}h^2|\nabla(v/h)|^2
           +\int_{B_1}\frac{-\Delta h}{h}|v|^2\ \ge 5M .
$$

This identity holds for complex $H^1$ functions by density, since $h\ge1/3$ on the closed ball. Thus

$$
\operatorname{Re}A(v,v)\ge P+S-M\ge \tfrac23(P+M).
$$

Set $t=a/(1-a)$. Choose the radial cutoff $\chi=1$ on $r\le a$, $\chi=t(1/r-1)$ on $a<r<1$, and $\chi=0$ on $r\ge1$. It has

$$
\|\nabla\chi\|_2^2=4\pi t,\qquad
\|\chi\|_2^2=4\pi a^2/3.
$$

For the latter identity, the integrals inside and outside $B_a$ give $4\pi[a^3+t^2(1-a)^3]/3$. Put $b=-\chi u^i$. As $\chi$ is real, the cross term between $\nabla\chi$ and $i\chi d$ vanishes, so $\|b\|_{H^1}^2=4\pi(t+2a^2/3)$.

The test $w-b$ vanishes in the obstacle. The exterior weak equation gives $A(w,w-b)=0$, including the exact outgoing condition on $\partial B_1$. Since $b$ has zero outer trace, Cauchy–Schwarz now gives

$$
\tfrac23\|w\|_{H^1}^2\le\operatorname{Re} A(w,w)
=\operatorname{Re} A(w,b)\le \|w\|_{H^1}\|b\|_{H^1}.
$$

## 2. Bound the scattered field everywhere outside radius 3

Let $\eta=1-\chi$ and write $\Phi(x,y)=e^{i|x-y|}/(4\pi|x-y|)$. The field $\eta w$ vanishes throughout the enclosing ball $B_a$ and equals $w$ outside $B_1$. Apply the free-space outgoing Green representation to $(\Delta+1)(\eta w)$. Since $(\Delta+1)\Phi=-\delta$, integration by parts once in the cutoff gives

$$
w(x)=-\int_{B_1}\nabla\eta(y)\cdot
  [\Phi(x,y)\nabla w(y)-w(y)\nabla_y\Phi(x,y)]\,dy,\qquad |x|\ge3 .
$$

This is a weak identity for Lipschitz cutoffs, also obtained by smoothing in the free annulus. If the obstacle touches the sphere of radius $a$, carry out the estimates with inner cutoff radius $a'>a$ and let $a'\downarrow a$ in the continuous bounds below. Cauchy–Schwarz bounds $|w(x)|^2$ by $\|w\|_{H^1(B_1)}^2$ times the integral of $|\nabla\eta|^2(|\Phi|^2+|\nabla_y\Phi|^2)$.

For $s=|x-y|\ge2$,

$$
|\Phi|^2+|\nabla_y\Phi|^2
=\frac{1}{16\pi^2}\left(\frac2{s^2}+\frac1{s^4}\right)
\le\frac{9}{128\pi^2s}.
$$

On each centered sphere of radius at most 1 the average of $1/|x-y|$ in $y$ is $1/|x|$, by the mean-value property for the harmonic Newton kernel. The weight $|\nabla\eta|^2$ is radial, so its integral against this kernel is exactly $\|\nabla\chi\|_2^2/|x|$. Combining the estimates gives

$$
\sup_{|x|\ge3}|w(x)|^2
\le \frac94\frac38\,t(t+2a^2/3)
\le \frac{27}{32}\left(1+\frac16\right)
=\frac{63}{64}<1 .
$$

## 3. Exclude every competing obstacle

If an equal-data candidate reached radius 3 or farther, choose its farthest point $p$. The open ray from $p$ in the radially outward direction is in the unbounded common exterior. Rellich and unique continuation give equality of the total fields there. By continuity the field of the small obstacle vanishes at $p$, since the competing obstacle is sound-soft. This contradicts $|u^i|=1>|w(p)|$. Both obstacles therefore lie in $B_3$ in scaled coordinates.

The first Dirichlet eigenvalue of $B_3$ is $(\pi/3)^2>1$. If the obstacles differed, the usual sound-soft discrepancy component inside $B_3$ would have Dirichlet eigenvalue $1$, contradicting domain monotonicity. The Sobolev justification for irregular discrepancy components is in [the phase experiment](phase.md).

**What worked.** The radial harmonic cutoff bounds the cost of the obstacle independently of its boundary area. The same cutoff also makes the angular average of the free-space kernel available. This proves a strict bound at the endpoint $ka=1/2$ without resolving a near-zero numerically.

**Where it stops.** The bound grows with $a$. For a general-size obstacle the argument cannot force the competing obstacle into a ball whose first eigenvalue exceeds $k^2$. An exterior pointwise estimate on the scattered field alone supplies no Dirichlet eigenvalue exclusion for the hard boundary condition.
