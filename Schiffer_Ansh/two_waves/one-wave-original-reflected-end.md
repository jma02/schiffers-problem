# One prescribed wave at the original reflected end, without a series assumption

Take the planar sound-soft rational exterior of [the arbitrary pole count theorem](any-number-of-nonzero-simple-poles.md), regular and injective on the closed exterior and with distinct, nonzero, simple interior poles. Use **one** direction $d$ at any $k>0$. A proposed second wall gives a reached arc of common zeros of the measured total field and its physical conjugate. Consider its complex continuation in the product of covers of [the trace formula](rational-exteriors-and-algebraic-arcs.md), on an irreducible curve through the arc. Write
$$
 A(t)=f(1/t)-f(1),\qquad B(u)=\overline{f(\bar u)-f(1)},\qquad
        \alpha=ik\bar d/2,\quad\beta=ikd/2,\quad\alpha\beta=-\lambda=-k^2/4.
$$
The incident planes after normalization are $e^{\pm(\alpha X+\beta Y)}$, where $X=A(t)$ and $Y=B(u)$. The rim has $t=u$.

**Theorem.** Suppose the curve contains a sequence $t,u\to0$. Put $T=A(u)$ and $M=\max(|X|,|T|)$. Suppose the two accesses have compact prefix lengths totaling $o(M)$ with turns moved to the cutoff circles as in [the compact path bound](rational-exterior-degree-two.md). If along the sequence
$$
           \max(|\Re(\alpha X)|,|\Re(\alpha T)|)\ge c M                   \tag{1}
$$
for fixed $c>0$, the original arc lies on the rim. The reflected statement at $t,u\to\infty$ uses $B(t),B(u)$ and $\beta$.

This includes two opposite illuminations since just the first is used. The [one-wave algebraic proof](one-wave-rational-exteriors-and-algebraic-arcs.md) compared two expansions of a common series in fractional powers. Here the curve may have infinitely many branches. We construct a comparison solution on a sector wider than a half-plane. An identity of smaller growth forces a branch of the proposed zero curve to agree **exactly** with a zero of this comparison solution.

## 1. A branch on a growing sector

Since $A$ has a simple pole and $B$ is holomorphic and nonconstant at zero, write
$$
        Y=y(T)=y_0+a_m T^{-m}+O(T^{-m-1}),\qquad m\ge1,\quad a_m\ne0,       \tag{2}
$$
a convergent expansion. Choose the sign so the larger of the two signed real exponents in (1) is positive, passing to a subsequence and renaming the signed exponents $\alpha,\beta$ if needed. Denote the corresponding fields by $U_+,U_-$. The diagonal solution at $X=T$ with the matching horizontal determination is zero, whereas the proposed horizontal determination can be different.

We record how a growing sector is reached. The argument of (12)–(13) in [the degree two proof](rational-exterior-degree-two.md), with coordinates interchanged, uses the angular lower bound only to obtain (1) at this step. In detail, the leading terms in $U_+$ are $e^{\alpha X+\beta y(T)}$ and $-e^{\alpha T+\beta y(T)}$. Subtract the plane and use the reflected trace estimate (6) there for the vertical trace. Up to the last vertical integral, the remaining log cost is $O(1+\sqrt M+\text{prefix length})$. When $\Re(\alpha T)\ge c M/2$ the last integral is $O(e^{\Re(\alpha T)}/M)$ up to the same error by (11) there, since the fixed horizontal argument has size at most $M$ and $y'=O(T^{-2})$. When $\Re(\alpha T)< c M/2$ use the upper estimate in (6) with exponent loss less than $c M/8$, and kernel cost polynomial in $M$ times $e^{O(\sqrt M)}$. Thus both real exponents must be at least $c M/2$ and the two leading terms cancel to relative error $O(1/M)$.

At a sufficiently far point choose $C$ with $e^{\alpha C}=1$ and $X=T+C+O(1/M)$. Keep this point, these determinations and this $C$ fixed from now on. Increase $\alpha T$ along a rightward horizontal ray, and in a small sector about it. In a fixed small disk about $X=T+C$ both real exponents grow at least proportionally to $M$ plus the distance advanced, and the same estimates apply with only bounded changes in the prefix lengths. Dividing by $e^{\alpha T+\beta y(T)}$ and applying Rouché around the simple zero of $e^{\alpha(X-T)}-1$ gives a holomorphic branch
$$
                  X=T+b(T),\qquad b(T)=C+O(1/|T|).                         \tag{3}
$$
Both fields vanish there by continuation from the initial common curve germ in the smooth scalar graph. At infinity this branch extends to any fixed closed subsector of $|\arg(\alpha T)|<\pi/2$ joined to the ray, since the same uniform simple-root comparison applies once $|T|$ is sufficiently large with $C$ fixed.

## 2. Separating the two incident exponentials

Take $0<\epsilon<\pi/40$. Work on the sector
$$
        -\pi/2+4\epsilon\le\arg(\alpha T)\le\pi/2+6\epsilon                 \tag{4}
$$
and a slightly larger open sector, for sufficiently large $|T|$. For each sign use $(a,b_0)=(\alpha,\beta)$ or $(-\alpha,-\beta)$ respectively. Write $E(T)=e^{aT+b_0 y(T)}$ and $J(w)=\sum_{n\ge0}(-\lambda w)^n/(n!)^2$. We construct
$$
 \begin{aligned}
 P(X,T)&=e^{aX+b_0y(T)}+h(T)+
    \int^T X J'(X(y(T)-y(v))) h(v)y'(v)\,dv,\\
 h(T)&=-E(T)-
    \int^T T J'(T(y(T)-y(v))) h(v)y'(v)\,dv.                               \tag{5}
 \end{aligned}
$$
Here $v=T-l$, the integral runs from infinity to $T$, and the lag $l$ runs on a ray whose angle in $\alpha l$ is $-\pi/2+2\epsilon$ for the plus sign and $3\pi/2-2\epsilon$ for the minus sign. Thus $\Re(al)\ge c_\epsilon |l|$ in both cases. The rays stay a positive angular distance from (4).

For precision, use the domain of $T$ outside a large circle, with angular distance from the lag ray greater than $\epsilon$ and distance from the closed lag ray greater than a large constant $R_0$. Require $|T|>R_0$ for the circle. This domain contains (4) sufficiently far out and is preserved under $T\mapsto T-l$. Indeed subtracting along the ray increases distance from it weakly and moves the direction toward the opposite ray. We have $|T-l|\ge c_\epsilon(|T|+|l|)$. On writing the equation for $h/E$ the ratio $|E(T-l)/E(T)|$ is at most $C e^{-c_\epsilon|l|}$, and $|T(y(T)-y(T-l))|$ is bounded by (2). Hence the integral operator on bounded holomorphic functions has norm at most $C_\epsilon R_0^{-m}$, using $|y'(v)|\le C|v|^{-m-1}$. The series of iterates converges uniformly for large $R_0$. This proves (5) with $h/E=-1+O(|T|^{-m})$ and gives $P(T,T)=0$. For each fixed $T$, $P$ is entire in $X$ and $P-e^{aX+b_0y(T)}$ is bounded by $C_T e^{C_T\sqrt{|X|}}$ by (5). For any fixed $K$ we have
$$
               P(T+b,T)/E(T)=e^{ab}-1+O_K(|T|^{-m})
                              \qquad (|b|\le K).                           \tag{6}
$$

We show that on either horizontal determination at issue
$$
  R_\pm(X,T)=U_\pm(X,y(T))-P_\pm(X,T)
                     =O_K(\exp(C_K\sqrt{|T|}))\quad(|X-T|\le K)            \tag{7}
$$
uniformly on (4), with a slightly larger sector allowed. First, the lag integrals can be split at a fixed large initial $T_0$ in the domain, followed by an ordinary path to $T$. Indeed for frozen $X,y(T)$ the integrand is holomorphic in $v$ in the slit domain just described, which is simply connected by its radial description. The two far ends along parallel rays can be joined with vanishing error by exponential decay of $E$ there. This represents $P$ as a plane plus vertical data $h$ and an initial term small in $X$.

Use the same splitting for the vertical scattered trace of $U_\pm$ with the initial access fixed at $T_0$. On the **matching** horizontal determination evaluate the difference at $X=T$, where both fields in the subtraction vanish. For $r(T)$ equal to the true vertical scattered trace minus $h(T)$ this gives
$$
  r(T)+\int_{T_0}^T T J'(T(y(T)-y(v)))r(v)y'(v)\,dv=O(e^{C\sqrt{|T|}}).      \tag{8}
$$
Indeed the horizontal scattered trace has this bound on all fixed angular intervals by the exterior trace estimate. All initial histories have this bound also, including the fixed lag tail by (5). Take an initial bounded arc to the required direction at a fixed large radius, then a radial segment. With $s=|v|$, $t_0=|T|$ the absolute radial kernel including the derivative is at most
$$
                         C t_0 s^{-2}\exp(C\sqrt{t_0/s}).
$$
Multiply by $\exp(-A(\sqrt{t_0}-\sqrt{s}))$. On the first half of the segment the integral tends to zero for a sufficiently large fixed $A$. On $s\ge t_0/2$ it is $O(t_0^{-1/2})$ since the remaining exponential weight integrates to $O(\sqrt{t_0})$. The running supremum of $|r|e^{-A\sqrt{|T|}}$ in (8) is therefore bounded. Substitution in the split formulas for $|X-T|\le K$ proves (7) even with the proposed horizontal determination, since only the small horizontal history changes. Also for fixed $T$, $R_\pm$ have growth at most $C_T e^{C_T\sqrt{|X|}}$ along any fixed lifted exterior ray in $X$.

## 3. The product identity forces exact agreement

We use the following consequence of Jensen's formula. A holomorphic function for large $T$ on (4) and a neighborhood of it, bounded by $C e^{C\sqrt{|T|}}$, which is $O(e^{-c|T|})$ on closed growing subsectors $|\arg(\alpha T)|<\pi/2$ within (4) (with $c$ depending on the subsector), vanishes identically. Indeed write $w=e^{-5i\epsilon}\alpha T$ and restrict to $\Re w\ge A$ for large $A$. Multiply by $\exp(-C'\sqrt w)$ with $C'$ sufficiently large to obtain a bounded holomorphic function there. On the lower half of the boundary line it decays exponentially in $|\Im w|$ at infinity, since the limiting angle in $\alpha T$ is $-\pi/2+5\epsilon$. Unless identically zero, a bounded holomorphic function has integrable negative boundary logarithm against harmonic measure by mapping a nonzero interior point to the disk origin and using Jensen and Fatou. The asserted decay contradicts the density comparable to $(1+|\Im w|^2)^{-1}$.

By (6) the simple root near $C$ of $P_+(T+b,T)=0$ is holomorphic on (4) for large $T$. Denote it by $b_+(T)$. On closed growing subsectors there,
$$
                            b(T)-b_+(T)=O(e^{-c|T|})                       \tag{9}
$$
by (7) and the simple-root bound on the normalized equation. At either sign the two factors $E_+(T)$ and $E_-(T)$ multiply to one. Thus the function
$$
 D(b,T)=P_+(T+b,T)P_-(T+b,T)-R_+(T+b,T)R_-(T+b,T)
$$
has modulus at most $C_K e^{C_K\sqrt{|T|}}$ for $|b|\le K$ throughout (4). Choose $K>|C|+4$. The zero identities of the field and its conjugate give $D(b(T),T)=0$ on the growing sector. By (9) and Cauchy's inequality, $D(b_+(T),T)$ decays exponentially on the growing subsectors. The preceding uniqueness argument makes it zero throughout (4).

If the two branches differ, the quotient $D(b,T)/(b-b_+(T))$ in the variable $b$ is holomorphic, still zero at $b(T)$ by the identity theorem, and still has the same type of growth by the maximum principle on a fixed circle about $C$. Repeating the comparison makes every Taylor coefficient at $b_+(T)$ vanish. More explicitly use a circle of radius two about $C$, on which $|b-b_+(T)|\ge1$ for all sufficiently large $T$. Division at each step preserves the same bound on this circle. Thus $D(\cdot,T)$ must vanish identically for every such $T$.

This is impossible. Fix one such $T$. Continue $X=T+b$ in the exterior chart to a ray with $\alpha X$ positive real. Along that ray $R_+R_-$ has modulus at most $C_T e^{C_T\sqrt{|X|}}$ by Section 2, while $P_+$ has modulus at least $c_T e^{|\alpha X|}$. The identity would give exponential decay of $P_-$ and hence also of the entire function
$$
                      P_-(X,T)-e^{-\alpha X-\beta y(T)} .
$$
The latter has growth at most $C_T e^{C_T\sqrt{|X|}}$ on the entire plane. Such a function decaying exponentially on one ray must vanish. For instance take a half-plane with that ray in its boundary and multiply by a decaying square-root exponential after rotation as above, using $\sqrt{1+w}$ for $\Re w\ge0$. This contradicts its value $h_-(T)\ne0$ at $X=0$ from (5).

We conclude $b=b_+$ on the growing sector. Hence both actual zero identities hold along this holomorphic graph throughout (4) by analytic continuation. In particular on a fixed ray in (4) where $\Re(\alpha T)\le-c|T|$,
$$
                   P_-(T+b_+(T),T)/E_-(T)=O(e^{-c'|T|})                    \tag{10}
$$
by (7). The extension into a negative sector has provided a second expansion of the **same** function on the **same** ray.

## 4. Comparing the coefficients

For clarity we verify the precision needed in this step. The calculation in [Section 1 of the one-wave algebraic proof](one-wave-rational-exteriors-and-algebraic-arcs.md) applies to (5) on the entire sector because the lag rays always satisfy $\Re(al)\ge c_\epsilon|l|$. First,
$$
 \frac{h(T)}{E(T)}=-1-\frac{\lambda T y'(T)}{a}+O(|T|^{-m-1}).
$$
Indeed for short lags use $J'(0)=-\lambda$, $h(v)/E(v)=-1+O(|v|^{-m})$ and $E(T-l)/E(T)=e^{-al}(1+O(|l|\,|T|^{-m-1}))$. The variation of $y'$ is $O(|l|\,|T|^{-m-2})$ and the kernel correction before multiplication by $Ty'$ is $O(|l|\,|T|^{-m})$. The tail $|l|>|T|/2$ is exponentially small by the lag bound. Differentiating (5) in $X$ uses $(wJ'(w))'=-\lambda J(w)$. Uniformly for $|X-T|\le K$ this yields
$$
 \frac{P_X(X,T)}{E(T)}
 =a e^{a(X-T)}
       +\lambda\left(\frac{y'(T)}{a}-\frac{y''(T)}{a^2}\right)
       +O_K(|T|^{-m-3}).                                                    \tag{11}
$$
In fact, writing $y',y''$ at $T$, the integrand of the correction divided by $\lambda$ is
$$
        e^{-al}(1-\lambda T l y')(1+\lambda T y'/a)(y'-l y'')
$$
up to $O_K(e^{-c_\epsilon |l|}(1+|l|)^4 |T|^{-m-3})$ on the short part, decreasing $c_\epsilon$ if needed. This follows by Taylor expansion of $J$ and $y$ using (2). Terms quadratic in $T y'$ after multiplication by $y'$ are $O(|T|^{-3m-1})$. The potentially larger term proportional to $T(y')^2$ cancels since $\int_0^\infty e^{-al}(1/a-l)\,dl=0$ along the lag ray. This also verifies (11) when $m=1$.

Integrate (11) from $X=T$ to $T+b_+(T)$ on the ray of (10). For each sign we have $P(T,T)=0$, and the normalized final value is zero or exponentially small. Since $e^{aC}=1$ and $b_+=C+o(1)$, first $b_+-C=O(|T|^{-m-1})$, then
$$
        b_+(T)-C=-\lambda C y'(T)/a^2+\lambda C y''(T)/a^3
                              +O(|T|^{-m-3}).
$$
Subtract the two equations at $a=\alpha,-\alpha$. By (2), $y''(T)=m(m+1)a_m T^{-m-2}+O(T^{-m-3})$, so $C=0$. The unique comparison root near zero is exactly zero by $P_+(T,T)=0$. This gives $X=T$, hence $t=u$ by the simple pole chart. The identity continues back to the physical arc, proving the theorem. Exchanging the two physical coordinates gives the reflected statement at infinity.

**What worked.** The two comparison solutions have reciprocal exponential factors even where one grows rapidly. Taking their product and subtracting the product of the two remainders gives a function of lower growth. It cannot vanish identically in the horizontal variable. Its zero on the proposed branch forces exact agreement with a comparison root by half-plane uniqueness and repeated division.

**Where this stops.** Condition (1) matters. With a single direction the two exponents can both be nearly imaginary. There are also other possible pairings of ends. This result does not by itself identify arbitrary obstacles from opposite directions.

[Checks](check_sectorial_lags.py) verify the two lag directions, both signs of the endpoint expansion, the moment cancellation, and the shift obstruction at the original reflected end.
