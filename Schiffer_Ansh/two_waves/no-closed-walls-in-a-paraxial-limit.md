# A paraxial limit excludes closed Dirichlet walls, even at wavelength scale

Let $h\to0$ and suppose that on a fixed open set $G$ in the $(S,T)$ plane smooth complex functions $v_h$ satisfy
$$
            (v_h)_{TT}+2i(v_h)_S+h^2(v_h)_{SS}=0,\qquad
                  v_h\longrightarrow v \text{ in } C^\infty_{\rm loc}(G).
                                                                    \tag{1}
$$
Assume that at each point of $G$ some transverse derivative $\partial_T^n v$ is nonzero, allowing $n=0$. This holds if $v$ is real analytic and not identically zero on any component. Indeed $v_S=(i/2)v_{TT}$ then determines all derivatives from the transverse ones.

**Theorem.** For any compact $K\subset G$ and all sufficiently small $h$, there is no nonempty bounded connected smooth domain $\Omega_h$ with
$$
           \overline{\Omega_h}\subset K,\qquad
                             v_h|_{\partial\Omega_h}=0.             \tag{2}
$$
A $C^2$ boundary suffices. No uniform bounds on its curvature, diameter from below, or topology are required. The result allows isolated zeros and open arcs of zeros.

**Application to scattering.** In Cartesian coordinates with incidence along $x$, let $S=x/h,\ T=y/h^2,\ k=h^{-3}$. For an exact Helmholtz solution $U$ put
$$
                   v_h(S,T)=e^{-ikx}U(x,y).
$$
This gives the equation in (1) exactly. The conclusion rules out a detached sound-soft component inside the indicated compact region whenever the physical fields agree up to that wall and the stated convergence and nonflatness hold. Proving these hypotheses for a particular scattering configuration is a separate step. The [two-sided collar](two-sided-clearance-through-grazing.md) already excludes crossing of the whole analytic convex wall for two opposite waves at high frequency.

## 1. Two elementary polynomial facts

Give variables $s,t$ weights two and one respectively. For $n\ge0$ the unique polynomial homogeneous of weight $n$ with coefficient one at $t^n$ solving $P_{tt}+2iP_s=0$ is
$$
           P_n(s,t)=\sum_{j=0}^{\lfloor n/2\rfloor}
             \frac{n!}{j!(n-2j)!}\left(\frac{is}{2}\right)^j t^{n-2j}.
                                                                    \tag{3}
$$
This follows by the equation or the generating function $\exp(tz+isz^2/2)$. Every nonzero homogeneous solution is a scalar multiple, by the recursion from $s=0$.

For $s\ne0$ its roots in $t$ are $\sqrt{-is}$ times the distinct real roots of the monic Hermite polynomial with generating function $\exp(tz-z^2/2)$. To recall the elementary reason, that polynomial is $(-1)^n e^{t^2/2}\partial_t^n e^{-t^2/2}$ by Taylor expansion. It is orthogonal to all polynomials of lower degree with Gaussian weight by integration by parts. If it had fewer than $n$ real sign changes, multiplying by the product of the corresponding linear factors would contradict orthogonality. In particular zero occurs only for odd $n$, simply.

First, for a smooth solution $v_{tt}+2iv_s=0$ with the nonflatness assumption, the common zeros of $v,v_t$ are isolated. At such a point take the least $n$ with $\partial_t^n v\ne0$, so $n\ge2$. Center coordinates there and expand $r^{-n}v(r^2s,rt)$ as $r\downarrow0$. It converges in $C^1$ on compact sets to a nonzero multiple of $P_n$, since all derivatives of weight below $n$ vanish by the equation. On $\max(\sqrt{|s|},|t|)=1$, $P_n$ and $(P_n)_t$ have no common zero, by simplicity for $s\ne0$ and $P_n(0,t)=t^n$. This proves isolation.

Second, for any real $a$, a nonzero complex polynomial $p$ satisfying
$$
                      p_{tt}+2ip_s+a^2 p_{ss}=0                     \tag{4}
$$
has real zero set contained in a horizontal line and a finite set. In fact its highest weighted part is a nonzero multiple of $P_n$, since $\partial_s^2$ lowers weight by four instead of two. Any real polynomial dividing both real and imaginary parts has leading weighted part dividing both $P_n$ and its coefficient conjugate. Setting $s=1$ puts the two root sets on perpendicular lines with only a possible simple zero in common. No power of $s$ divides $P_n$. By weighted homogeneity the common factor therefore has weight at most one, hence is constant or proportional to $t-t_0$ for real $t_0$. After division by the real greatest common divisor the remaining real and imaginary parts are relatively prime also over $\mathbb C$, since a common complex divisor would bring its conjugate. They have only finitely many common zeros by polynomial elimination. If one part vanishes identically the other is itself the common divisor. This proves the claim.

## 2. Normalize a possible shrinking component

Suppose (2) occurs along a sequence. Pass to subsequences as needed. Center at a point $(S_h,T_h)$ of the domain tending to a point of $K$. Define
$$
  r_h=\max\{\sqrt{\operatorname{osc}_{\Omega_h} S},
                       \operatorname{osc}_{\Omega_h} T\},\qquad
       S=S_h+r_h^2 s,\qquad T=T_h+r_h t,\qquad a_h=h/r_h.
$$
Here oscillation is the supremum minus the infimum. Call the new domain $B_h$, and let $p_h$ denote $v_h$ in these coordinates, up to multiplication by a nonzero constant. Then $B_h\subset[-1,1]^2$, at least one coordinate span is one, and $p_h$ satisfies (4) with $a=a_h$ and zero boundary data. The function
$$
                  w_h=e^{is/a_h^2} p_h
$$
satisfies $w_{tt}+a_h^2 w_{ss}+a_h^{-2}w=0$. It is nonzero as a solution on $B_h$ for small $h$. Otherwise unique continuation and (1) contradict nonflatness at the limiting center. Integration by parts and the one-dimensional Dirichlet inequality on the vertical slices give
$$
 \frac{\pi^2}{(\operatorname{osc}_{B_h} t)^2}\int_{B_h}|w_h|^2
  \ \le\ \int_{B_h}(|(w_h)_t|^2+a_h^2|(w_h)_s|^2)
  \ =\ a_h^{-2}\int_{B_h}|w_h|^2.
                                                                    \tag{5}
$$
Thus $\operatorname{osc}_{B_h}t\ge\pi a_h$. Take $a_h\to a\ge0$ and $\overline B_h$ converging in Hausdorff distance to a connected compact set $E$ with span one on at least one axis.

We can choose the constants so that $p_h$ converges in $C^2$ near $E$ to a solution $p$ of (4). If $r_h$ has positive limit, take no normalization. The limit is the corresponding translated and scaled $v$, and $a=0$. Its domain contains a fixed neighborhood of $E$ because $K\Subset G$. Otherwise $r_h\to0$. Choose $m$ with $\partial_T^m v\ne0$ at the limiting center and divide by
$$
       M_h=\max_{2j+\ell\le m}
          r_h^{2j+\ell}|\partial_S^j\partial_T^\ell v_h(S_h,T_h)|
               \ \ge\ c r_h^m.
$$
Taylor expansion gives a subsequential nonzero polynomial limit of weight at most $m$ on all compact sets. Indeed the normalized Taylor coefficients are bounded and at least one stays away from zero on a subsequence. Terms of higher weight and the Taylor remainder tend to zero, with two derivatives, by uniform smooth bounds in (1), for instance by expanding through ordinary degree $m+3$. The limit equation follows from (4). In the case $a=0$ the polynomial limit has the required nonflatness everywhere by its equation and analyticity.

## 3. The two possible scale limits

Every point of $\partial E$ is a zero of $p$. Otherwise a small ball about that point is free of zeros of $p_h$ for all sufficiently small $h$. It meets $B_h$ by Hausdorff convergence and must be contained in $B_h$ since the boundary values vanish. This would give an interior point of $E$.

If $a>0$, we necessarily have the polynomial limit. By Section 1, $\partial E$ is contained in a horizontal line and finitely many points. Every point outside that union can be connected to infinity avoiding it, and so is outside the bounded closed set $E$. Thus $E$ itself lies in that union. Connectedness and positive diameter put it in the line, contradicting (5).

Suppose $a=0$. We use the exact integral identity
$$
      \int_{B_h}|p_h|^2
         =-a_h^2\Im\int_{B_h}\overline{p_h}(p_h)_s.                \tag{6}
$$
Indeed the divergence of $(a_h^2\Im(\bar w_h(w_h)_s),\Im(\bar w_h(w_h)_t))$ vanishes. Multiply by $s$ and integrate using zero boundary values. Removal of the exponential gives (6). Thus $\|p_h\|_{L^2(B_h)}\le a_h^2\|(p_h)_s\|_{L^2(B_h)}\to0$. If $p$ were nonzero at any point of $E$, the same ball argument would put a fixed ball in $B_h$ with $|p_h|$ bounded below there. Consequently $p=0$ throughout $E$.

In fact $p_t=0$ throughout $E$. For each point choose interior points $(s_h,t_h)\in B_h$ tending to it and the vertical open intervals of $B_h$ containing these points at $s=s_h$. Their lengths tend to zero. Otherwise a limiting vertical segment in $E$ would contradict transverse nonflatness at an interior point of the segment. Both endpoints have zero $p_h$, so the interval averages of $(p_h)_t$ vanish. By $C^1$ convergence the limiting derivative is zero at the chosen point. Now $E$ is a connected set of positive diameter in the isolated common zeros of $p,p_t$, a contradiction. $\square$

**What worked.** The flux identity rules out a full-dimensional limit when the carrier oscillates rapidly. Transverse derivatives handle collapse onto arcs. At the wavelength scale the flux estimate alone loses its small factor, but the polynomial limit has no closed wall and cannot enclose a region of positive transverse width.

**Limits.** Smooth convergence by itself without the transverse nonflatness condition does not suffice. For instance an exponentially small multiple of a demodulated circular Bessel wave can converge smoothly to zero with a shrinking circle of zeros. The [checks](check_paraxial_walls.py) verify the polynomial, scaling and flux identities.
