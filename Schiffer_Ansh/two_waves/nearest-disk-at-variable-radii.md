# An obstruction from one nearest disk with the other centers at arbitrary radii

We continue the [discrete ring argument](discrete-ring-obstruction.md). Here the common disks can have different radii **and** their centers can all be at different distances from the origin. In particular there need be no gap between successive rows on the scale of their angular separation. We will only need one disk of sufficient size at the nearest distance. We do not assume bounds on the field beyond the common disks.

## 1. Statement

Use the same two distinct prescribed plane waves (possibly opposite), central pieces $K_N,W_N$, circular crossing, targets $p_j^0,w_j^0$, input error $E_N$ and fixed input disk $B_L$ as in Section 1 of the discrete ring argument. Thus $k=1$ by scaling, the central walls converge in $C^2$ to the reference circles of radii $a,b$ and $L>b^2/a$. The error $E_N$ is the maximum over the two incidences of $\|p_j-p_j^0\|_{C(\overline B_L)}$, with $p_j$ the regular part of the smaller configuration's actual field near the center, including the radiation from the disks. We compare $K_N\cup A_N$ and $W_N\cup A_N$ in the homogeneous planar sound-soft problem. Let the common disks of $A_N$ have centers $x_i=r_i e^{i\theta_i}$ and radii $t_i$ on the small branch of $Y_0(t_i)/J_0(t_i)=-4/m_i$ with $m_i>0$. Here $N$ is a scale parameter. The number of disks need not equal $N$.

Suppose, with fixed positive constants,
$$
 \begin{gathered}
   r_*=\min_i r_i\longrightarrow r>L,\quad r_i\le R,\qquad
                   |Z_1(r)|+|Z_{20}(r)|>0,\\
   |x_i-x_h|\ge c/N\quad(i\ne h),\qquad
   \sum_{x_i\in B_s(x)}m_i\le C(s+1/N)\quad (s>0,\ x\in\mathbb R^2).
                                                                    \tag{1}
 \end{gathered}
$$
Suppose there is at least one $i_0$ with
$$
          m_{i_0}\ge c/N,\qquad r_{i_0}-r_*\le C/N .              \tag{2}
$$
In particular the total mass may tend to zero. Disks on any fixed number of circles, separated at scale $1/N$ and with masses at most $C/N$, satisfy the upper bounds even if all the circles coalesce. The conditions also allow centers spread over a planar region.

**Theorem.** If both full complex patterns agree along such a sequence, then eventually
$$
                  E_N\ge\exp\big(-C_*(N\log N)^{2/3}\big)           \tag{3}
$$
for a finite constant $C_*$. In particular exponentially accurate circular preparation is incompatible with exact two-wave agreement. The one-circle result gives a stronger rate under its more restrictive hypotheses.

Suppose instead, on a subsequence,
$$
          E_N\le e^{-U},\quad U/(N\log N)^{2/3}\to\infty,
                     \quad U\le N^{5/6}.                           \tag{4}
$$
As before, failure of (3) allows this choice by truncating $-\log E_N$. We prove a contradiction.

## 2. Controlling the fields incident on all the disks

For either wave write $p+w$ for the total between the center and the disks, where $p$ is regular and $w$ is outgoing from $K_N$. The input to the disks as a group is the plane wave plus $w$. It is bounded in a fixed neighborhood of all the centers by the input bound (4) and continuity of the isolated central scattering maps. For one disk let $u_i$ be its incident value at $x_i$ excluding its own contribution. Write $v_i=u_i/(1+i m_i/4)$. We claim that the incident fields on all input disks of radius $\epsilon_0/N$ are uniformly bounded, where $0<\epsilon_0<1/2$ is sufficiently small. They exist by separating the outgoing contributions by Green representation.

Denote the maximum of the input sup norms by $H$. The single-disk series used in [Section 4 of the four-row proof](four-rows-in-one-ball.md) gives the outgoing contribution from the disks in the form
$$
        -\sum_i \Phi(\cdot-x_i)m_i v_i+ O(H e^{-cN}),
                     \qquad \Phi=i H_0^{(1)}/4                     \tag{5}
$$
outside distance $2\epsilon_0/N$ from the centers, on bounded sets. This also holds on each input disk when its own term is removed. Indeed (1) gives at most $O(N^2)$ disks by packing, $m_i\le C/N$ and $t_i\le e^{-cN}$. The higher orders cost at most $C N^2 t_i^2 H$ per disk. The absolute sums of the monopole kernels with weights $m_i$ are bounded there by (1), by summing dyadically.

If $H\to\infty$, divide by $H$ and take weak limits $\mu,\nu$ of the measures with weights $m_i,m_i v_i/H$ respectively. They have common compact support, $|\nu|\le\mu$ and $\mu(B_s(x))\le Cs$. The normalized incident fields at all nodes and throughout their input disks are uniformly within $o(1)$ of
$$
                            V=-\Phi*\nu .
$$
Indeed the omitted self term has mass $O(1/N)$, and the other terms within distance $h$ cost at most $C h(1+|\log h|)$ for $h\ge 1/N$ by (1) and separation. For the rest use continuous truncation and weak convergence uniformly over the compact set of observation points. The limiting potential is continuous by the same estimate. The given external input divided by $H$ tends uniformly to zero. Consequently $\nu=V\mu$ and $\sup_{L\le |x|\le R}|V(x)|\ge1$, where the supremum can be taken on the closed annulus containing all centers. But (4) and (5) imply $V=0$ on $B_L$, since the contribution from the disks there is just the bounded regular input minus the plane wave. We show directly that this is impossible for
$$
                           (\Delta+1)V=V\mu .                       \tag{6}
$$

**Continuation for (6).** We include a proof for these possibly singular measures. In coordinates $t=\log|x|,\theta=\arg x$ on a fixed annulus containing the support and meeting the zero disk, (6) reads
$$
                (\partial_t^2+\partial_\theta^2)V=V\sigma ,
$$
where $\sigma$ is the image of $\mu$ minus $e^{2t}\,dt\,d\theta$. Its total variation on cylinder balls of radius $s\le1$ is at most $Cs$. Cut $V$ off smoothly in $t$ to a compactly supported $v$, leaving it unchanged on the support annulus. The inner cutoff lies where $V=0$. The outer cutoff is beyond all centers, so
$$
                  (\partial_t^2+\partial_\theta^2)v=v\sigma+f
$$
with smooth $f$ supported in $t\ge t_1>\log R$. Extend $\sigma$ by zero outside the coordinate interval.

For positive half-integers $\alpha$ tending to infinity put $q=e^{-\alpha t}v$. The inverse of $(\partial_t+\alpha)^2+\partial_\theta^2$ on the cylinder has convolution kernel $G_\alpha$ with angular series $(2\pi)^{-1}\sum_n g_{|n|}(s)e^{in\theta}$, where
$$
 \begin{aligned}
   g_n(s)&=(E_{\alpha-n}(s)-E_{\alpha+n}(s))/(2n),\qquad n\ge1,\\
   g_0(s)&=\mathbf1_{s>0}s e^{-\alpha s},\\
   E_d(s)&=\begin{cases}
            \mathbf1_{s>0} e^{-ds},&d>0,\\
            -\mathbf1_{s<0} e^{-ds},&d<0 .
          \end{cases}
 \end{aligned}                                                     \tag{7}
$$
Use the continuous value of $g_n$ at $s=0$. These formulas follow by factoring the one-dimensional operator. There is no nonzero tempered homogeneous solution since neither factor has a real Fourier zero.

On compact strips, writing $\rho=|s|+\operatorname{dist}(\theta,2\pi\mathbb Z)$,
$$
     |G_\alpha(s,\theta)|\le C(1+|\log\rho|),\qquad
     G_\alpha\longrightarrow0\quad\text{uniformly for }\rho\ge h>0 .
                                                                    \tag{8}
$$
Indeed for $n<\alpha$ the nonzero terms at $s>0$ are $e^{-\alpha s}\sinh(ns)/n$, increasing in $n$ and at most $C/\alpha$. Their sum is bounded. It tends uniformly to zero when the angle is away from zero by summation by parts, or for $s\ge h$ by splitting at $\alpha/2$ and summing the geometric decay in $\alpha-n$ on the upper half. For $n>\alpha$ the magnitudes decrease in $n$ and are bounded by $e^{-(n-\alpha)|s|}/(2n)$. For $|s|\ge h$ their sum is $O_h(1/\alpha)$, and away from zero angle use summation by parts. Near the origin sum the absolute bounds up to $1/\rho$, then use summation by parts if angular distance is at least $\rho/2$. Otherwise sum the geometric bound starting at $\max(\lfloor1/\rho\rfloor+1,\lceil\alpha\rceil)$, which costs a constant. This proves (8), also for partial sums as regards the upper bound.

Thus convolution against $G_\alpha$ with measure $\sigma$ has sup norm operator bound $o(1)$ on the compact strip, by cutting out a small ball using its linear mass bound and then using (8). Fourier inversion gives
$$
                 q=G_\alpha*(q\sigma+e^{-\alpha t} f).
$$
For precision the partial angular sums give the corresponding projections by (7) as distributions. Their convolutions converge using the logarithmic majorant, uniformly after excising a small ball and then letting its radius decrease. Hence the formula holds for the continuous representatives. The same bound with area measure gives $\|q\|_\infty\le o(1)\|q\|_\infty+C e^{-\alpha t_1}$ on the strip. Letting $\alpha\to\infty$ gives $V=0$ through the entire support. This contradicts the normalized values above and proves the asserted uniform bound in (5).

## 3. The angular equations at variable distances

Put $T=\lfloor\tau U\rfloor$ for a sufficiently small fixed $\tau>0$, $z=r_*/b$ and $d_i=\log(r_i/r_*)\ge0$. The quantities $d_i$ here are depths, unrelated to incidence labels. For the four signed orders $j=1,-1,20,-20$ use the input coefficients $f_{j,m}$, the incident values $v_{ji}$ and the convention for negative labels of the discrete ring proof. Define
$$
      X_{j,l}=z^l J_{l+j}(b)f_{j,l+j},\qquad
      M_l=\sum_i m_i e^{-l d_i-il\theta_i}\qquad(l\ge0).
$$
As before $l$ is the angular order minus $j$, and we use $X$ only for $l\ge T$.

We first bound the variation of the incident values. At radius $r_*-1/N$ the contribution to $p_j-p_j^0$ of orders $|m-j|<T$ is exponentially small in $U$ by continuation of individual harmonics from $B_L$ and (4). The remaining terms are $O(\log N/T)$ in sup norm. To check the latter assertion, in (5) the kernel coefficients at $s=r_*-1/N$ from a source at radius $r_i$ are
$$
                  (s/r_i)^n(1+O(1/n))/(4\pi n)
$$
at large absolute orders $n$, apart from the angular phase. The error sums to $O(1/T)$. By summation by parts of the geometric series with the factor $1/n$, the leading tail at angle $\theta$ is bounded by
$$
              \frac{C}{T |1-(s/r_i)e^{i(\theta-\theta_i)}|}.
$$
Distances to the nodes are at least $1/N$, so (1) gives the claimed bound by dyadic summation. The higher disk terms have sup norm $O(e^{-cN})$ there, and subtracting $O(T)$ low coefficients preserves exponential smallness. Plane wave tails are smaller than any fixed geometric sequence by the Bessel series.

Use the estimate at angle $\theta_i$ and pass from this inner circle to the incident value at $x_i$. The two evaluation points are at distance at most $C(d_i+1/N)$. Removing the self contribution on the inner circle costs at most $C\log N/N$. For the other monopoles within twice the distance of either point, the sum of absolute logarithms with weights is $O((d_i+1/N)\log N)$ by (1) and separation. For more distant terms the same bound follows from the kernel derivative estimate $C(1+1/|x|)$ by dyadic summation. The smooth incoming and central fields have bounded derivatives here, with $w_j-w_j^0=O(e^{-U})$ by the exact-match chart. The higher orders remain exponentially small at other nodes. Thus
$$
        |e^{-ij\theta_i}v_{ji}-Z_{|j|}(r_*)|
                       \le C\log N\,(1/T+d_i).                    \tag{9}
$$

Fix any $B>1$. The replacement for (6) of the discrete ring proof is
$$
 \begin{aligned}
      l X_{j,l}&=g_j(l) Z_{|j|}(r_*) M_l + e_{j,l},
                                       \qquad T\le l\le BN ,\\
      g_j(l)&=-\frac{\operatorname{sign}(j)i}{4}\,
                          l z^l J_{l+j}(b)H_{j,l+j}(r_*),\\
      \left(\sum_{l=T}^{\lfloor BN\rfloor}|e_{j,l}|^2\right)^{1/2}
                          &\le C_B\log N/T .                      \tag{10}
 \end{aligned}
$$
In particular $g_j(l)$ approaches $-z^{-j}/(4\pi)$ uniformly in this range. To prove (10), the same estimates as for a fixed circle apply to the entire plane wave and the higher disk terms at $r_*-1/N$. For the monopoles use
$$
     \frac{H_{j,l+j}(r_i)}{H_{j,l+j}(r_*)}
                =e^{-(l+j)d_i}\big(1+O(d_i/l)\big).
$$
Indeed the log radial derivative of $H_{j,n}$ is $-n+O(1/n)$ uniformly on the fixed compact interval, by the recurrence and large-order series. The $O(d_i/l)$ term costs $O(1/l^2)$ after summing with $m_i e^{-l d_i}$ since the total mass is bounded. After removing $e^{-l d_i}$ the remaining error amplitudes are independent of $l$ and bounded by $C\log N(1/T+d_i)$ by (9) and boundedness of $d_i$.

We give the square-sum estimate for these amplitudes without adding a separate error for every frequency interval. Put $\zeta_i=\exp(-d_i-1/N-i\theta_i)$. For any analytic polynomial $P$ we have
$$
                \sum_i m_i |P(\zeta_i)|^2
                   \le C\int_0^{2\pi}|P(e^{it})|^2\,\frac{dt}{2\pi}.
                                                                    \tag{11}
$$
Here is a proof. Write $s_i=1-|\zeta_i|$, comparable to $d_i+1/N$ with fixed constants. For an arc $I$ the mass of points with $-\theta_i\in I$ and $s_i\le |I|$ is at most $C|I|$. If there are such points, $|I|\ge c/N$ and their physical centers lie in a ball of radius $C|I|$, so use (1). For $f(t)=|P(e^{it})|$ let $\mathcal M f$ be the supremum of its averages over arcs containing the point. By the Poisson formula, $|P(\zeta_i)|\le C\mathcal M f(t)$ at every $t$ within angular distance $s_i$ of $-\theta_i$. Indeed split the Poisson kernel bound $C s_i/(s_i^2+\theta^2)$ into dyadic arcs about that angle. Thus the mass of indices with $|P(\zeta_i)|>u$ is bounded by $C|\{\mathcal M f>u/C\}|$ by applying the arc estimate on the connected components. Integrating the distribution functions gives (11) by the elementary $L^2$ maximal inequality. To recall its proof, the weak bound $|\{\mathcal M g>h\}|\le C\|g\|_1/h$ follows by selecting disjoint arcs in decreasing length in a finite cover of a compact subset, then tripling them. Apply it to $g=f\mathbf1_{f>h/2}$ at level $h/2$ and integrate with weight $2h$.

By duality in (11), for the amplitudes $b_i$ bounded by $C\log N(1/T+d_i)$,
$$
 \left(\sum_{T\le l\le BN}\left|\sum_i m_i b_i e^{-l d_i-il\theta_i}\right|^2
       \right)^{1/2}
 \le C e^B\left(\sum_i m_i |b_i|^2 e^{-2T d_i}\right)^{1/2}
 \le C_B\log N/T .
$$
Use the power $l-T$ at $\zeta_i$, absorbing $e^{-iT\theta_i}$ into $b_i$ and paying at most $e^B$ for the artificial inward shift. This proves (10).

The entire moving-wall calculation of [Section 3 of the discrete ring proof](discrete-ring-obstruction.md) applies, with $r_*$ in place of the fixed nearest radius. Indeed the selected range $T\le l\le BN$ has (10) and the required individual weighted input bounds by the same estimates for any enlarged fixed $B$. There is a uniform bound on a fixed disk larger than $B_L$ by (5). The strict radius margins and $U^2/(N\log N)\to\infty$ give the same estimates for the omitted Taylor terms. The three columns in (11) of that proof remain independent uniformly by the nonvanishing at the limiting $r$ and $r>b^2/a$.

For clarity, in the resulting equations the two log wall displacements, after weighting by $z^l$ at $b$ and $(a z/b)^l$ at $a$, give the first two columns. The new moment $M_l/l$ gives the third. After weighting the equations further by $t^l$ with $0\le t\le1$, use the norm $W(t)$ of Section 4 there with cutoff $K=\lfloor BN\rfloor$. The only change to its estimate (13) is that (10) bounds the forcing by
$$
              C_B N\sum_{j,l}|e_{j,l}|/l
                     \le C_B N\log N/T^{3/2}=o(1)
$$
by (4). The Taylor error is exponentially small in $U$. Thus $W(t)\le C_B W(t)^2+o(1)$ while $W(t)$ is small. Continuity from $W(0)=0$ gives $W(1)=o(1)$. In particular
$$
                  \sum_{T\le l\le BN}|M_l|=o(1)
                      \qquad\text{for every fixed } B>1.         \tag{12}
$$

## 4. Detecting one disk at the nearest distance

Consider the real function
$$
     P_N(\theta)=\sum_i m_i
       \frac{\sinh(d_i+1/N)}{\cosh(d_i+1/N)-\cos(\theta-\theta_i)} .
$$
These are circular Poisson kernels. Its Fourier coefficients at $l\ge0$ are $e^{-l/N}M_l$. The other coefficients are determined by reality. From (1) we have
$$
               \|P_N\|_\infty\le C\log N,\qquad
               \|P_N'\|_\infty\le CN.                            \tag{13}
$$
Indeed a term without its mass is bounded by $C/(1/N+|x_i-r_* e^{i\theta}|)$ and its derivative by $C/(1/N+|x_i-r_* e^{i\theta}|)^2$. Sum on dyadic distance intervals.

We claim for every fixed $x\in\mathbb R$,
$$
         \sup_\theta |P_N(\theta+x/N)-P_N(\theta)|\longrightarrow0 .
                                                                    \tag{14}
$$
Convolve with the square of the Fejér kernel of order $\lfloor BN/2\rfloor$, normalized to integral one with normalized arclength. This nonnegative kernel has degree at most $BN$, Fourier coefficients bounded by one and first absolute angular moment at most $C/(BN)$. Indeed the unsquared kernel of order $J$ is bounded by $C J/(1+J^2\theta^2)$ on $[-\pi,\pi]$, and the integral of its square is comparable to $J$ by Parseval. Thus the sup norm error is at most $C/B$ by (13). By (12) the part at $|l|\ge T$ tends uniformly to zero for fixed $B$. The remaining polynomial has sup norm $O(\log N)$, hence derivative bounded by $C T\log N$. For this last estimate multiply by $e^{iT\theta}$ to get an ordinary polynomial of degree at most $2T$, use the maximum principle inside and the reversed polynomial outside, then Cauchy's estimate on circles of radius $1/T$ about unit points. Since $T\log N/N\to0$, first take $N\to\infty$ and then $B\to\infty$. This proves (14).

We show that (14) contradicts (2). Center the angles at $\theta_{i_0}$ and put
$$
   u_i=N(\theta_i-\theta_{i_0})\ \bmod 2\pi N\ \text{in }[-\pi N,\pi N),
           \qquad h_i=1+N d_i,\qquad w_i=N m_i .
$$
The points $(u_i,h_i)$ have a fixed positive mutual separation, $h_i\ge1$, and the sum of $w_i$ in each ball of radius $H\ge1$ is at most $C H$ by (1). The distinguished point has $u_{i_0}=0$, bounded height and weight at least $c$. Pass to a locally convergent subsequence of the weighted point sets, by packing on bounded rectangles and diagonal extraction. Ignore zero limit weights. Denote the limit by $(u,h,w)$ ranging over a locally finite set with the same bounds, still containing the distinguished point.

Subtract $P_N(\theta_{i_0})$ from $P_N(\theta_{i_0}+x/N)$ and pass to the limit. Each bounded set of scaled points contributes the corresponding differences of line Poisson kernels by the series for $\sinh,\cosh,\cos$. Points of scaled distance at least $H>2|x|+2$ from the origin contribute at most $C|x|/H$ by the derivative estimate in (13) summed from distance comparable to $H/N$ onward. Therefore (14) gives for every real $x$
$$
       \sum_{(u,h,w)}2 w h
         \left(\frac{1}{(x-u)^2+h^2}-\frac{1}{u^2+h^2}\right)=0 .   \tag{15}
$$
For complex $x$ the series converges locally uniformly away from the locally finite poles $u\pm i h$. Indeed each distant term is bounded on compact sets by $C w/(u^2+h^2)$, summable by linear mass growth. The complement of these poles is connected. The identity theorem would make the function zero there, whereas the upper pole of the distinguished point has residue $w/i\ne0$. This proves the contradiction and (3).

**What worked.** Angular moments of disks at different distances acquire different exponential factors. Moving their source points inside the unit circle accounts for these factors exactly. The moment estimates would make a smoothed density constant under magnification at scale $1/N$. A single separated disk of weight at least $c/N$ at that scale forces a pole in the limit.

**Where this stops.** The argument still requires rapid preparation near this particular crossing. It also needs a disk of appreciable weight near the innermost radius, the upper bound on local mass, and separation. It does not establish unrestricted two-wave uniqueness.

[Checks](check_variable_radii.py) test the depth factors, the scaled Poisson kernels and the cylindrical inverse used for the field bound.
