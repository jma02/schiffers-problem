# Excluding two-wave agreement even for very small disks at the nearest radii

This note removes the lower bound of order $1/N$ on one disk weight in the [variable-radii obstruction](nearest-disk-at-variable-radii.md). In particular it treats a mesh of spacing $1/N$ with weights $1/N^2$ or $1/N^3$. The disk **radii** in these examples are exponentially smaller still.

## 1. Result

Use the planar homogeneous sound-soft comparisons $K_N\cup A_N,W_N\cup A_N$ of that proof, at $k=1$ by scaling, with any two distinct prescribed plane waves, including opposites. The central walls approach in $C^2$ the two circles of radii $a,b$ of the [order 1 and 20 crossing](two-prescribed-annulus.md). The common disks have centers $x_i=r_i e^{i\theta_i}$, small radii $t_i$ given by $Y_0(t_i)/J_0(t_i)=-4/m_i$, and positive weights $m_i$. We use the bounds (1) from the variable-radii proof, namely
$$
 \begin{gathered}
  r_*=\min_i r_i\to r>L>b^2/a,\qquad
       |Z_1(r)|+|Z_{20}(r)|>0,\qquad r_i\le R,\\
  |x_i-x_p|\ge c/N\quad (i\ne p),\qquad
  \sum_{x_i\in B_s(x)}m_i\le C(s+1/N)\quad(s>0).
 \end{gathered}                                                     \tag{1}
$$
Here $Z_j$ are the normalized real radial solutions with both Dirichlet zeros, and $B_L$ is the fixed input disk there. Write $p_j$ for the actual regular part at the smaller central piece, including radiation from the disks, and $p_j^0$ for the regular part of $Z_j(t)e^{ij\theta}$, with $j=1,20$. Put
$$
       E_N=\max_j\|p_j-p_j^0\|_{C(\overline B_L)},\qquad
       d_i=\log(r_i/r_*).
$$

**Theorem.** Fix
$$
              4/5<q\le1,\qquad 0<h<(5q-4)/6 .
$$
If the full complex patterns agree for both prescribed incidences along a sequence with $E_N\le e^{-c N^q}$ for a fixed $c>0$, then
$$
          N^{-h}\min_i\big(\log(1/m_i)+N d_i\big)
                            \longrightarrow+\infty .              \tag{2}
$$
In particular at $q=1$, for every $0<h<1/6$ even one disk of weight at least $\exp(-C N^h)$ within distance $C N^{h-1}$ of the nearest radius rules out exact agreement for large $N$. Any fixed inverse power of $N$ at the nearest radius is sufficient for this exclusion at **every** $q>4/5$ in the theorem. For weights of order $1/N$ there is a better rate in the preceding proof.

Assume to the contrary that on a subsequence there is an index with $\log(1/m_i)+N d_i\le C N^h$. Constants below may depend on this bound. Define for real $t\ge0$
$$
   B(t)=\max_i m_i e^{-t d_i},\qquad A(t)=B(0)/B(t).
$$
The log of $B$ is convex, being the maximum of affine functions. Thus
$$
  A(s+t)\le A(s)A(t),\qquad B(t)\ge \exp(-C N^h(1+t/N)),\qquad
                  B(0)\le C/N .                                  \tag{3}
$$
The product inequality follows by comparing increments of $\log B$ of length $t$ at $s$ and at zero. It will let us measure individual angular coefficients on quite different scales while controlling the products in the two boundary equations.

## 2. Linear estimates with a different scale at each order

Take $U=c_0 N^q$ with sufficiently small fixed $c_0>0$, and put
$$
 T=\lfloor\tau U\rfloor,\quad K=\lceil N^{1+h}(\log N)^3\rceil,\quad
                      D=N^{1+h-q}
$$
with sufficiently small fixed $\tau>0$. Use the four rows $j=1,-1,20,-20$ with the negative rows denoting complex conjugates, as in [Section 3 of the variable-radii proof](nearest-disk-at-variable-radii.md). Write $H_{j,n}$ for the Hankel function of first kind on positive rows and second kind on negative rows. For the regular coefficients in the basis $J_{|m|}(t)e^{im\theta}$ put
$$
 \begin{aligned}
  f_{j,m}&=(p_j-p_j^0)_m,\qquad
  X_{j,l}=(r_*/b)^l J_{l+j}(b) f_{j,l+j},\\
  M_l&=\sum_i m_i e^{-l d_i-il\theta_i},\\
  g_j(l)&=-\frac{\operatorname{sign}(j)i}4\,
         l(r_*/b)^l J_{l+j}(b)H_{j,l+j}(r_*).
 \end{aligned}
$$
We claim, for $T\le l\le K$,
$$
 \begin{aligned}
         l X_{j,l}&=g_j(l)Z_{|j|}(r_*)M_l+e_{j,l},\\
     \sum_{l=T}^K\frac{|e_{j,l}|}{l B(l)}
               &\le C D^2(\log N)^3/\sqrt T .                     \tag{4}
 \end{aligned}
$$

We explain the changes needed in that proof. The uniform disk input bound, the single-disk monopole formula and estimate (9) there are unchanged. They only use (1), $E_N\le e^{-U}$, the exact-match chart and small $\tau$. In particular, writing $v_{ji}$ for the incident center value divided by $1+i m_i/4$ on positive rows and its conjugate on negative rows, we have
$$
 |v_{ji}|\le C,\qquad
 |e^{-ij\theta_i}v_{ji}-Z_{|j|}(r_*)|\le C\log N\,(1/T+d_i).
$$
The estimate at $r_*-1/N$ of the higher disk orders is $O(e^{-c_1 N})$. Continuing each regular harmonic to the weighted coefficient in $X$ now costs at most $C\exp(C K/N)$ by the Bessel ratios. This is harmless even after division by $B(l)$, because $K/N=O(N^h\log^3 N)$ and $\log(1/B(l))=O(N^{2h}\log^3 N)=o(T)$ by (3). The same reasoning applies for $K$ replaced by any fixed multiple of $K$. The plane-wave tails are smaller still.

By the same outgoing addition formula as in that proof, after dividing by $B(l)$ the monopole terms in $l X_{j,l}$ are
$$
   g_j(l)\sum_i e^{-il\theta_i} a_i(l)
        e^{-j d_i-ij\theta_i} v_{ji}(1+O(d_i/l)),\qquad
                a_i(l)=m_i e^{-l d_i}/B(l).                       \tag{5}
$$
Here $0<a_i(l)\le1$, and the relative error is uniform by the log radial derivative of the Hankel function. Each $a_i$ has total variation at most two on the full interval, since its logarithm is concave.

By (3), disks with $d_i>C_2 D/N$ give $a_i(l)\le e^{-c_2 N^h}$ for $l\ge T$, with $C_2$ sufficiently large. Their number is $O(N^2)$ by separation. In the remaining strip there are at most $C N D$ centers, and at most $C D$ in any angular interval of length $1/N$, by packing. Thus the relative error term $O(d_i/l)$ in the sum (5) costs at most $C D^2/l$ in absolute value. After summation with $1/l$ this fits (4). The remaining error after the leading term of (4), apart from the bounded factor $g_j(l)$, has the form
$$
      \sum_{i\ {\rm in\ strip}} b_i a_i(l)e^{-il\theta_i},
      \qquad b_i=e^{-j d_i-ij\theta_i}v_{ji}-Z_{|j|}(r_*),\qquad
      |b_i|\le C D\log N/N .
$$

On a block $P\le l<2P$ intersected with $[T,K]$, the sum of its squared moduli is at most
$$
                 C D^4(\log N)^3(1+P/N).                          \tag{6}
$$
Indeed open the square. By summation by parts with the bounded variation of $a_i a_p$, each pair costs at most $C\min(P,1/\operatorname{dist}(\theta_i-\theta_p,2\pi\mathbb Z))$ before the factors $b_i,\bar b_p$, using $P$ at zero distance. Summing in $p$ by intervals of size $1/N$ costs at most $C D(P+N\log N)$. Multiply by $C N D$ and by the squared amplitude bound to get (6). Apply Cauchy-Schwarz with $1/l$ and sum over the dyadic blocks. This proves (4).

## 3. Consequence of moving both walls

We record why the high-order calculation still works beyond any fixed multiple of $N$. The two exact matches give the analytic chart of [Section 3 of the discrete ring proof](discrete-ring-obstruction.md). Keep only Taylor products all of whose input orders after subtracting the row index are at least $T$. Apply the weights $(r_*/b)^l$ at $b$ and $(a r_*/b^2)^l$ at $a$, as in that proof. The resulting equations (9) there hold through cutoff $K$ with error $O(e^{-c_3 U})$ in the outgoing equality. We verify the cutoff and the errors below.

* Use Taylor degree $k_0=\lceil C_3 K/U\rceil$ and input cutoff $C_4 K$ in the shifted orders. The Taylor remainder and geometric input tail beat the transport cost $\exp(C K)$ for large fixed $C_3,C_4$, with $k_0 T>K$. The input has a uniform bound on a fixed larger disk by the uniform disk estimates.
* Individual positively weighted regular traces are bounded through $C_4 K$ by the actual monopole sum using bounded total mass, the single-order Bessel ratios and the higher-order estimate above. Orders below $T$ give the exponentially small factor as in that proof. The recursive tree estimate (10) there has cost $(C N)^{C k_0}$, since both $k_0$ and $C_4 K$ are polynomially bounded in $N$. Here $k_0\log N=o(U)$ by $1+h<2q$. Thus summing products involving a discarded order still costs only $O(e^{-c_3 U})$.
* The three columns of (11) there on the two wall displacements and $M_l/l$ have unchanged limits and uniformly bounded left inverses. In particular the coefficient $g_j(l)$ in (4) tends to $-(b/r)^j/(4\pi)$.

Now insert **one more weight** $A(l)$ from (3) in the sum norm $W(t)$ of Section 4 there. Precisely, multiply each coefficient at order $l$ of the two log wall displacements, both transported outgoing traces, $X$ and $M_l/l$ by $K A(l)t^l$, and sum absolute values over rows and $T\le l\le K$, for $0\le t\le1$. The previously obtained Taylor error stays exponentially small since $\log A(l)=o(U)$ uniformly. By (3) convolution still has the product bound in the sum norm with weights $A(l)t^l$. The nonlinear estimate (12) of the discrete ring proof therefore holds without a change. When $W(t)$ is small, eliminating the traces and using the left inverses gives
$$
 W(t)\le C W(t)^2+C K B(0)\sum_{j,l}\frac{|e_{j,l}|}{l B(l)}
                                       +O(e^{-c_4 U}).
$$
By (4) the middle term is at most
$$
 C (K/N) D^2(\log N)^3/\sqrt T
         \le C N^{2+3h-5q/2}(\log N)^6=o(1).
$$
Continuity from $W(0)=0$ absorbs the quadratic term, giving $W(1)$ bounded by twice the forcing. Undoing the norm on $M_l/l$ and using $1/B(0)\le\exp(CN^h)$ yields
$$
       \sum_{l=T}^K |M_l|/B(l)
          \le C K D^2(\log N)^3/\sqrt T+o(1)=o(N).                \tag{7}
$$
Keeping $B(0)$ in the estimate until this division is important when all disk weights are small.

## 4. An interval of orders resolving a disk

For $s\ge N$ choose an index attaining $B(s)$, and denote its depth by $\delta(s)$. By (3) and $m_i\le C/N$, $0\le\delta(s)\le C N^{h-1}$. These choices are nonincreasing, by comparing any two maximizing lines of $\log B$. Partition a portion of $[N,K]$ into disjoint intervals of length $4 N(\log N)^2$. There are at least $c N^h\log N$ intervals. Therefore on one of them the range of maximizing depths has length at most $C/(N\log N)$. Pick an integer $k'$ within one unit of its midpoint and fix one maximizing index $i_*$ at $k'$, with depth $d_*=\delta(k')$ and angle $\theta_*$. Put $H=\lfloor N(\log N)^2\rfloor$. For $|s|\le H$,
$$
  0\le \log B(k'+s)-\log B(k')+s d_*
                           \le C|s|/(N\log N).                    \tag{8}
$$
The lower bound uses the maximizing line at $k'$, and the upper bound uses one at $k'+s$.

Fix a large constant $A_0$ and take $J=\lceil A_0 N\rceil$. Consider
$$
 \mathcal S=\sum_{|p|<J}(1-|p|/J)
       \frac{M_{k'+p}}{B(k')}\,e^{p d_*+i(k'+p)\theta_*}.
$$
For fixed $A_0$, (8) bounds the ratio $B(k'+p)e^{p d_*}/B(k')$ by two eventually. All these orders belong to $[T,K]$ since $\tau$ was taken small. Thus (7) gives $|\mathcal S|=o(N)$.

In the expansion over disks the term of $i_*$ is exactly $J$. For any fixed $\epsilon>0$, indices with $|d_i-d_*|\ge\epsilon/N$ satisfy
$$
      a_i(k')\le
        \exp\big(-H |d_i-d_*|+C H/(N\log N)\big).
$$
Use their line at $k'-H$ or $k'+H$ in (8), according to the sign of the difference. After multiplying by $\exp(J|d_i-d_*|)$ the bound is still at most $\exp(-c_\epsilon\log^2 N)$ for sufficiently large $N$. Thus all these disks together contribute $o(1)$.

For the remaining indices take $\epsilon$ small enough that radial differences within this group are at most $c/(2N)$ with the separation constant of (1). Their angles then have mutual circular distance at least $c'/N$ for a fixed $c'>0$. Each index other than $i_*$ contributes in absolute value at most
$$
   \left|\sum_{|p|<J}(1-|p|/J)\xi_i^p\right|
       \le \frac{C e^{J\epsilon/N}}
                    {J\operatorname{dist}(\theta_i-\theta_*,2\pi\mathbb Z)^2},
 \quad
 \xi_i=e^{-(d_i-d_*)-i(\theta_i-\theta_*)}.
$$
Indeed $a_i(k')\le1$ and the finite sum equals
$(1-\xi_i^J)(1-\xi_i^{-J})/[J(1-\xi_i)(1-\xi_i^{-1})]$.
Summing by angular separation gives at most $C e^{J\epsilon/N}N^2/J$. Choose $A_0$ sufficiently large first and then reduce $\epsilon$ so $J\epsilon/N\le1$. This total is less than $J/2$. Consequently $|\mathcal S|\ge J/2-o(1)$, a contradiction. This proves (2).

**What worked.** An absolute estimate can lose the signal of a disk with a very small weight. Measuring each order against its largest available contribution preserves the nonlinear estimates. On a sufficiently long interval the maximizing depth varies little, so a finite trigonometric sum isolates one disk.

**Where this stops.** Very weak disks can still precede all substantial disks by a larger radial interval than (2) tests. The proof also uses rapid approach to the circular inputs. It does not apply to general obstacles or to arbitrary rates of approach.

[Checks](check_resolved_disk.py) test changes of maximizing depth, the weighted product inequality and the complex trigonometric sum used above.
