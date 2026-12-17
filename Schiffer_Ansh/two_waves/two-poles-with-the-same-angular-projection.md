# Two different poles with the same angular projection

This note extends the [comparison of two angular integrals](different-poles-of-the-two-angular-integrals.md) to the case where the two poles project to the **same** point on different inverse branches. We will use it to handle two incident lines reflected into one another. The ordinary comparison with a second amplitude regular at that point does not apply.

## 1. Statement

Let $a_1,a_2$ be nonzero holomorphic germs in the log variable at zero. Form
$$
 B_i(v,y)=\frac{a_i(y+i\theta)+a_i(y-i\theta)}{\sqrt{2-v}},
                  \qquad 1-\cos\theta=v .
$$
Use the positive determination near zero. Suppose $0<p<2$ and on a neighborhood of $[0,L]$ for some $p<L<2$, for all small $y$, these germs are holomorphic except for a single simple pole each, at $p_i(y)$ with nonzero residue. More precisely, subtracting the simple polar parts leaves jointly holomorphic functions, the residues and pole locations are holomorphic, and
$$
                  p_1(0)=p_2(0)=p,\qquad p_1'(0)\ne p_2'(0).             \tag{1}
$$
For example the two inverse spectral points $h,1/h$ at $p=1-(h+1/h)/2$ have these properties for isolated simple poles, since the two projected locations are $1-(h e^{\mp y}+h^{-1} e^{\pm y})/2$.

**Lemma.** For fixed $0<l<p$ and $\epsilon>0$ there is no common sequence $t\to+\infty$, $y\to0$ on which
$$
      \sqrt{t/\pi}\int_0^l e^{-tv} B_i(v,y)\frac{dv}{\sqrt v}
                                 =O(e^{-\epsilon t})\quad (i=1,2).         \tag{2}
$$
Here $t$ is the large parameter called $2T$ in the [inversion calculation](large-residue-at-zero.md).

## 2. Two nearby roots and their derivatives

Assume (2). For $\phi=\pm\delta$ with $\delta>0$ small write
$$
 F_i^\phi(t,y)=\sqrt{t/\pi}\int_0^{Le^{i\phi}}
                                   e^{-tv}B_i(v,y)\frac{dv}{\sqrt v}
$$
on the straight segment. Use superscripts $+,-$ for these two choices. Fix $L'<L$ and then $\delta$ so that $L'\cos\delta>p$ and the wedge lies in the neighborhood above. All estimates comparing the two rays hold on a small closed sector about positive $t$ with
$$
               L'\Re(t e^{\pm i\delta})>p\Re t+\epsilon_0|t|
$$
for a fixed $\epsilon_0>0$. All powers use compatible determinations. Put $\tau=t^{-1/2}$ and $n_i=\operatorname{ord}_0 a_i$.

By Sections 2–3 of the comparison cited above there is a common formal root $y=z_*\tau+O(\tau^2)$ to all orders, with $z_*$ a simple root of each scaled Hermite polynomial. Pass to the corresponding subsequence. Those sections only use regularity on each individual straight segment. On every closed subsector of $|\arg t+\phi|<\pi/2$ we have simple roots $y_i^\phi$ with this expansion and
$$
 \begin{split}
    |y_1^\phi-y_2^\phi|&\le C e^{-L'\Re(t e^{i\phi})},\\
    \partial_y F_i^\phi(t,y_i^\phi)&=\tau^{n_i-1}(d_i+O(\tau)),\qquad d_i\ne0,\\
    |\partial_y^2F_i^\phi(t,y)|&\le C|\tau|^{n_i-2}
                                \quad (|y/\tau-z_*|<c_0).
 \end{split}                                                            \tag{3}
$$
The derivative statements follow by Cauchy estimates on the fixed scaled disk. Set $y^\pm=y_1^\pm$. Thus $F_2^\pm(t,y^\pm)$ is bounded by the first error in (3) times a polynomial.

Closing the two paths on the wedge gives
$$
      F_i^+(t,y)-F_i^-(t,y)=J_i(t,y)+O\big(|t|^{1/2}e^{-p\Re t-\epsilon_0|t|}\big),
      \qquad J_i(t,y)=\sqrt t\,b_i(y)e^{-t p_i(y)},                       \tag{4}
$$
where $b_i$ includes the oriented residue and $1/\sqrt{p_i(y)}$, and $b_i(0)\ne0$. The outer arc error has the same bound after a $y$ derivative by analyticity. Evaluating at $y^+$ and using (3) along the segment to $y^-$ yields
$$
       y^- - y^+ \sim \frac{J_i(t,y^+)}{\partial_yF_i^+(t,y^+)}
                            \qquad(i=1,2).                               \tag{5}
$$
Indeed the segment has length $o(|\tau|)$ from the common leading expansion. The derivatives there have the same relative leading term on both paths, and the errors in (3)–(4) are exponentially smaller than either $J_i$.

The ratio of the jumps in (5) must have polynomial size with polynomially bounded reciprocal. If $z_*\ne0$, the exponent of that ratio has a nonzero term $(p_1'-p_2')(0)z_*\sqrt t$. A slight change of the test ray in the sector makes its real part grow in absolute value like $\sqrt{|t|}$, a contradiction. Therefore $z_*=0$. Now $y^\pm=O(1/t)$, both jumps have sizes comparable to $\sqrt{|t|}e^{-p\Re t}$, and (5) requires $n_1=n_2=n$.

## 3. Summing the derivative identity on each path

Set
$$
 R^\phi(t,y)=\frac{\partial_y F_2^\phi(t,y)}{\partial_y F_1^\phi(t,y)},\qquad
                  r(t,y)=\frac{J_2(t,y)}{J_1(t,y)} .
$$
We claim that on each straight path separately,
$$
       R^\phi(t,y^\phi)-r(t,y^\phi)
                         =O(e^{-L'\Re(t e^{i\phi})}) .                   \tag{6}
$$
First these two expressions agree to all algebraic orders. Indeed (5) makes the displacement exponentially small. Taylor expansion in (4) at $y^+$, with (3) and the known errors in the two root equations, now gives
$$
       \partial_y F_i^+(t,y^+)(y^- -y^+)
                         =J_i(t,y^+)(1+O(e^{-c|t|}))
$$
on the central sector for some $c>0$. Here the quadratic errors cost a polynomial times the square of the displacement, and replacing the minus derivative by the plus derivative costs a polynomial times $e^{-p\Re t}$ in the derivative by (4). Taking ratios proves agreement to all orders on the plus path. The expansions on the minus path are the same, since the root series and the moment coefficients agree and $y^\pm=O(\tau^2)$.

For clarity we justify the full length in (6). Use the Taylor polynomials $Q_{i,N}(\tau,z)$ in [equation (6) of the comparison](different-poles-of-the-two-angular-integrals.md), that is, the first $N$ Laplace moments for $\tau^{-n}F_i^\phi(t,\tau z)$. On $|\tau|\le d/\sqrt N$ these are uniformly bounded with two $z$ derivatives near $z_*=0$, and $Q_{1,N}$ has a simple root $z_N(\tau)$ with $z_N(0)=0$, $|z_N(\tau)|\le C|\tau|$. The last bound follows from the uniform $O(\tau)$ approximation to the Hermite polynomial there. Thus
$$
    \frac{\partial_z Q_{2,N}}{\partial_z Q_{1,N}}(\tau,z_N(\tau))
           -\frac{b_2(\tau z_N)}{b_1(\tau z_N)}
                  \exp\left(\frac{p_1(\tau z_N)-p_2(\tau z_N)}{\tau^2}\right)
$$
is holomorphic and uniformly bounded there, after decreasing $d$. For each fixed $N$ it vanishes at zero to order at least $2N-n-1$. Indeed the fixed-order errors in the scaled moments and first derivatives are $O_N(|\tau|^{2N-n})$, as is the scaled root error by simplicity. The exponential loses at most one power when varying $z$. Apply the all-orders agreement just proved. On the disk of half the radius the displayed difference is therefore $O(2^{-2N+n+1})$.

Take $N=\lfloor c_1 |t|\rfloor$ for sufficiently small fixed $c_1$. By the contour estimate (9) in Section 3 of the comparison the errors of the scaled moments are bounded by a polynomial times
$$
                      e^{-c_2 |t|}+e^{-L\Re(t e^{i\phi})}
$$
on each closed subsector, with $c_2>0$ independent of the subsector. This holds also for the derivatives by Cauchy's estimate on a smaller scaled disk. Passing to the simple root and taking the displayed difference costs at most polynomial factors, since both scaled roots are $O(\tau)$. This proves the same bound for the left side of (6) with possibly smaller $c_2$. Multiply by $e^{L't e^{i\phi}}$ and apply the sector maximum principle as in (8) of that comparison, using boundary rays sufficiently close to the edges of the half-plane. The growth is at most exponential and the sector opening strictly less than $\pi$. This proves (6).

## 4. The signs disagree

Take $t>0$ large, $D=y^- -y^+$, and suppress $t$ in the arguments. By (5), $D\ne0$, and $t|D|$ is exponentially small of exact rate $p$ up to powers of $t$. At $y^+$ we have
$$
          r'=r\left(t(p_1'-p_2')+b_2'/b_2-b_1'/b_1\right),\qquad
                                 |r'|\asymp t .                          \tag{7}
$$
From (6) on the two paths and Taylor expansion of $r$ it follows that
$$
                 R^-(y^-)-R^+(y^+)=r'(y^+)D+o(t|D|).                    \tag{8}
$$
But the derivative ratio $R^-$ changes by just $O(\sqrt t\,|D|)$ in moving between these two arguments, by (3). At the fixed argument $y^+$, subtract its two determinations using (4). Writing $A=\partial_y F_1^+(t,y^+)$ gives
$$
 \begin{aligned}
 R^-(y^+)-R^+(y^+)
    &=\frac{-J_2'(y^+)+R^+(y^+)J_1'(y^+)}{A}+o(t|D|)\\
    &=-r'(y^+)\frac{J_1(y^+)}{A}+o(t|D|)
     =-r'(y^+)D+o(t|D|).
 \end{aligned}                                                         \tag{9}
$$
Indeed $J_i'=O(t|J_i|)$, the denominator changes relatively by $O(t|D|)$, and $R^+$ can be replaced by $r$ by (6). Equations (7)–(9) contradict one another. This proves the lemma.

**What worked.** The leading jumps determine the formal derivative ratio. Summing that identity on the two paths computes its change with the opposite sign from direct contour subtraction. This only needs a segment a little longer than $p$, even when a second singularity occurs before $2p$. **Limitation.** The proof above assumes simple meromorphic poles at the first projection. A logarithmic singularity there needs its own jump estimates. [Checks](check_same_projection.py) cover the signs and the scale comparison.
