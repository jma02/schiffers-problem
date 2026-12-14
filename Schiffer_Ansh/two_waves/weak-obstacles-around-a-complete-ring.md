# Two calibrated plane waves with extra obstacles around a complete ring

The first-order argument for added obstacles on [incomplete rings](weak-arrays-on-incomplete-rings.md) fails for a complete ring. Indeed a uniform source measure times either reference total field produces just the original angular order. Its effect on the regular input at the center is a scalar multiple of that input. Such a change leaves both circular zero walls in place. We instead use four equations at one high angular order. There is one unknown Fourier coefficient of the ring in addition to the two unknown wall coefficients.

## 1. Result

Work at $k=1$ with two distinct prescribed incident plane waves, including opposite directions. Use the [calibrated array setting](adding-weak-obstacles-to-two-calibrated-waves.md), Sections 1–2. In brief the two planar sound-soft obstacles have the form
$$
         A_R\cup C_R\cup K,\qquad A_R\cup C_R\cup W .
$$
The central walls are arbitrary real $C^2$ radial graphs tending in $C^2$ to circles of radii $a<b$ in the order-$1,20$ crossing. The distant disks $A_R$ are the calibrated arrays with $M\asymp\sqrt R$ in that result. The new common components $C_R$ may now approach the **whole circle** of any fixed radius $r>L>b^2/a$, with $L$ sufficiently large as before. Write
$$
 t=\min\{\|h\|_{H^1(\mathbb R^2)}^2:h=1\text{ a.e. on }C_R\},\qquad
 \delta=\sup_{y\in C_R}\big||y|-r\big|.
$$
Assume $t,\delta\to0$, with both zero for the empty collection. No restrictions on angular positions, number or minimum separation are made beyond the admissibility and separation of components of each configuration.

**Theorem.** There are constants $C_*,C>0$ such that for all sufficiently large $M$, if
$$
                   t^2+t\delta\le e^{-M\log M-C_*M},                \tag{1}
$$
then the two full pattern differences satisfy
$$
              F_1=0\quad\Longrightarrow\quad
                    \|F_{20}\|_{L^2(\mathbb S^1)}
                                \ge e^{-2M\log M-CM}.             \tag{2}
$$
As before the subscript $20$ denotes the second plane wave. In particular (1) holds if $t,\delta\le e^{-(1/2+\epsilon)M\log M}$ for any fixed $\epsilon>0$. The condition uses the square of the capacity. It includes capacities much larger than the size of the first omitted angular mode on a fixed circle.

For the more general arrays in (3)–(5) of the [calibration conditions](adding-weak-obstacles-to-two-calibrated-waves.md), put $N=M+1$, $l=N+20$, and require
$$
   |E_{20,-N}|\ge c_0>0,\qquad
   |E_{1,l+1}|+|E_{1,1-l}|+|E_{20,l+20}|=O(1).                  \tag{3}
$$
These bounds hold for the specified calibrated arrays by [the first omitted order estimate (13)](sharp-error-after-calibrating-two-waves.md). All four absolute orders lie strictly above $M$ and at most $2M$ for large $M$. No radial nonvanishing assumption on the reference fields is needed.

## 2. A quadratic remainder for a small collection

We give a uniform estimate that will also be useful for rings with larger capacity. Use real orthogonal projection $P$ in $H^1(\mathbb R^2)$ onto the orthogonal complement of the functions zero almost everywhere on $C_R$. Extend complex linearly and use the bilinear pairing $(f,g)_1=\int (\nabla f\cdot\nabla g+fg)$. Let $h=P\xi$ for a smooth compactly supported cutoff equal to one on a fixed neighborhood of the ring. Then
$$
          \mu=(-\Delta+1)h\ge0,\qquad
          \operatorname{supp}\mu\subset\overline{C_R},\qquad
          \mu(\mathbb R^2)=t,\qquad \|h\|_2\le Ct .              \tag{4}
$$
Here $\|\cdot\|_2$ for a function on the plane denotes the spatial $L^2$ norm. Indeed $h$ minimizes the squared norm also under the constraint of being at least one on $C_R$, by truncation at one. Testing positive variations gives a positive distribution, hence a measure, and the orthogonality gives the support assertion. Its mass is $(h,\xi)_1=(h,h)_1$. The Fourier transform of $h$ is bounded by a constant times $t/(1+|\zeta|^2)$, giving the last inequality in dimension two.

For smooth functions $f,g$ use fixed cutoffs on a slightly larger neighborhood, and let $\|f\|_{C^m}$ refer to the corresponding bounds there. The estimate
$$
 \|P f-fh\|_{H^1}\le Ct\|f\|_{C^2}
$$
follows by testing $fh$ against any function $v$ vanishing on $C_R$. In fact $(h,fv)_1=0$, and the difference $(fh,v)_1-(h,fv)_1$ equals $\int h(2\nabla f\cdot\nabla v+v\Delta f)$. Also $P(fh)=Pf$. Orthogonality and the identity
$$
             (fh,gh)_1=(h,fgh)_1+\int h^2\nabla f\cdot\nabla g
$$
give
$$
         (Pf,Pg)_1=\int fg\,d\mu+
                         O(t^2\|f\|_{C^2}\|g\|_{C^2}).           \tag{5}
$$
Here $(h,fgh)_1=(h,fg)_1$ because $h=1$ almost everywhere on $C_R$.

For the outgoing correction $Qf$ due to $C_R$ alone, write $R^+$ for convolution with $(i/4)H_0^{(1)}$ and $R^0=(-\Delta+1)^{-1}$. Then $Qf=R^+\rho_f$, where for local Helmholtz inputs
$$
       \langle\rho_f,g\rangle=-\int fg\,d\mu+
                        O(t^2\|f\|_{C^2}\|g\|_{C^2}).            \tag{6}
$$
To verify the remainder, use the [projection equation in Section 4](weak-arrays-on-incomplete-rings.md) without a central obstacle. On the range of $P$ solve
$$
        u+P T_0u=-Pf,\qquad \rho_f=(-\Delta+1)u,\quad
        T_0v=\xi_1(R^+-R^0)\big(\xi_2(-\Delta+1)v\big)
$$
with smooth cutoffs one near the supports. The equation imposes $f+R^+\rho_f=0$ on $C_R$. The operator $T_0$ maps $H^1$ boundedly to $H^3$ by the local resolvent estimate there, hence to $C^1$. Multiplying by $h$ gives $\|P T_0\|_{H^1\to H^1}\le C\sqrt t$.

For the better estimate on $Pf$, decompose $(-\Delta+1)Pf$ into $f\mu$ plus a term of $H^{-1}$ norm $O(t\|f\|_{C^2})$. Indeed the projection error above has that bound after application of $-\Delta+1$, and the product rule on $fh$ leaves $-2\nabla f\cdot\nabla h-h\Delta f$, with that same bound by (4) and integration by parts. The difference of the two fundamental solutions is $C^1$ on bounded sets, since their logarithmic singularities cancel leaving a smooth term plus $O(|x|^2\log|x|)$ with gradient $O(|x|(1+|\log|x||))$ by the order-zero series. Thus $\|T_0 Pf\|_{C^1}\le Ct\|f\|_{C^2}$ by (4) and the same local resolvent estimate on the remaining source. Consequently $\|P T_0 Pf\|_{H^1}=O(t^{3/2}\|f\|_{C^2})$. The inverse series gives this bound for $u+Pf$. Pairing with $Pg$, whose norm is $O(\sqrt t\|g\|_{C^1})$, proves (6) by (5).

## 3. One coefficient for all four source terms

Write $P_e=e^{ie\cdot x}$, $V_j=P_{e_j}+S_{A_R}P_{e_j}$ and $Tw=S_{A_R}w$, where $e_1,e_{20}$ are the prescribed directions. The circular inputs $p_j^0$ and corrections $w_j^0$ sum to $U_j^*=Z_j(|x|)e^{ij\theta}$ and $E_j=V_j+Tw_j^0-p_j^0$. We use the same $X,Y_0,Y_+$ as in [the proof for incomplete supports](adding-weak-obstacles-to-two-calibrated-waves.md). These are the uniform input norm on $\overline B_L$ and the outgoing Cauchy norms on circles of radii $r_0\in(b,L)$ and $r_+>r$ outside the added obstacles, respectively. Let $p_j$ denote the actual regular input at the center with $K$ present. For $D=K,W$ denote the outgoing central and added contributions by $w_D,q_D$, suppressing $j$. Recall
$$
 p_j=p_j^0+E_j+T(w_K-w_j^0+q_K)+q_K,\qquad
 q_K=Q\big(V_j+T(w_K+q_K)+w_K\big).
$$

Suppose $F_1=0$ and $f=\|F_{20}\|_2\le e^{-2M\log M-C'M}$ with $C'$ large. Below write $G=e^{-M\log M+C_2M}$ with $C_2$ large enough for fixed-disk estimates. We have
$$
 \|p_j-p_j^0\|_X+\|w_K-w_j^0\|_{Y_0}+\|w_W-w_j^0\|_{Y_0}
       +\|h_a\|_{C^2}+\|h_b\|_{C^2}=O(t+G),                      \tag{7}
$$
where the graphs are $a+h_a,b+h_b$. Indeed (12) of the preceding proof uses no assumption on the limiting support up to and including that equation. It controls the first-wave scalar and both inputs, hence the walls by the analytic parametrization. The last estimate of (11) there controls $w_K-w_W$. The input of $Q$ differs from $U_j^*$ by $O(t+G)$ in $C^2$ near the ring. For this assertion use (6) there for the distant return and the enlargement estimate for $E_j$ in the same section. That argument gives $O(G)$ on fixed larger disks, after increasing $C_2$, since the tail costs $(C/M)^M$ and the first $M$ modes cost at most a fixed exponential in $M$.

Put
$$
        \sigma_l=\int e^{-il\arg y}\,d\mu(y),\qquad
        \Gamma=t^2+t\delta+tG+G^2 .
$$
Equation (6), with the free kernel as test on the fixed central disk, gives
$$
 q_K(x)=-\frac i4 Z_j(r)\int H_0^{(1)}(|x-r e^{i\arg y}|)
                          e^{ij\arg y}\,d\mu(y)+O(\Gamma)
                         \quad\text{in }X.                        \tag{8}
$$
Here complex numbers identify points of the plane. Replacing $y$ by the corresponding point of radius $r$ costs $O(t\delta)$ by separation. By the addition formula for the Hankel function, the regular coefficient of the displayed integral at order $j+l$ is $H_{|j+l|}^{(1)}(r)\sigma_l$ before the outside scalar factor.

Use the four labels $m=1,-1,20,-20$. Positive rows use the field of order $j=m$ and negative rows use the conjugate of the field of order $j=-m$. Take the output order $s=l+m>0$ in each row. Write $H_s^m=H_s^{(1)}$ for positive labels and $H_s^m=H_s^{(2)}$ for negative labels, and
$$
   D_s^m=H_s^m(b)/H_s^m(a),\qquad
   P_s^m=J_s(b)-D_s^m J_s(a),\qquad
   e_m=\begin{cases}E_{m,s},&m>0,\\
           \overline{E_{-m,-s}},&m<0.\end{cases}
$$
Because $\mu$ is real, all four rows have the **same** $\sigma_l$, even in the conjugate rows. Put $\lambda=a/b$ and $q_{j,d}=Z_j'(d)$ for $d=a,b$. We claim that, with $X_l=(h_b)_l$, $Y_l=\lambda^l(h_a)_l$, $S_l=-(b/r)^l\sigma_l/(4\pi l)$, the equations are
$$
 \begin{aligned}
  q_{|m|,b}X_l-\lambda^{-l} D_s^m q_{|m|,a}Y_l+B_m(l)S_l
     &=-P_s^m e_m+\mathcal E_m ,\\
  B_m(l)&=i\,\operatorname{sgn}(m)\,\pi l(r/b)^l
               P_s^m H_s^m(r)Z_{|m|}(r),\\
  |\mathcal E_m|&\le e^{C_3 M}\big(\Gamma+f+e^{-4M\log M+C_3M}\big)
             +e^{M\log M+C_3 M}f .
 \end{aligned}                                                     \tag{9}
$$
A fixed increase of $C_3$ is understood.

To justify the error, differentiate the two disk boundary conditions at the **fixed** radii $a,b$, as in [the three-order calculation (10)](sharp-error-after-calibrating-two-waves.md). The constant outgoing differences vanish at the reference pair. The linear expression in the graph and regular input equals the order-$s$ coefficient of $v_j=(S_K-S_W)p_j$ multiplied by $H_s^m(b)$, up to a Taylor remainder of $O((t+G)^2)$ on $r_0$ transported to $b$ at cost $e^{O(M)}$. Conjugate at negative labels. The $O(\Gamma)$ input error of (8) costs at most a fixed exponential in this trace equation. Indeed one first bounds the linearized outgoing solution on $r_0$ by the input norm.

The return $T(w_K-w_j^0+q_K)$ is $O(t+G)$ on $\overline B_{R/2}$ by (7) and the distant disk estimates. Its individual regular coefficients at $s=M+O(1)$ are $O(\sqrt M(t+G))$. To check this take the radial Fourier coefficient and its derivative at radius $3M$, use interior estimates and divide by the Wronskian with $Y_s$. There $|Y_s|+|Y_s'|\le C/\sqrt M$ by the increasing radial energy for $\sqrt x\,Y_s(x)$, as in [the quadratic estimate, Section 2](quadratic-obstruction-to-distant-arrays.md). The Wronskian has size $2/(3\pi M)$. Multiplication by $P_s^m=O(e^{-M\log M+O(M)})$ gives the required error.

For $j=1$ we have $v_1=0$. For $j=20$ put $w=w_K-w_W$, $q=q_K-q_W$. By (10) and (6) in [the preceding proof](adding-weak-obstacles-to-two-calibrated-waves.md),
$$
 \begin{aligned}
 v_{20}&=w+q-q-S_W\big(T(w+q)+q\big),\\
 B(w+q)+\|T(w+q)\|_X&\le C(f+e^{-4M\log M+O(M)}),\\
 \|q\|_X+\|q\|_{Y_+}&\le Ct(t+G).
 \end{aligned}
$$
Here $B$ denotes the $\ell^2$ norm of outgoing coefficients. To estimate $H_s^m(b)(v_{20})_{\pm s}$ with conjugation as appropriate, use the coefficient bound for $w+q$, costing $e^{M\log M+O(M)}$. For $q$ use its trace on $r_+$, and for the last correction its trace on $r_0$, costing only $e^{O(M)}$ in each case by the Hankel ratios. This proves (9). The distinction between the coefficient and trace estimates is needed at these capacities.

## 4. The determinant at every ring radius

Write $z=b/r<\lambda$, $L_j=q_{j,a}/q_{j,b}$. The crossing has $L_1>0$ and $L_{20}<0$. By the fixed-argument Bessel series, uniformly for these four shifts,
$$
 \begin{aligned}
   \lambda^{-l}D_s^m
      &=\lambda^m\left(1+\frac{b^2-a^2}{4l}+O(l^{-2})\right),\\
   B_m(l)&= z^m Z_{|m|}(r)
          \left(1+\frac{r^2-b^2}{4l}-\frac{m}{l}+O(l^{-2})\right),\\
   P_s^m&=J_s(b)(1+O(\lambda^{2s})).
 \end{aligned}                                                    \tag{10}
$$
Indeed the leading factors for $J_s(b)$ and $H_s^m(r)$ are $(b/2)^s/s!$ and $-i\,\operatorname{sgn}(m)(s-1)!(2/r)^s/\pi$, with relative corrections $-b^2/(4s)$ and $r^2/(4s)$ up to $O(s^{-2})$. The term $-m/l$ comes from $l/s$.

Consider rows $1,-1,20$. Divide by $q_{|m|,b}$, remove the common factors in columns two and three through first order, and change the sign of column two. Up to $O(l^{-2})$ the rows are
$$
                \left(1,\ y_m,\ w_m(1-m/l)\right),\qquad
      y_m=L_{|m|}\lambda^m,\quad
      w_m=z^m Z_{|m|}(r)/q_{|m|,b}.
$$
Unless both $Z_j(r)$ vanish, the inverse of the original three-row matrix is $O(l)$. To see this, the first two rows uniquely interpolate the first two columns, and the weight of row $1$ at the third row is
$$
           A=\frac{y_{-1}-y_{20}}{y_{-1}-y_1}>1,\qquad
     \frac{A-1}{A}=\frac{y_1-y_{20}}{y_{-1}-y_{20}}>\lambda^2 .
$$
If the leading determinant vanishes, $w_{20}=A w_1+(1-A)w_{-1}$. Then $Z_1(r)\ne0$, since otherwise both radial functions vanish. The coefficient of $1/l$ in the third-row interpolation error is
$$
 -20w_{20}+Aw_1-(1-A)w_{-1}
      =\frac{Z_1(r)}{q_{1,b}}
                     \left(-19Az+\frac{21(A-1)}{z}\right)\ne0.   \tag{11}
$$
Here $z^2<\lambda^2<(A-1)/A$. This proves the inverse bound even at a zero of the leading determinant. If both $Z_j(r)$ vanish, the source column vanishes exactly and the first two rows suffice to recover $X_l,Y_l$.

Choose $C_*,C'$ so large that (1) and the assumed bound on $f$ make all four errors in (9) $o(J_N(b)/l^2)$. This is possible since $tG\le(t^2+G^2)/2$, $J_N(b)=e^{-M\log M+O(M)}$, and the constants in the error estimates can be fixed for $f,t\le1$ before choosing $C_*,C'$. On rows $1,-1,20$ the orders are $N+21,N+19,N+40$. By the factorial ratios in (10) and the bounds in (3), all three right sides of (9) are $o(J_N(b)/l)$. Hence $X_l,Y_l$ and, when present, $S_l$ are $o(J_N(b))$. On row $-20$ the order is $N$, and the left side is therefore $o(J_N(b))$. The right side has modulus at least $(c_0/2)J_N(b)$ for large $M$ by (3). This contradiction proves (2).

**Checks.** The [interval calculation](check_complete_ring.py) checks (11) at an actual zero of the leading determinant and compares the first-order prediction with the full matrix at large orders. In the range $r>b^2/a$ a root is bracketed at $35.6437988\pm 3.2\cdot 10^{-8}$. The coefficient in (11) lies between $-0.092078$ and $-0.092076$. No numerical test of finitely many radii is used for the universal assertion.

**What worked.** At the first missing negative order both unknown wall coefficients and the ring coefficient are too small to cancel the incident term. The first correction to the determinant matters because the limiting matrix can be singular.

**Limit.** The comparison loses the scale $t^2+t\delta$ in (8). It does not exclude larger capacities on a complete ring or independent rings with separate angular coefficients.
