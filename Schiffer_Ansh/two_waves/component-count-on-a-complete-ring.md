# A necessary number of common obstacles around a ring

We consider the same two **individual incident plane waves** and the same calibrated distant disks as in [the complete ring result](weak-obstacles-around-a-complete-ring.md). In this note there is no prescribed rate of decay of the added capacity.

Fix $k=1$ in the plane. Compare
$$
                  A_R\cup C_R\cup K,\qquad A_R\cup C_R\cup W ,
$$
where the two central $C^2$ radial graphs converge in $C^2$ to the reference circles of radii $a<b$ of angular orders $1,20$. Use either the indicated calibrated $A_R$ or the general conditions of Section 1 of that result. As there, choose a fixed radius $r>L>b^2/a$. Write $t$ for the squared $H^1$ capacity in that note, $\delta=\sup_{y\in C_R}||y|-r|$, and $N_C$ for the number of connected components in $C_R$. We assume the reference radial functions satisfy
$$
                         |Z_1(r)|+|Z_{20}(r)|>0 .
$$

**Theorem.** Suppose $t\to0$ and every added component meets the circle of radius $r$. If both complete complex patterns agree, then for sufficiently large $R$
$$
                             t N_C\ge c>0.                       \tag{1}
$$
In particular adding $N_C$ arbitrarily placed disks centered on the circle cannot turn these examples into an exact two-wave match if $tN_C\to0$. There is no minimum angular separation and $N_C$ may tend to infinity. In fact every individual component must have diameter at most $C\exp(-c/t^2)$.

More generally, allow $\delta=O(t^\alpha)$ for any fixed $\alpha>0$ in place of the intersection condition. Then
$$
                         N_C\ge \frac{c}{t+\sqrt\delta} .         \tag{2}
$$
We obtain a bound on concentration, in addition to the count. Let $\mu=(-\Delta+1)h$, where $h$ is the minimizer defining $t$, and let $\nu$ be the probability measure on angles obtained by projecting $\mu/t$ radially. For some $\kappa>0$ put
$$
        J=\left\lfloor\frac{\kappa}{t+\sqrt\delta}\right\rfloor,\qquad
        \nu_l=\int e^{-il\theta}\,d\nu(\theta).
$$
Whenever both patterns agree we have
$$
                      \sum_{l=1}^J|\nu_l|\le C.                   \tag{3}
$$
The constants here can depend on the fixed setup. They do not depend on the count, angles or separation of the added components.

## 1. The source estimate in total variation

We need to control many angular coefficients at once, without losses from differentiating tests of high order. We sharpen [equation (6) of the ring proof](weak-obstacles-around-a-complete-ring.md). In its notation $Qf=R^+\rho_f$ is the outgoing wave from the added components at a regular input $f$. Then
$$
                  \|\rho_f+f\mu\|_{\rm TV}
                              \le Ct^2\|f\|_{C^2}.               \tag{4}
$$
The norm on the right is on a fixed neighborhood of the ring, with a cutoff supported there. The total variation on the left is of a complex measure, including the assertion that the distribution is a measure.

Recall that $\mu$ is positive of mass $t$ and $h=R^0\mu$, where $R^0=(-\Delta+1)^{-1}$. On any fixed bounded neighborhood the kernel of $R^0$ is bounded by $C(1+|\log |x||)$ and its gradient by $C(1+1/|x|)$, by the order-zero series. Thus by integration against $\mu$,
$$
                 \|h\|_4+\|\nabla h\|_{4/3}\le Ct
$$
on such neighborhoods. Also $\|h\|_{L^2(\mathbb R^2)}\le Ct$. For the projection $P$ of that proof and a real test with $|g|\le1$ we have $|Pg|\le h$ almost everywhere. Indeed $Pg$ agrees with $g$ on the added material, and testing $Pg-h$ against its positive part gives zero squared $H^1$ norm. Apply the same argument to $-g$. A constant factor suffices for complex $g$.

Write $u+P T_0 u=-Pf$ with $\rho_f=(-\Delta+1)u$, as in that proof. By the product rule and projected orthogonality,
$$
 (Pf,Pg)_1=(fh,Pg)_1
     =\int fg\,d\mu-\int (2\nabla f\cdot\nabla h+h\Delta f)Pg .
$$
For the first term use $(h,fPg)_1=(h,fg)_1$. The last integral is $O(t^2\|f\|_{C^2})$ by the preceding estimates. Furthermore
$$
                \|(-\Delta+1)T_0 u\|_2\le Ct\|f\|_{C^2}.
$$
Indeed $T_0u$ is a fixed cutoff times $R^+\rho_f-u$, and before cutoff $(-\Delta+1)(R^+\rho_f-u)=2R^+\rho_f$. In the preceding proof $\|u+Pf\|_{H^1}\le Ct^{3/2}\|f\|_{C^2}$ and $\|Pf-fh\|_{H^1}\le Ct\|f\|_{C^2}$. Thus $u$ has $L^2$ norm $O(t\|f\|_{C^2})$. The local $C^1$ bound for the difference of resolvents applied to $(-\Delta+1)Pf$ there, and the $H^1$ to local $H^3$ bound on the remainder, give $O(t\|f\|_{C^2})$ in $C^1$ for $R^+\rho_f-u$ on the fixed cutoff support. This proves the displayed estimate, including the cutoff derivatives. Hence $|(T_0u,Pg)_1|\le Ct^2\|f\|_{C^2}$. Substituting in $(u,g)_1$ proves (4) by testing against smooth functions bounded by one.

## 2. What is known before estimating high orders

First suppose $\delta=O(t^\alpha)$. By [the complete ring theorem](weak-obstacles-around-a-complete-ring.md) an exact match is impossible if $t=0$ or $t^2+t\delta\le e^{-M\log M-C_*M}$. Thus for a sequence of exact matches there is a fixed $\epsilon>0$ such that
$$
                     t\ge e^{-(1-\epsilon)M\log M}
$$
eventually. This follows using $t^2+t\delta\le C t^{1+\min(1,\alpha)}$. In particular $e^{-M\log M+CM}=o(t)$ for **every fixed** $C$.

For $j=1,20$ let $p_j,w_j$ be the actual regular input and outgoing central correction on the smaller configuration. The incident directions may be opposite. Both waves now match exactly. Each $p_j+w_j$ vanishes on both central walls, by separation of the outgoing terms as in [Section 2 of the calibrated array proof](adding-weak-obstacles-to-two-calibrated-waves.md). Write $p_j^0,w_j^0$ for the circular fields and $U_j^*=p_j^0+w_j^0=Z_j(s)e^{ij\theta}$ in physical polar coordinates $(s,\theta)$. Use log displacements $h_a,h_b$, so the actual wall radii are $d\exp h_d(\theta)$, $d=a,b$. By (7) of the complete ring proof the displacements are $O(t)$ in $C^2$ and $w_j-w_j^0$ has $O(t)$ outgoing Cauchy data on a fixed circle outside $b$. We have
$$
        p_j-p_j^0=f_j+R^+\rho_j,\qquad
        \|\rho_j+U_j^*\mu\|_{\rm TV}\le Ct^2 .                    \tag{5}
$$
Here $f_j$ is $O(t)$ on **any fixed disk** for sufficiently large $R$, with a constant depending on that disk. Indeed $f_j=E_j+T(w_j-w_j^0+q_{K,j})$ in (7)–(8) of the complete ring proof, where $q_{K,j}$ is the added radiation. The fixed-disk enlargement estimate and the distant return bound give the assertion. The input to $Q$ is within $O(t)$ of $U_j^*$ in $C^2$ near the ring. Apply (4) and use $\mu(\mathbb R^2)=t$.

We will use a fixed small amount of analytic continuation before introducing order-dependent weights. Both outgoing waves extend to a fixed circle $h_*<a$ with their differences from the reference tending to zero in the sum of the absolute angular coefficients there. For the first row this is [the inner-wall continuation proof](continuation-through-the-inner-wall.md). The same proof applies to order 20. In its complex coordinates the reference pair of the field and its conjugate is
$$
 Z_j(\sqrt{zv})\big((z/\sqrt{zv})^j,(\sqrt{zv}/z)^j\big)^t .
$$
At $v=b^2/z$ the first zero in $v$ is simple, and the two derivative columns at the inner edge are proportional to $((z/a)^j,(a/z)^j)^t$ and $((z/b)^j,(b/z)^j)^t$. They are independent for either $j>0$. These give both required steps of the proof, the simple root and the invertible two-variable equation. Choose the common $h_*$ close enough to $a$ that $b^2/h_*<L$.

Consequently on the circle $d=a,b$ the outgoing perturbations have angular series tending to zero with any exponential weight strictly below $d/h_*$, by the Hankel ratios. The same is true for $h_d$. To check the latter, use the real part of the first total field after removing $e^{i\theta}$. Its complexification in the angular parameter converges uniformly near radial value $d$ in every smaller strip, by the outgoing series and the regular input series on $B_L$. For the real part use the sum of the series and its coefficientwise conjugate with reversed orders, divided by two. The limiting radial derivative is nonzero. The near-zero log displacement therefore exists holomorphically in the strip and tends to zero there by the implicit function theorem, and on the real slice it agrees with the given wall. Shrink the strip to get summable exponential bounds, also with fixed powers of the order. These statements give uniform smallness, without a rate in $t$ yet.

## 3. Estimating the angular equations

Put $\lambda=a/b$ and $U=\lambda r/b>1$. For $1\le u\le U$ define
$$
 W_a(l)=u^{\min(|l|,J)},\qquad
 W_b(l)=\lambda^{-|l|}W_a(l),\qquad \omega=u/U .
$$
For either wall use the norm
$$
                  \|v\|_d=\sum_l (1+|l|)W_d(l)|v_l|.
$$
The weights, including the linear factor, are submultiplicative by the triangle inequality, so products cost at most the product of norms. The factor $\lambda^{-|l|}$ in $W_b$ is **outside** the cutoff. It cancels exactly the exponential loss in passing from the inner outgoing trace to the outer one.

Use rows $m=1,-1,20,-20$ as before, taking conjugates at negative labels and removing $e^{im\theta}$ from each row. For relative order $l$ the absolute radial order is $n=|l+m|$. Let $x_{d,m,l}, y_{d,m,l}$ denote the regular and outgoing perturbation coefficients evaluated on the reference circle $d$. Thus $x$ uses $J_n(d)$ and $y$ uses $H_n^m(d)$, where the Hankel kind is first for $m>0$, second for $m<0$. The negative $l$ estimates follow by conjugating and reversing $m,l$. For the finitely many low orders in bounds on $x$ include the absolute regular coefficient itself in the norm as well. This avoids division at any zero of $J_n(d)$.

Set $A_{d,m}=dZ_{|m|}'(d)$ and $D_{m,l}=H_n^m(b)/H_n^m(a)$. The two boundary equations are
$$
 \begin{aligned}
      x_{d,m,l}+y_{d,m,l}+A_{d,m}(h_d)_l+\mathcal R_{d,m,l}&=0,
                                   \qquad d=a,b,\\
                         y_{b,m,l}&=D_{m,l}y_{a,m,l}.
 \end{aligned}                                                     \tag{6}
$$
Here $\mathcal R$ consists of the nonlinear terms of the reference radial field at $d e^{h_d}$ and the changes in evaluating $x,y$ at $d e^{h_d}$ instead of $d$. Denote the sums of the above norms of $x$, of $(y,h_a,h_b)$, and of $\mathcal R$ by $P,X,E$ respectively, with each term at its own wall. Fix a sufficiently large integer $l_0$, independent of $J$.

**Linear estimate.** For all $u$,
$$
                             X\le C(t+P+E).                       \tag{7}
$$
For $l\ge l_0$ subtract $D_{m,l}$ times the inner equation from the outer one. With the two respective weights on the graph coefficients the columns are
$$
             A_{b,m},\qquad -\lambda^{-l}D_{m,l} A_{a,m}.
$$
The latter tends to $-\lambda^m A_{a,m}$. The first two rows are uniformly invertible by $\lambda\ne1$ and simple radial zeros. Once the graph coefficients are estimated, use (6) for $y$. The finitely many remaining orders of the unknowns cost $O(t)$ by Section 2, transporting the outgoing Cauchy data over only fixed orders. This proves (7).

**The additional column.** Define
$$
                      B_u=\sum_{l=l_0}^{J}\omega^l|\nu_l|.
$$
We claim
$$
              P\le Ct(1+B_u),\qquad
              t B_u\le C(t+E) .                                 \tag{8}
$$
All constants are independent of $J,u$ for $Jt\le1$ and $J^2\delta\le1$.

Here are the coefficient details. The regular part $f_j$ in (5) costs $O(t)$ in $P$. Use a circle of radius greater than $2r$ in the fixed-disk estimate and the large-order ratios of $J_n$. For $l\ge l_0$ the contribution of the source to $x_{b,m,l}$ has the form
$$
 \frac{t}{l}(b/r)^l\big(C_{m,l}\nu_l+e_{m,l}\big),\qquad
 C_{m,l}\longrightarrow -\frac{1}{4\pi}(b/r)^m Z_{|m|}(r),
 \qquad |e_{m,l}|\le C(t+l\delta)e^{C l\delta}.                    \tag{9}
$$
Indeed the coefficient before evaluation on the wall is the pairing against $(i\,\operatorname{sgn}(m)/4)H_n^m(|y|)e^{-in\arg y}$, with the source conjugated in negative rows. Substitute (5) and freeze the radius in the leading term at $r$. The product $J_n(b)H_n^m(r)$ has magnitude at most $C(b/r)^n/n$, with leading factor $-i\,\operatorname{sgn}(m)/\pi$ times $(b/r)^n/n$. Its radial derivative in the second factor costs at most $C n$ times this bound over the small interval of radii, allowing $e^{C n\delta}$ from the radial ratio. These estimates follow from the fixed-argument series and differentiation by the order recurrence. This proves (9), including the contribution of the total variation error. At the inner circle multiply by $J_n(a)/J_n(b)=O(\lambda^n)$.

After weighting, the geometric factor at $b$ is
$$
          W_b(l)(b/r)^l=\omega^{\min(l,J)}U^{-(l-J)_+}.
$$
Through $J$ the weighted error sum in (9) is at most $Ct(Jt+J^2\delta)$. Beyond $J$ use $|\nu_l|\le1$, $J\delta\le1$ and the geometric tail to bound the entire sum there by $Ct$. This proves the first estimate of (8).

To prove the second, use the same subtraction as for (7), now keeping the leading source from (9) on the left. In addition to the two graph columns there is the column
$$
              (1-D_{m,l}J_n(a)/J_n(b))C_{m,l}
$$
multiplying $(t/l)\omega^l\nu_l$ in the weighted equations for $l_0\le l\le J$ before including $1+l$. These three columns in four rows have a uniformly bounded left inverse for large $l$. Indeed the limiting source column, apart from a common scalar, is $(b/r)^m Z_{|m|}(r)$. It is outside the span of the limiting two graph columns by [the four-row calculation (6)](weak-arrays-on-incomplete-rings.md). Explicitly, if it were in the span, solve the two rows of each absolute order $j$ for the same graph unknowns $X',Y'$, absorbing the factors $a,b$ in them. With $z=b/r$ their equations would be
$$
 q_{j,b}X'-q_{j,a}\lambda^{\pm j}Y'=z^{\pm j}Z_j(r),
                  \qquad q_{j,d}=Z_j'(d).
$$
Eliminating $Z_j(r)$ gives $X'/Y'$ equal, for nonzero $Y'$, to $q_{j,a}/q_{j,b}$ times a strictly positive number, since $0<z<\lambda<1$. This contradicts the opposite signs for $j=1,20$. If $Y'=0$ the equations force $X'=0$ and then both radial values zero. Thus the asserted inverse exists. Estimate the third unknown with this inverse and sum with factor $1+l$. The error in (9) and the terms from $f_j$ cost $O(t)$, giving the second estimate in (8).

## 4. Nonlinear terms and the cutoff

We show that for a sufficiently small fixed $\kappa$, (7)–(8) imply
$$
                     X+P+t B_u\le Ct\qquad(1\le u\le U).          \tag{10}
$$
The cost of one angular derivative in the nonlinear estimate is the reason that $J$ is of size at most a small constant times $1/t$.

For each regular or outgoing radial factor of order $n=|l+m|$, moving from $d$ to $d e^h$ changes its value in the angular norm by at most
$$
       C(1+|l|)\|h\|_d
               \exp(C(1+|l|)\|h\|_d)                             \tag{11}
$$
times the modulus of the initial value, with the low-order convention for regular factors. This estimate is for the radial multiplier alone, before restoring $e^{il\theta}$. In log radius $v$ the radial equation is $Y''=(n^2-d^2 e^{2v})Y$. Use the vector $(Y,Y'/(1+n))$. Its initial size is bounded by a constant times the stated initial factor by the Bessel derivative recurrence. Its matrix on $|v|\le1$ has norm at most $C(1+n)$. Substitute $v=\tau h$ for $0\le\tau\le1$ in this system using the norm algebra. For $\|h\|_d\le1$ the coefficients of the system in $\tau$ have norm bounded by $C(1+n)\|h\|_d$ since $\|\exp(2\tau h)\|_d\le e^2$. Integration proves (11). The nonlinear part of the reference radial field costs $C\|h\|_d^2$.

We first obtain an auxiliary estimate with **uncapped** weights $\eta^{|l|},(\eta/\lambda)^{|l|}$ at $a,b$ respectively, for some fixed $\eta>1$. Choose $\eta$ close enough to one that even with $\eta$ replaced by $\eta^3$ the analytic smallness at the end of Section 2 holds and $\eta^3<U$. In these stronger weights $y,h$ are $o(1)$, and $x$ is $O(t)$ by (9) and the larger-disk estimate. Estimate (7) applies unchanged with uncapped weights. For the weights using $\eta$, (11) bounds $E$ by $o(1)X$ because the extra factor $1+|l|$ and the exponential in (11) are absorbed by the fixed margin between $\eta$ and $\eta^3$, since the graph norms tend to zero. It follows that
$$
 \sum_l(1+|l|)\left[
    \eta^{|l|}\big(|(h_a)_l|+|x_{a,l}|+|y_{a,l}|\big)
   +(\eta/\lambda)^{|l|}\big(|(h_b)_l|+|x_{b,l}|+|y_{b,l}|\big)
                         \right]\le C t ,                        \tag{12}
$$
where absolute values of row vectors sum over labels. This supplies the rate on a smaller strip.

Return to the capped weights. Choose a fixed integer $D$ with $\eta^{D/2}>2U$. Provided $JX\le1$ and $X$ is small, (11) gives
$$
                          E\le C J X(P+X)+Ct X .                 \tag{13}
$$
In fact through $|l|\le DJ$ the multiplier in (11) costs at most $C_D J X$. For $|l|>DJ$ the ratio of the capped weights to the ones in (12) is at most $U^J\eta^{-|l|}$. This absorbs $1+|l|$ and the exponential in (11) when $X$ is small, leaving $O(t X)$ by (12). In multiplying back by $e^{il\theta}$ we use exactly the factor $(1+|l|)W_d(l)$ of the original term. The bound also justifies absolute convergence after the substitution. The reference remainder is included in (13).

All capped norms are continuous in $u$ for each $J$ by (12). At $u=1$, (12) and $|\nu_l|\le1$ give $X+P+t B_u\le C_0t$. Put $Z=X+P+t B_u$. By (7), (8) and (13),
$$
                         Z\le C_1 t+C_2 J Z^2
$$
as long as $JZ\le1$ and $Z$ is small, absorbing $Ct X$ for small $t$. Choose $B>2(C_0+C_1+1)$, then $\kappa>0$ so small that $\kappa B<1$ and $C_2\kappa B^2<B/2$. Since $Jt\le\kappa$, the first value of $u$ with $Z=Bt$ is impossible. This proves (10). At $u=U$ the weight $\omega$ equals one. The omitted finitely many moments are bounded by one, so (3) follows.

## 5. Counting the actual components

For $|\theta|\le1/J$ the Fejér kernel
$$
         \frac{1}{J+1}\left|\sum_{l=0}^J e^{il\theta}\right|^2
$$
is at least $(J+1)\cos^2(1)$. Its integral against any angular translate of $\nu$ is bounded above by $1+2\sum_{l=1}^J|\nu_l|$. Consequently every arc of length $2/J$ carries at most $C/J$ of the mass.

We recall why each component has very small diameter. For a connected component with diameter $d$ choose a projection onto a line whose image contains an interval of length at least $d/2$. There is a probability measure $\pi$ compactly supported inside the component with that projection uniform on a subinterval of length at least $d/3$. For example cover the closed subinterval by projections of finitely many interior balls, split it into finitely many pieces and lift each on a straight segment in one of the balls. Then
$$
              \|\pi\|_{H^{-1}}^2\le C(1+\log^+(1/d)).
$$
Indeed the energy kernel of $(-\Delta+1)^{-1}$ has at most a logarithmic singularity, and distance dominates projected distance. Integrate the logarithm against the two uniform projections. Equivalently the energy identity follows by smoothing $\pi$ first, using the same logarithmic bound, then passing to the limit. The function $h$ equals one in the interior of the component. Thus
$$
                     1\le \sqrt t\,\|\pi\|_{H^{-1}},
$$
which yields $d\le C e^{-c/t}$. The angular projection of its closure therefore fits inside an arc of length $2/J$ for large $J$, since $J\le\kappa/t$ and all components stay away from zero. Each such arc contains at most $C/J$ of the probability, proving (2).

If every component meets the circle, the preceding diameter estimate already gives $\delta\le C e^{-c/t}$ before any use of (3). Thus $J$ is comparable to $1/t$ and (1) follows. To improve the diameter estimate in this case, fix a component and use the same $\pi$ supported there. Split $\mu$ into its part at angular distances at most $2/J$ from that component's central angle and the remainder. The first part has mass at most $Ct/J=O(t^2)$ by the arc bound. For each source in this part the average of the kernel against $\pi$ is at most $C(1+\log^+(1/d))$, by the uniform projection again. For the other sources the distance from the support of $\pi$ is bounded below by $c/J$ and the total mass is at most $t$. Using $h=R^0\mu$ gives
$$
      1=\int h\,d\pi\le Ct^2(1+\log^+(1/d))+Ct(1+\log J).
$$
The equality holds also for this singular test measure since the potential is continuous in the interior of the component, where $\mu$ has density one. The last term tends to zero, giving $d\le C\exp(-c/t^2)$ as claimed.

**What worked.** The positive source measure and the common angular moment in all four equations allow the input itself to be estimated along with the two walls. The weights on the two traces differ by the exact exponential needed for the outgoing radial ratio. The [checks](check_ring_count.py) test this choice of weights, the three-column rank at the exceptional radius of the previous proof and the Fejér estimate.

**Limit.** The necessary count diverges as $t\to0$, but each configuration may have a finite count growing faster than $1/t$. The theorem does not exclude such arrays.
