# Equal densities at the two growing coordinates, without any branching assumption

Use the planar sound-soft hypotheses and notation of [the growth-rate gap](gap-in-paired-growth-rates.md). Thus the exterior map is regular and univalent with a simple pole at infinity and only distinct simple nonzero interior poles $p_j$. Fix two prescribed nonparallel incident directions. On the universal parameter disk of a normalized common zero curve off the original rim, let $\mu,\nu$ be the height measures at fixed lifts of $t=0$ and $u=r_j=\bar p_j$, respectively. Put $\sigma=(\mu+\nu)/2$.

**Theorem.** On the set where both densities with respect to $\sigma$ are positive,
$$
                       \frac{d\mu}{d\sigma}=\frac{d\nu}{d\sigma}=1
                   \qquad \sigma\text{-almost everywhere}.                 \tag{1}
$$
This also holds after exchanging coordinates at $u=\infty,\ t=1/p_j$. The assertion is about measures attached to each individual analytic curve. It uses no generic choice of waves and no finiteness or atomicity hypothesis.

This eliminates the full range of unequal densities left by the preceding proof. The key is to prescribe the point of stationary phase and **move the coordinate being tested**. The shift is small in absolute value but may be larger than the distance to a zero of the amplitude. We compare areas using logarithmic potentials, so we do not have to enlarge the exceptional set by that shift.

## 1. The area that a counterexample to (1) would require

Let $Z,V$ be the global half-plane coordinates of the two projections in the chosen lifts and put
$$
                h=(Z+V)/2,\qquad x=(V-Z)/2,\qquad H=\Re h.
$$
If (1) fails, the [paired cusp inequality](paired-cusps-of-a-common-zero-curve.md) gives a positive $\sigma$ measure set with
$$
                  0<\frac{d((\nu-\mu)/2)}{d\sigma}<1.
$$
Choose a differentiation value $c$ strictly between zero and one on this set. Choose constants
$$
             c<a<b<1,\qquad c(1+\rho)+\epsilon<a,\qquad 0<\epsilon<c/2
$$
with $\rho>0$ small. In Section 1 of the preceding proof, the area estimate (3) uses only $0<c<1$, with $\epsilon$ sufficiently small. The restriction $c<2/3$ there enters later, in the estimate for the displacement.

Use physical coordinates $X=f(1/t)-f(1)$, $Y=\overline{f(\bar u)-f(1)}$ and $\lambda=k^2/4$. Whenever both $\Re Z$ and $\Re V$ are large, (7) of the preceding proof gives fixed constants $\gamma_1,\gamma_2$ and variables
$$
 \begin{aligned}
      T&=2\sqrt{-\lambda XY}=e^{h_1},\qquad s=T/(2X)=e^{x_1},\\
      w&=x+\gamma_2,\qquad h_1=h+\gamma_1+E_1(h,w),\qquad
                                    x_1=w+E_2(h,w).
 \end{aligned}                                                             \tag{2}
$$
In fact the errors are holomorphic in these independent variables and, together with first derivatives, are $O(e^{-\Re Z}+e^{-\Re V})$. Each physical logarithm is its half-plane coordinate plus a constant and a holomorphic function of the exponential of the negative coordinate vanishing at zero. Here $Z=h-w+\gamma_2$, $V=h+w-\gamma_2$.

Take the periodic phase cutoff from the preceding proof supported on $|\Im(h+\gamma_1)-2\pi n|<1/30$ for integers $n$. With the disk origin chosen there, $G(\zeta)=\log(1/|\zeta|)/(2\pi)$, the set
$$
\begin{aligned}
    R\le H&\le(1+\rho)R,\qquad |\Im(h+\gamma_1)-2\pi n|\le1/30,\\
    c_0 R\le\Re w&\le aR,\qquad |\Im h|+|\Im w|\le 5R^2
\end{aligned}                                                              \tag{3}
$$
has $\int G|w'|^2\,dA\ge c_1 R$ for all large $R$, for fixed positive $c_0,c_1$. This follows by including the set of (3) in the preceding proof, decreasing $c_0$ and taking $R$ large.

We work one phase index $n$ at a time. Enlarge its $h$ rectangle by two in the real direction and to angular width $|\Im(h+\gamma_1)-2\pi n|<1/12$. We only need $|n|\le C R^2$. Split the $w$ rectangle into closed boxes of imaginary width at most $2\pi$ by using the nearest imaginary part of a logarithm of $\alpha=ik\bar d/2$ for one incident direction $d$. There are polynomially many boxes. We allow an extra unit around each box when evaluating (2).

## 2. A set of forbidden moving values

For the index and box fixed above, the zero identity requires
$$
      I=\sqrt{\frac{T}{2\pi}}\int_{-\theta_0}^{\theta_0}
             e^{-T(1-\cos\theta)}\mathcal A(x_1+i\theta)\,d\theta
                  =O(e^{-c_2 K}),\qquad K=|T|\ge c_3 e^R .                 \tag{4}
$$
Here $\theta_0>0$ is a small fixed constant and $|\arg T|<1/10$. Indeed (9)–(10) of the preceding proof apply on the enlarged region. They require only $|s|\to\infty$, $|s|/K\to0$ with the indicated phase and polynomially bounded lifted angles. The amplitude is fixed throughout the region. The lifted terminal arguments in its Laplace integrals are obtained from $\log X=h_1-x_1-\log 2$ and $\log Y=h_1+x_1+\mathrm{const}$ by rotating $h_1$ to imaginary part $2\pi n$, with fixed logarithmic constants. This follows from $sX=-\lambda Y/s=T/2$ and fixes the two ray determinations even when the original curve has many branches.

Put $D=e^{bR}$. For $y$ in the chosen box, use the zero count for $\mathcal B(y)=(e^y-\alpha)\mathcal A(y)$ in Section 3 of the preceding proof. Specifically $\mathcal B$ is entire, takes the value $\alpha\ne0$ at the central logarithm of $\alpha$ and has log upper bound $C e^{aR}$ on a disk of radius $aR+C_4+2$ about it. Take $C_4$ large enough to give the box a margin of five as there. There are at most $C R e^{aR}$ zeros $y_j$ inside a circle of radius $l$ between $aR+C_4$ and $aR+C_4+1$ avoiding zeros. Use the compact good set $E$ in the box defined by
$$
                        \sum_j \min(D,|y-y_j|^{-2})\le D/100 .
$$
The complement has area at most $C R^{m} e^{-(b-a)R}$ with fixed $m$, by integrating each summand. All constants and polynomial bounds below are uniform over the polynomially many boxes and indices.

Let $P(y)=\mathcal A'(y)/\mathcal A(y)$ on $E$. The Blaschke factorization there gives
$$
 \begin{aligned}
       \log|\mathcal A(y)|&\ge -C D,\qquad |P(y)|\le C D,\\
       |P(y)-P(y')|&\le C D|y-y'|\qquad (y,y'\in E),                       \tag{5}\\
       \log|\mathcal A(y+i t)/\mathcal A(y)|
                      &\le\Re(i t P(y))+C D t^2\qquad (|t|\le\theta_0).
 \end{aligned}
$$
We justify the last two bounds, which include points separated by zeros. Factor $\mathcal A$ on the box and its unit enlargement as a product of $y-y_j$ times a nonvanishing factor. The latter has a holomorphic logarithm with first and second derivatives bounded by $C R^m e^{aR}$ by the Harnack argument of Section 3 there, including the denominators of the Blaschke factors and $e^y-\alpha$. For the sum of the simple fractions use
$$
  \sum_j\frac{1}{|y-y_j||y'-y_j|}
       \le \left(\sum_j |y-y_j|^{-2}\sum_j |y'-y_j|^{-2}\right)^{1/2}
       \le D/100 .
$$
For the last line of (5) use $\log|1+q|\le\Re q+|q|^2/2$ for each numerator and Taylor's formula on the nonvanishing factor. Also $|P'|\le C D$ throughout $|w-y|\le 2/\sqrt D$ since each zero is at distance at least $10/\sqrt D$ from $y$.

For each $y\in E$ and $h$ in the enlarged phase rectangle solve for $w=F_h(y)$ in
$$
                 w=y+\operatorname{arsinh}\!\left(P(y)e^{-h_1(h,w)}\right)
                              -E_2(h,w).                                  \tag{6}
$$
Use the branch vanishing at zero. By (2) and (5) this is a contraction on $|w-y|\le 1/2$ with the right side differing from $y$ by $O(e^{-(1-b)R})$. Thus $F_h(y)$ is holomorphic in $h$. Write $\delta_h(y)=F_h(y)-y$. For some $\kappa>0$,
$$
        \sup_E|\delta_h|+\sup_E|\partial_h\delta_h|
                         +\operatorname{Lip}_E(\delta_h)\le C e^{-\kappa R}. \tag{7}
$$
Indeed the partial derivatives of the right side of (6) in $h,w$ are $O(e^{-(1-b)R})$, and after subtracting $y$ its dependence on $y$ with $w$ fixed has the same Lipschitz bound by (5). Take differences in the contraction identity. These estimates use the convex enlarged box in $w$ and need no smoothness of $E$.

**Claim.** On the parameter disk with $h$ in the enlarged phase rectangle, $w$ never equals $F_h(y)$ for any $y\in E$.

Suppose there were equality. Then (2) and (6) give $x_1+i\theta_c=y$ for
$$
                    \theta_c=i\operatorname{arsinh}(P(y)/T),\qquad
          T\sin\theta_c=iP(y),\qquad |\theta_c|=O(D/K)=o(1).
$$
Translate the interval in (4) by $\theta_c$, with the two end connectors. This only deforms the original holomorphic integrand, which has no pole anywhere in the swept rectangle since $\Re x_1\ge c_0 R-O(1)$. Its zeros do not obstruct the deformation. The connectors cost $O(e^{-c_4 K})$ including normalization, since their real exponents are strictly negative of order $K$ and $\log^+|\mathcal A|\le C D=o(K)$ there.

On the translated segment with real coordinate $t$ divide the integrand by
$$
                    J_c=e^{-T(1-\cos\theta_c)}\mathcal A(y) .
$$
The exponent difference from the kernel is
$$
         -T\cos\theta_c(1-\cos t)-T\sin\theta_c\sin t .
$$
By (5) the logarithm of the modulus of the resulting ratio is at most
$$
       -\Re(T\cos\theta_c)(1-\cos t)+\Re(i P(y)(t-\sin t))+C D t^2
                         \le -c_5 K t^2.
$$
On $|t|\le M_1/\sqrt K$ for fixed $M_1$ a holomorphic logarithm near $y$ gives the full complex exponent of the ratio as $-Tt^2/2+o(1)$, uniformly, by the derivative bound following (5). Here $D/K\to0$ suffices. Gaussian integration, first on this interval and then with $M_1\to\infty$, gives $I=J_c(1+o(1))$ since
$$
                          \log|J_c|\ge-C(D+D^2/K)=-o(K).
$$
This contradicts (4) and proves the claim. In particular we never required a zero-free disk containing **both** $x_1$ and $y$.

## 3. A comparison for moving values

We prove that the portion of (3) with $w\in E$ has exponentially small weighted area for the fixed phase index and box. Consider the real potential
$$
       U(h,w)=\int_E\left(\log|w-y|-\log|w-F_h(y)|\right)dA(y).
$$
On the parameter disk where $h$ lies in the enlarged rectangle, with $h,w$ now functions of the disk variable, the claim gives
$$
             \Delta U=2\pi {\boldsymbol 1}_E(w)|w'|^2 .                     \tag{8}
$$
In fact the second integral is harmonic there. On compact parameter neighborhoods the forbidden values stay a positive distance away by continuity and compactness of $E$, and $w-F_h(y)$ is holomorphic. For the first integral use $\Delta\log|w-y|=2\pi\delta_y$ in the plane. The chain rule in (8) holds distributionally, for example by smoothing the indicator in the $w$ plane. Its mollifications are bounded by one and converge at almost every target point. Pull back away from the discrete critical set by local changes of variables and use dominated convergence. The potentials converge locally uniformly by local integrability of the logarithm. The map $w$ cannot be constant in view of (3) and its positive area lower bound.

Uniformly on the enlarged phase rectangle we have, for some $\kappa_1>0$,
$$
        |U|\le C e^{-\kappa_1 R},\qquad
        |\nabla U|\le C e^{-\kappa_1 R}(|w'|+|h'|)                          \tag{9}
$$
where the gradient is after composition. We include the proof since pointwise avoidance gives no lower bound on the distance to the moving targets.

Let $q=C e^{-\kappa R}$ majorize (7) with $q<1/4$. For given $h$ the map $F_h$ satisfies
$$
        (1-q)|y-y'|\le |F_h(y)-F_h(y')|\le(1+q)|y-y'| .
$$
Thus the area in $E$ mapped into any disk of radius $r$ is at most $C r^2$ by the diameter bound. The same estimate holds for the identity. For $|w-y|\le 2q$, dyadic annuli about $w$ in the two target planes bound the integrated absolute logarithms by $C q^2(1+|\log q|)$ and the integrated reciprocal distances by $C q$. For $|w-y|>2q$ the two logarithms differ by at most $Cq/|w-y|$ and the two complex reciprocal kernels by at most $Cq/|w-y|^2$. Integrating to radius one and using the polynomial area bound of the box beyond gives $C(1+R)^m q(1+|\log q|)$ for these errors. The additional derivative through $h$ is bounded by $q|h'|$ times the integrated reciprocal distance to $F_h(y)$, again at most polynomial. These estimates justify (9) with a smaller exponent. Differentiation of the first potential once is valid by local integrability and translation continuity of the reciprocal kernel, and for the second by the local positive separation above.

Take a smooth nonnegative cutoff $p(h)$ equal to one on the original phase rectangle of (3) and supported in the enlarged one. Its derivatives through order two can be bounded by constants independent of $n,R$. Set $p U=0$ off that support. The product formula gives on the whole parameter disk
$$
  \Delta(pU)=2\pi p(h){\boldsymbol 1}_E(w)|w'|^2
                   + O(e^{-\kappa_1 R})(|h'|^2+|w'|^2)
                              {\boldsymbol 1}_{\{H\le C R\}} .              \tag{10}
$$
Here we used (8)–(9) and holomorphy of $h$. Both squared derivatives on the right have integrals against $G$ of order $O(R)$ on the indicated region. Indeed $\Re Z,\Re V\le2H$ and the positive harmonic estimate (4) of the preceding proof applies to both.

Apply the Green formula for means to (10) first on concentric disks of radius $r<1$. This is legitimate also in the displayed weak form by local smoothing, since the Laplacian is locally bounded and the logarithmic kernel is locally integrable. The absolute circular means of $pU$ and its value at zero are exponentially small by (9). The error term contributes at most $C R e^{-\kappa_1 R}$ uniformly in $r$. Let $r$ increase to one in the nonnegative main term to obtain
$$
                  \int G\,p(h){\boldsymbol 1}_E(w)|w'|^2\,dA
                                  \le C(1+R)e^{-\kappa_1 R}.              \tag{11}
$$

For the remaining target values in the box use its exceptional area bound in Section 2 and Jensen as in Section 5 of the preceding proof. The sum of $G$ over all preimages of each such $w$ value is $O(\log(2+R))$ because $w$ is an affine combination of two positive-real-part functions, the values have size $O(R^2)$ and their real parts exceed $c_0 R$. The area formula bounds their total contribution by $C(1+R)^{m+1}e^{-(b-a)R}$.

Summing over the polynomial number of phase indices and boxes contradicts the lower bound $c_1 R$ on (3). This proves (1).

**What worked.** Centering the Gaussian at a prescribed good point gives forbidden targets depending holomorphically on $h$. Their displacement and its first derivatives are exponentially small. The difference of logarithmic potentials converts this into an area estimate even across infinitely many sheets. There is no comparison between the displacement and the zero spacing in this argument.

**Where this stops.** If the two densities agree then the lower bound for the area of $x=(V-Z)/2$ need not hold. The result leaves this equality case and pairings in which the second physical coordinate stays finite.

[Checks](check_moving_saddle.py) test the displaced stationary point, an example where the shift exceeds the distance to an amplitude zero, and the moving logarithmic potential.
