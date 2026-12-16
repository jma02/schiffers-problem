# A gap between allowed growth rates at two large coordinates

Use the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md) for two prescribed nonparallel waves and a planar sound-soft obstacle with a regular univalent rational exterior map with simple, distinct, nonzero interior poles $p_j$. Consider a reached common zero arc off its original rim. On the parameter disk of the normalized complex curve take any specified lifts of
$$
                           t=0,\qquad u=r_j=\bar p_j .
$$
Here the physical coordinates $X=f(1/t)-f(1)$ and $Y=\overline{f(\bar u)-f(1)}$ both have poles, but only the first characteristic trace carries the incident exponential. Denote the two height measures by $\mu,\nu$, respectively. They are positive finite singular measures.

**Theorem.** Write $\sigma=(\nu+\mu)/2$. On the set where both densities with respect to $\sigma$ are positive,
$$
       \frac{d\nu/d\sigma}{d\mu/d\sigma}=1
            \quad\text{or}\quad
       \frac{d\nu/d\sigma}{d\mu/d\sigma}\ge5
                  \qquad\text{for }\sigma\text{-almost every point}.       \tag{1}
$$
The same holds after exchanging coordinates at $u=\infty$, $t=1/p_j$, with the additional pole in the numerator. This is a deterministic measure inequality for each chosen pair of lifts of one proposed zero curve. No distribution of incident waves or obstacles is used. It applies to continuous singular measures and arbitrarily many branches.

The proof compares the area covered by the difference of the two logarithmic coordinates with the area allowed by a characteristic integral. No local inverse of either projection is required.

## 1. Area at a shared measure

Let $Z,V$ be the global right half-plane coordinates on the parameter disk with real parts given by the Poisson integrals of $\mu,\nu$. Set
$$
    h=(Z+V)/2,\qquad x=(V-Z)/2,\qquad H=\Re h,\qquad
    \tau=(\nu-\mu)/2,\qquad c_*=\frac{d\tau}{d\sigma}.
$$
Suppose $0<c_*<2/3$ on a set of positive $\sigma$ measure. Choose a value $c$ in this interval at a differentiation point of $c_*$ with respect to $\sigma$, where the centered density of $\sigma$ relative to arc length is infinite. This is possible by singularity and differentiation of measures. Given arbitrarily small $\eta>0$, move the disk origin along the corresponding radius by a disk automorphism, so in the new disk
$$
           |\tau-c\sigma|(\partial\mathbb D)\le \eta M,
                        \qquad M=H(0)=\sigma(\partial\mathbb D)>0.           \tag{2}
$$
Indeed the new masses are Poisson integrals at the chosen point. This also holds for the variation since both measures transform by the same positive weight and one-to-one boundary substitution. On small centered intervals the variation is an arbitrarily small fraction of $\sigma$. Integrating these interval bounds against the decreasing radial Poisson kernel gives (2), since the contribution away from the boundary point tends to zero while the denominator diverges.

We use area with weight $G(\zeta)=\log(1/|\zeta|)/(2\pi)$ on the new parameter disk, writing $dA$ for ordinary area. Fix small $\epsilon,\rho>0$ and any nonnegative smooth periodic function $\chi$ of period $2\pi$, bounded by one with positive average. For large $R$ let $E_R$ be the set
$$
 \begin{gathered}
 R\le H\le(1+\rho)R,\qquad \chi(\Im h)>0,\qquad
             |\Re x-cH|\le\epsilon R,\\
                          |\Im Z|+|\Im V|\le 2R^2 .
 \end{gathered}
$$
For sufficiently small fixed $\eta$ we claim
$$
                  \int_{E_R}G |x'|^2\,dA\ge c_0 R M                         \tag{3}
$$
for some $c_0>0$ independent of $R$. We choose $\epsilon<c/2$ and small enough that $c+\epsilon<1$.

For a positive harmonic function $U$ one has
$$
                \int_{U\le B}G |\nabla U|^2\,dA\le B U(0).                 \tag{4}
$$
Use the concave function on the positive half-line with derivative $(1-s/B)^+$ and value zero at zero. Apply the Green formula for circular means to its composition with $U$ and use nonnegativity. One may smooth the second derivative or take the limit from larger $B$. We use the same formula first on disks of radius $r<1$, with weight $\log(r/|\zeta|)/(2\pi)$, then increase $r$ to one.

Choose $\psi\ge0$ smooth, bounded by one and supported in $(1,1+\rho)$ with positive integral. Let $\Phi(0)=0$ and $\Phi'(s)=\int_s^\infty\psi(t/R)\,dt/R$. This concave function is bounded by $C R$. Since $H$ has singular measure its radial limit is zero almost everywhere. The Green formula gives, for $R>M$,
$$
                   \int G\psi(H/R)|h'|^2\,dA= R M\int\psi .                 \tag{5}
$$
The same integral with the extra factor $\chi(\Im h)$ is the average of $\chi$ times (5), up to $O(M/R)$. In fact take a periodic function $q$ with $q''=\chi-\mathrm{avg}(\chi)$ and apply the formula to $\psi(H/R)q(\Im h)$. Its limiting boundary mean and its value at the center vanish. The Laplacian is
$$
    |h'|^2\big(\psi(H/R)q''(\Im h)+R^{-2}\psi''(H/R)q(\Im h)\big).
$$
Use (4) for the error. This step retains a fixed fraction of the area even when only a small interval of phases is used.

Let $D$ be the Poisson integral of $|\tau-c\sigma|$. Then $D\le 2H$, $D(0)\le\eta M$, and $|\Re x-cH|\le D$. Apply the Green formula to $D\Phi(H)$, which is nonnegative. Since $\Phi'$ is bounded and supported on $[0,(1+\rho)R]$ on the positive half-line, (4) and Cauchy–Schwarz give
$$
 \frac1R\int G D\psi(H/R)|h'|^2\,dA
     \le D(0)\Phi(M)+
      C\int_{H\le(1+\rho)R}G|\nabla D|\,|h'|\,dA
     \le C R M\sqrt{\eta}.
$$
Here (4) for $D$ is used up to $2(1+\rho)R$. The weighted area in (5) lost by deleting $D>\epsilon R$ is thus at most $C R M \sqrt\eta/\epsilon$. Also
$$
            \int_{H\le(1+\rho)R}G |x'-c h'|^2\,dA\le C R M\eta             \tag{6}
$$
by applying (4) to the Poisson integrals of the positive and negative parts of $\tau-c\sigma$. Each is at most $2H$.

Delete the points where $|x'-c h'|>\epsilon_1 |h'|$, with $\epsilon_1<\min(c,1-c)/2$. By (6) this costs at most $C R M\eta/\epsilon_1^2$ in (5). On the remaining set $|x'|,|Z'|,|V'|$ are all bounded below by positive constants times $|h'|$. We may also delete $|\Im Z|>R^2$ or $|\Im V|>R^2$ at a cost $O(M)$ there. For example the area formula with multiplicities and Jensen's inequality give
$$
 \int_{\Re Z\le C R,\ |\Im Z|>R^2}G |Z'|^2\,dA
 \le \frac1{2\pi}\int_{0<\Re w\le C R,\ |\Im w|>R^2}
                     \log\left|\frac{w+\overline{Z(0)}}{w-Z(0)}\right|dA(w)
       \le C' M.
$$
Indeed apply disk Jensen to the half-plane automorphism taking $w$ to zero. The last integrand is at most $C M\Re w/|\Im w|^2$ for sufficiently large $R$ with fixed origin. The area formula used here also follows by ordinary changes of variables on countably many injective charts off the discrete critical set. Choose $\eta$ sufficiently small relative to the fixed positive fraction in (5). The remaining area proves (3).

## 2. The angular integral on this area

Choose
$$
                  c<a<b<2/3,\qquad c(1+\rho)+\epsilon<a .
$$
We may make $\epsilon,\rho$ smaller first. On $E_R$ we have $\Re Z,\Re V\ge (1-a)R$ so the values lie in the two specified end charts. By simplicity of the poles and fixed logarithmic determinations, with $\lambda=k^2/4$ write
$$
 T=2\sqrt{-\lambda XY}=e^{h_1},\quad s=T/(2X)=e^{x_1},\qquad
 h_1=h+\gamma_1+O(e^{-(1-a)R}),\quad x_1=x+\gamma_2+O(e^{-(1-a)R}),                 \tag{7}
$$
where $\gamma_1,\gamma_2$ here are fixed complex offsets. Thus $sX=-\lambda Y/s=T/2$. Take $\chi$ in Section 1 supported where $\Im(h+\gamma_1)$ is within $1/20$ of a multiple of $2\pi$. Then $K=|T|\ge c_1 e^R$, $|\arg T|\le1/10$ with the small argument, and
$$
         c_2 R\le\Re x\le a R,\qquad |\Im x|+|\Im h|\le 4 R^2              \tag{8}
$$
for some $c_2>0$.

The horizontal trace contains $e^{\alpha X}$ and the vertical one is small, on the chosen ends, with $\alpha=ik\bar d/2$ for one incident direction $d$. For a fixed small $\theta_0>0$ the zero identity requires
$$
     I=\sqrt{\frac{T}{2\pi}}\int_{-\theta_0}^{\theta_0}
          e^{-T(1-\cos\theta)} {\cal A}(x_1+i\theta)\,d\theta
                            =O(e^{-c_3 K}).                               \tag{9}
$$
Here $\mathcal A$ is one of at most polynomially many amplitudes in $R$. For each, $\mathcal B(w)=(e^w-\alpha)\mathcal A(w)$ is entire with uniform bounds
$$
    \log^+|\mathcal B(w)|\le C(1+R^2+e^{|\Re w|}+|\Im w|),
              \qquad \mathcal B(w)=\alpha\quad(e^w=\alpha).                 \tag{10}
$$
These are the angular formula and amplitude (10) of the [unequal-rate proof](two-growing-coordinates-unequal-rates.md). To check uniformity, the terminal rays in its two Laplace integrals require integer adjustments of size $O(1+R^2)$ by (7)–(8). There are only polynomially many pairs of such integers. The compact history and ray bounds cost their absolute values additively in log modulus. The full incident trace integral has value $\alpha/(e^w-\alpha)$ on every adjustment. In the truncation of the circle to (9) the logarithmic costs apart from the kernel are bounded by
$$
        C(1+R^2+|s|+|X|+\sqrt{|Y|})=o(K)
$$
uniformly, since $|X|=K/(2|s|)$ and $|Y|=K|s|/(2\lambda)$. This proves the assertions at individual points without choosing any branch of the zero curve.

## 3. The exceptional area for the amplitude

Put $D_0=e^{bR}$ and $w=x+\gamma_2$. We will show that (9) requires $w$ to lie in a set of area at most
$$
                           C(1+R)^m e^{-(b-a)R}                            \tag{11}
$$
for a fixed finite $m$. All area here is ordinary planar area in the $w$ plane.

For any amplitude in (10) choose $w_0$ with $e^{w_0}=\alpha$ nearest to $w$ in imaginary part. There are only polynomially many possible centers in view of (8). On disks centered there of radius $aR+C_4+2$, the log upper bound in (10) is $C_5 e^{aR}$, and $\mathcal B(w_0)=\alpha\ne0$. Choose $C_4$ so $|w-w_0|\le aR+C_4-5$. By the disk Jensen formula the number of zeros in the disk of radius $aR+C_4+1$ is at most $C_6 R e^{aR}$, counting multiplicity.

Choose a radius $l$ between $aR+C_4$ and $aR+C_4+1$ avoiding zeros on its circle. In that disk factor $\mathcal B$ into the finite disk Blaschke factors of its zeros $w_j$ there and a zero-free factor. The latter has log modulus bounded above by $C_5 e^{aR}$ and at the center bounded below by $\log|\alpha|$. Harnack's inequality for the deficit from the upper bound and the interior derivative estimates for harmonic functions show that its log modulus in absolute value and first two derivatives of its holomorphic logarithm are bounded by $C R^{m_1}e^{aR}$ at distance at least two from the circle. The logarithmic derivatives of the denominators of the Blaschke factors have this bound in sum as well, since their zeros are outside the disk and we know the number of factors.

Delete for this amplitude and center those $w$ in its disk with
$$
                       \sum_j\min(D_0,|w-w_j|^{-2})\ge D_0/100 .           \tag{12}
$$
The integral of each summand over the disk is at most $C(1+\log D_0+\log l)$ by radial integration. Summing and using the measure inequality for the superlevel set proves (11), even after taking the union for all admissible amplitudes and centers.

At a remaining point every $|w-w_j|\ge 10/\sqrt{D_0}$ and the sum of their inverse squares is at most $D_0/100$. By (7) we have $|x_1-w|=o(D_0^{-1/2})$, because $1-a>b/2$. Hence the same bounds up to fixed factors hold near $x_1$ on the disk of radius $2/\sqrt{D_0}$. In particular $\mathcal A$ is nonzero there. We record the estimates for a holomorphic logarithm $P$ of $\mathcal A$ there:
$$
      |P'|+|P''|\le C D_0,\qquad \log|\mathcal A(x_1)|\ge -C D_0 .           \tag{13}
$$
For the first derivative of the zero factors use Cauchy–Schwarz to bound the sum of inverse distances by the square root of the product of the zero count and the sum of inverse squares. For the second derivative use the latter sum directly. The lower bound follows since each Blaschke factor at $x_1$ has modulus at least $c/(l\sqrt{D_0})$ and the log of the zero-free factor was bounded above and below. Division by $e^{x_1}-\alpha$ has log cost $O(R)$ by (8) and bounded logarithmic derivatives. Polynomial factors times $e^{aR}$ are absorbed by $D_0$.

For real $|\theta|\le\theta_0$ we also have
$$
        |\mathcal A(x_1+i\theta)/\mathcal A(x_1)|
                                      \le \exp(C D_0|\theta|).             \tag{14}
$$
Indeed each numerator $w-w_j$ in the product changes in ratio by at most $1+|\theta|/|x_1-w_j|$ in modulus. The other factors have logarithmic derivative bounds on the entire interval. This argument works even if a zero lies on the interval.

## 4. Moving the point of stationary phase

Let $d_0=D_0^{-1/2}$. The decisive inequality is
$$
                     D_0^{3/2}=o(K)                                       \tag{15}
$$
by $b<2/3$. For $d_0\le|\theta|\le\theta_0$, (14) and (15) bound the integral in (9), after division by $\mathcal A(x_1)$, by $O(e^{-c_4 K d_0^2})$ including the normalization. On $|\theta|<2d_0$ set
$$
              F(\theta)=-T(1-\cos\theta)+P(x_1+i\theta)-P(x_1).
$$
There is a critical point $\theta_c$ with $|\theta_c|\le C D_0/K=o(d_0)$ by Rouché applied to $-T\sin\theta+iP'(x_1+i\theta)$ on a circle of radius a sufficiently large multiple of $D_0/K$. By (13),
$$
        |F(\theta_c)|\le C D_0^2/K=o(K d_0^2),\qquad
        F''(\theta)=-T+o(K)
$$
uniformly in the disk. The little-oh in the first estimate uses (15) squared.

Translate the integration segment $[-d_0,d_0]$ by $\theta_c$, joining corresponding ends. On the connectors $\Re F\le-c_5 K d_0^2$ by the small displacement, $\Re T\ge c_6 K$ and $D_0 d_0=o(K d_0^2)$. Along the translated segment write $\theta=\theta_c+t$ with $t$ real. The second derivative estimate gives
$$
       F(\theta_c+t)-F(\theta_c)=-Tt^2/2+o(K)t^2 .
$$
After scaling by $\sqrt K$, the Gaussian integral gives
$$
                   I=\mathcal A(x_1)e^{F(\theta_c)}(1+o(1)).
$$
Indeed the rescaled integrands are dominated by $e^{-c_7 Kt^2}$ in the unscaled variable and the complex Gaussian normalization is uniform for $|\arg T|\le1/10$. Both connectors and omitted tails are negligible even after division by $e^{F(\theta_c)}$. By (13) and (15) the log modulus is bounded below by $-o(K)$, contradicting (9). This establishes the exceptional-area claim.

## 5. Comparison

Return to the holomorphic function $w=x+\gamma_2$ on the whole parameter disk. For target values $y$ in (11) satisfying (8) after translation, the sum of $G$ over $w^{-1}(y)$ with multiplicity is $O(\log(2+R))$. Indeed disk Jensen applied to $w-y$ bounds $2\pi$ times this sum by
$$
                \sup_{0<r<1}\left\langle\log^+|w-y|\right\rangle_r
                                             -\log|w(0)-y| .
$$
Here the last term is nonpositive for large $R$ by the lower bound in (8). The means are at most $C+\log(2+|y|)$ since $w$ is an affine combination of $Z,V$ and the positive harmonic functions $\log|1+Z|,\log|1+V|$ have constant means. In particular no uniform bound on the number of preimages is needed.

By change of variables with multiplicities, (11) gives
$$
              \int_{E_R}G |x'|^2\,dA\le C(1+R)^m e^{-(b-a)R}\log(2+R),
$$
contrary to (3). Hence $0<c_*<2/3$ is impossible on a set of positive $\sigma$ measure. By the paired cusp inequality the shared part has $\nu$ density at least the $\mu$ density. Since the ratio there is $(1+c_*)/(1-c_*)$, this proves (1).

**What worked.** Concentrating the boundary measures at one differentiation point gives an area lower bound with no requirement on sheets. A small complex translation of the Gaussian integral allows a logarithmic derivative much larger than the inverse Gaussian width. The pole supplies a uniform zero count even when the integration paths wind.

**Where this stops.** The area lower bound uses $c>0$ and therefore gives no information at equal densities. The displacement $D_0/K$ has to be smaller than the guaranteed zero-free radius $D_0^{-1/2}$, which requires $b<2/3$. Thus the proof does not exclude the ratio five or larger.

[Checks](check_paired_rates.py) test the area normalizations, the displaced Gaussian and the endpoint of the exponent inequality.
