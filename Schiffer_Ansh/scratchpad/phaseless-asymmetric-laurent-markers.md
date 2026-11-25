# One low-frequency phaseless column for asymmetric planar Laurent ovals

Fix a plane wave $e^{ikd\cdot x}$ with $|d|=1$. Identify planar vectors with complex numbers. The candidates are sound-soft, simply connected analytic solids, with exterior conformal map

\[
 g(t)=a t+\sum_{m\in I}c_m t^{-m},\qquad a>0,\quad |t|\ge1.
\]

A constant term is an unobservable translation and can be arbitrary. Work on any fixed compact subset of the finite coefficient domain where $g$ is univalent with nonvanishing boundary derivative. On such a class the conclusions below hold at **every sufficiently small fixed positive** $k$, uniformly in $d$. Only ordinary magnitudes of the single far-field column are measured. The smallness threshold can depend on the compact class.

## 1. Physical charge through the first radiation correction

Set $L=\log(2/k)-\gamma$ in fixed length units and write $\rho=|dt|/(2\pi)$ on the unit circle. This uniform probability pushes forward to the true logarithmic equilibrium probability: by exterior uniformization $G(g(t))=\log|t|$, and the exterior capacity is $a$. Pull back the physical layer charge $\sigma_k=\partial_\nu U\,dS$. Its total mass is $Q=\int\sigma_k$. Then

\[
 \frac{\sigma_k}{Q}
 =\rho+k[i(L-\log a)-\pi/2]\,\chi_d\rho
       + O_{C^1(\mathrm{parameters});H^{-1/2}}(k^2(1+L)^C),
 \qquad \chi_d(t)=a(\bar d\,t+d/t).
 \tag{1}
\]

Here and below $C$ may be any fixed sufficiently large exponent. To derive this use $S_k\sigma_k=e^{ikd\cdot g}$ and the planar outgoing kernel $(i/4)H_0^{(1)}(k|x-y|)$. The pulled-back layer is the static kernel $-\log|g(t)-g(u)|/(2\pi)$ plus the constant $(L+i\pi/2)/(2\pi)$ and a remainder $O(k^2(1+L))$ from $H^{-1/2}$ to $H^{1/2}$, also after a coefficient derivative. This follows by the Bessel power series: the variable singular part of the remainder is $O(k^2|x-y|^2\log|x-y|)$ and differentiating the smooth conformal coefficients preserves its order. The static operator $S$ sends $\rho$ to the constant $-\log a/(2\pi)$. By symmetry it sends zero-mass charges to traces with zero $\rho$-mean. It is an isomorphism on these subspaces, including at $a=1$, by interior/exterior Dirichlet solvability with finite-energy decaying potential and the conormal jump. Its inverse norm and first parameter derivatives are bounded on the compact chart neighborhoods. Thus the leading split inverse has a bounded zero-mode-free block and constant block $2\pi/(L-\log a+i\pi/2)$.

The incident expansion is $1+ik\,d\cdot g+O(k^2)$ with mean-zero linear term. The zero-mass solution of $S\tau=d\cdot g$ is $\tau=2\pi\chi_d\rho$. Indeed the harmonic total field for the uniform linear incident potential equals $\Re(a\bar d\,t-a d/t)$ outside and vanishes at $|t|=1$. Its radial derivative there is $\chi_d$. Dividing by the physical boundary metric and multiplying back by physical arclength gives exactly $\chi_d|dt|$. The corresponding decaying correction and interior linear-potential jump prove the layer identity. Therefore

\[
 Q=\frac{2\pi}{L-\log a+i\pi/2}(1+O_{C^1}(k^2(1+L)^C)),\qquad
 \sigma_k=Q\rho+ik\tau+O_{C^1}(k^2(1+L)^C).
\]

The block estimates after differentiation and division yield (1). The coefficient $-\pi/2$ in the real correction is essential. Keeping only the shape-uniform $O(kL)$ charge error loses this physical information.

Write $F=-\gamma_k Q\,\mathcal P_k(\omega)$, where $\gamma_k$ is the known free far-field factor and $\mathcal P_k(\omega)=\int e^{-ik\omega\cdot g}\sigma_k/Q$. The amplitude never vanishes for these small frequencies. One calibrated log-magnitude yields a processed statistic converging to $\log a$ in $C^1$:

\[
  L\left[\log(|F(\omega)|/|\gamma_k|)-\log(2\pi/L)\right]
     =\log a+O_{C^1}(L^{-1}+k(1+L)^C).
\]

All angular smoothness estimates here use coefficients on fixed bounded chart neighborhoods. Absolute gain is required for this scale coordinate.

## 2. What an even logarithmic harmonic measures

Use $\omega=e^{i\theta}$ and convention $[f]_{-r}=(2\pi)^{-1}\int e^{ir\theta} f(\theta)d\theta$. The complex holomorphic cumulant of $Z=g(t)$ is

\[
  \kappa_r=r![s^r]\log M(s),\qquad M(s)=\int e^{s g(t)}\rho.
\]

For even $r\ge2$, put $H_r=[\log|F|]_{-r}\,r!(-ik/2)^{-r}$. The true phaseless data satisfy

\[
 H_r=\kappa_r-\tfrac{\pi k}{2}\,\kappa'_r[\chi_d\rho]
          +O_{C^1}(k^2(1+L)^C),\qquad
 \kappa'_r[\chi_d\rho]=r![s^r]\frac{\int \chi_d e^{s g}\rho}{M(s)}.
 \tag{2}
\]

For the proof expand $\log\int\exp[-ik(e^{-i\theta}Z+e^{i\theta}\bar Z)/2]\,\sigma_k/Q$. Use a separate scalar variable for the receiver factor while holding the measure at physical $k$. The logarithm exists in a uniform complex disk about zero, including a parameter derivative, since the normalized measure acts boundedly on these smooth tests and has mass one. A receiver Taylor term of degree $j$ has angular orders at most $j$ of the same parity. At $j=r$, the most negative angular order uses only $Z$ factors. Taking the real part of the log also introduces the conjugate of the positive-order coefficient; for even $r$ the two Fourier signs have the same real prefactor $(-i)^r$. For a real measure perturbation the two cumulants therefore coincide after conjugation, while a purely imaginary measure perturbation cancels to first order. Applying (1) proves (2); the quadratic cumulant remainder is $O(k^2(1+L)^C)$. The next receiver Taylor degree with this angular order is $r+2$.

Only point readings are needed. For even $r\le R$ with $R$ even, evaluate the logarithmic magnitudes on $N=2R+1$ equispaced receivers and replace each integral by its discrete Fourier coefficient. The first alias has absolute order at least $N-r\ge r+2$ for $r<R$. For $r=R$ the one earlier alias has opposite angular order $R+1$, which is odd. Its real logarithmic coefficient at its first possible receiver Taylor degree vanishes for every real probability measure, since $\log|\int e^{-ik\omega\cdot y}d\rho|$ is even under $\omega\mapsto-\omega$. By (1) the normalized physical charge differs from this probability by $O_{C^1}(k(1+L)^C)$. Hence this alias also costs only $O_{C^1}(k^{R+2}(1+L)^C)$. Uniform Taylor bounds control all later orders. Small arcs can instead be used by fixed trigonometric polynomial interpolation of degree $R+1$ on $2R+3$ distinct points; the full-circle grid gives simpler constants.

## 3. No known marker for odd-fold ovals

Fix any odd $q\ge3$. Let $I$ be an arbitrary finite set of indices $m=jq-1$, $j\ge1$, and allow **all corresponding complex coefficients and the scale** to be unknown. These graphs obey $g(e^{2\pi i/q}t)=e^{2\pi i/q}g(t)$. The family includes shapes without central symmetry, and no boundary feature is supplied as a reference. Put $R=\max_{m\in I}\{m+1\ \text{if $m$ is odd},\ m\ \text{if $m$ is even}\}$. The $2R+1$ prescribed magnitudes determine all these parameters, up to the unavoidable translation, on every compact admissible class.

For odd $m$ use the leading even harmonic $H_{m+1}$. In the ordinary moment $\int Z^r\rho$ the contour condition says that each monomial has weighted degree $r$ on giving $u_j=a^j c_j$ weight $j+1$. At $r=m+1$ the linear term is $(m+1) a^m c_m$. The lower cumulant terms cannot contain this variable. All other terms depend on smaller indices. For even $m$ use $r=m$. Rotation forces $\kappa_m=0$ on the whole class. Therefore $-2H_m/(\pi k)$ measures the limit $\kappa'_m[\chi_d\rho]$ with $o_{C^1}(1)$ error. In $\int \chi_d Z^m\rho$ the term with $t$ uses weighted degree $m+1$, and the one with $t^{-1}$ uses weight $m-1$; the latter vanishes by rotation since $m-1\equiv-2\bmod q$. Only the first can involve $c_m$, giving linear coefficient $m a^m\bar d\,c_m$. Positive-degree coefficients of the denominator in (2) combine with lower numerator coefficients and use strictly smaller indices. All these chosen angular orders are distinct: the first ones are $0\bmod q$, the second ones $-1\bmod q$.

Consequently the static limit of the processed measurement is triangular with everywhere nonzero diagonal on the compact class, and has a smooth explicit recursive inverse. Compactness gives a uniform lower Lipschitz bound for its secants: near each diagonal point use the injective derivative on a small convex chart, and off the diagonal use compactness and injectivity. Uniform $C^1$ convergence gives the same result for the exact positive-frequency map. This argument needs only local smooth extension near the compact parameter set, not convexity of the whole univalence domain. The constants are uniform in incident direction by $|d|=1$ and compactness. Poor conditioning of divisions by $k^r$ or $k^{r+1}$ is explicit in the processed coordinates.

For example $g(t)=a t+c_2 t^{-2}$ already gives

\[
 [\log|F|]_{-2}=\frac{\pi}{8}k^3 a^2 c_2\bar d
                   +O_{C^1}(k^4(1+L)^C).
\]

**Five ordinary magnitudes** suffice globally on a chosen compact admissible class, including $c_2=0$, every orientation and both $c_2$ and $-c_2$. Indeed $\int Z^2\rho=0$ and $\int Z^2\chi_d\rho=2a^2 c_2\bar d$. The two inverse signs that would remain if only equilibrium autocorrelation were measured are physically distinguished by the outgoing logarithmic monopole.

### Arbitrarily many unknown asymmetric coefficients with no marker or geometric symmetry

Choose an odd integer $B\ge3$ and allow **any set of odd weights $w=m+1$ in $B\le w<2B$**, all their complex coefficients freely varying, with unknown $a$ and no other terms. Write $R=\max m$. At every selected even $r=m$, $\kappa_r$ vanishes identically throughout this class: a single allowed weight is odd and the sum of two is at least $2B$. Thus every $-2H_m/(\pi k)$ tends in $C^1$ to $\kappa'_m[\chi_d\rho]$. Its numerator at order $m$ only uses weights $m+1$ from the $\bar d\,t$ factor and $m-1$ from the $d/t$ factor. The coefficient of the new $c_m$ is again $m a^m\bar d$, and all other numerator and denominator terms depend only on smaller indices. This proves global triangular inversion on every compact admissible class with $2R+1$ ordinary magnitudes. Taking $B$ larger admits arbitrarily many fully unknown parameters. No reference shape coefficient or physical reference outside the same wall is present. Two relatively prime allowed weights with generic relative coefficient phases eliminate all nontrivial rotations and mirrors, so the proof imposes no nontrivial group invariance.

The first such asymmetric example is $g=a t+c_2/t^2+c_4/t^4$, with all five real coordinates unknown. The direct limits are

\[
 \kappa'_2[\chi_d\rho]=2a^2\bar d c_2,\qquad
 \kappa'_4[\chi_d\rho]=4a^4(\bar d c_4-2d c_2).
\]

Indeed $\int \chi_d Z\,d\rho=a^2d$, $\int Z^3d\rho=3a^2c_2$, and the fourth cumulant derivative includes $-4(\int\chi_d Z)(\int Z^3)$ in addition to $\int\chi_d Z^4$. Accordingly

\[
  [\log|F|]_{-4}=-\pi k^5a^4(\bar d c_4-2d c_2)/192
                         +O_{C^1}(k^6(1+L)^C).
\]

Nine magnitudes suffice, and the translation is arbitrary. Most shapes in this model have no Euclidean symmetry, since the two weights are $3,5$ and the relative phases can violate every common mirror-axis condition. The conclusion remains valid at a vanishing parameter, including the circle. Univalence is explicit on the convenient full-dimensional domain $2|c_2|+4|c_4|<a$ by the exterior difference quotient; larger compact univalent classes obey the same theorem.

## 4. Fixed marker and charts with no symmetry condition

Allow a known nonzero coefficient of odd weight $w_0=m_0+1\ge3$ and assume it is the smallest odd weight allowed in the Laurent map. Assign effective degree $h$ to an unknown even weight $h$, and $w+w_0$ to an unknown odd weight $w>w_0$. If these degrees are distinct, the **leading even cumulants alone** determine the entire chart globally on any compact admissible set. Indeed at even degree $h$ the new even-weight variable has nonzero coefficient $h$. At even degree $r=w+w_0$ the first appearance of the odd-weight variable is linear, with coefficient

\[
 [r(r-1)-\tbinom{r}{w}w w_0]u_{m_0},
 \qquad u_{m_0}=a^{m_0}c_{m_0}\ne0 .
\]

The first term is the weighted raw moment coefficient from two negative Laurent factors. The only subtracted partition uses the separate two first linear moments. Since $\binom{r}{w}w w_0=r(r-1)\binom{r-2}{w-1}$ and $w,w_0\ge2$, the coefficient is nonzero. All remaining terms use smaller effective degrees: every term containing an odd-weight variable requires odd total weight from the other factors, at least $w_0$. Nonzero known even-weight variables can be incorporated throughout. Triangular inversion and (2) prove fixed positive-frequency recovery with $2R+1$ directions, $R$ the maximum effective degree.

For instance take known $c_2=b\ne0$, and unknown $c_1,c_3,c_5,c_4,c_6,\dots,c_{2P}$ and scale. The shape model admits arbitrarily many independent asymmetric complex coefficients, and its generic members have no nontrivial Euclidean symmetry. With nonzero $c_2,c_4$, any rotation preserving the shape must preserve both weights 3 and 5 after centering, hence is trivial. A mirror would require one common axis aligning the phases of all coefficients in their respective weights; arbitrary relative phases need not satisfy this. Unlike adding an external reference scatterer, the marker here is a coefficient of the same single analytic wall.

An alternative with three consecutive unknown complex modes allows the known marker to have *larger* odd weight. Put $c_4=b\ne0$ and allow precisely $c_1,c_2,c_3$ and $a$ to vary. Then $\kappa_2=2u_1$, $\kappa_4=4u_3-6u_1^2$, $\kappa_6=P_6(u_1,u_3)-75u_2^2$, and $\kappa_8=P_8(u_1,u_3)+C u_1u_2^2-784u_2u_4$, where $P_6,P_8,C$ are computed at once by the power series of $\log M$. Weighted degree excludes other terms, and the mixed coefficient at weights 3 and 5 is $56-56\cdot15=-784$. Thus the polynomial triangular inverse first obtains $u_2^2$, then $u_2$ by division by known nonzero $u_4=a^4 b$, also at $u_2=0$. Seventeen magnitudes suffice on any compact admissible class.

## 5. A local chart of every prescribed Laurent bandwidth

For $M\ge1$ fix an even $P>M$, and take base $a t+b t^{-P}$ with fixed $b\ne0$ and $P|b|<a$. Allow all $c_m$, $1\le m\le M$, and $a$ to vary wherever the univalence persists. At the base the linear derivative of $\log M(s)$ in $c_m$ equals

\[
 a^m s^{m+1}
 \frac{\sum_{j\ge0} z^j/((m+Pj)!j!)}
      {\sum_{j\ge0} z^j/((Pj)!j!)},\qquad z=a^P b\,s^{P+1}.
\]

Its first even degree is $m+1$ for odd $m$, with nonzero coefficient. For even $m$ it is $m+P+2$, with nonzero coefficient proportional to $[(m+P)!^{-1}-(m!P!)^{-1}]b$. Since $P>M$, these first degrees are all distinct. The limit cumulant Jacobian is lower triangular after ordering by them; capacity adds the scale coordinate. Therefore all $2M+1$ real shape parameters are locally determined, with a uniform lower Lipschitz bound on a compact neighborhood for sufficiently small fixed $k$. This local chart allows consecutive modes of both parities. It does not impose an unknown second obstacle or an extra experiment.

**What worked.** Highest angular Fourier orders isolate individual holomorphic cumulants without measuring phase. The universal real part of the first outgoing planar charge correction detects the missing inversion-odd coefficients on odd-fold shapes, while a known internal Laurent marker gives a separate globally triangular reconstruction on classes with no symmetry restriction. **What failed.** The limiting equilibrium autocorrelation alone is invariant if all odd-weight coefficients change sign. A uniformly small error on individual measured amplitudes would not rule out aliases between close shapes; the differentiated logarithmic layer expansion and near-diagonal argument are needed.

## Every consecutive Fourier mode near an unmarked circle

Fix $M\ge1$ and a radius $a_0>0$. Allow the **entire** model $g=a t+\sum_{m=1}^M c_m t^{-m}$, with all $2M$ real Fourier coefficients free and unknown $a$. For every sufficiently small prescribed $k>0$, one incident plane and **$2M+1$ equispaced ordinary magnitudes** give a locally bi-Lipschitz inverse on a coefficient ball of radius $c k$ about $(a_0,0,\ldots,0)$. This is the real parameter dimension and hence the minimum possible number of continuous real readings on an open chart. The uniform constant in this radius may depend on $M,a_0$ and length units. The chart involves no marked mode, symmetry assumption, or holes in its Fourier spectrum. The conditioning deteriorates as $k\downarrow0$. We first keep two spare points to derive the expansions and then remove them.

Write $\mu=\sigma_k/Q$, $C_a=L-\log a$, and $J(s)=\int\chi_d e^{sZ}\rho/M(s)$. The imaginary estimate needed here is more precise than (1):

\[
   \Im\mu=k C_a\chi_d\rho+O_{C^2}(k^2+k^3(1+L)^C).
   \tag{3}
\]

Indeed split the residual of $S_k$ beyond its static and constant blocks as $R_R+iR_I$ on real densities. The imaginary kernel is the regular Bessel function $J_0(k|x-y|)/4$ minus its constant, hence $\|R_I\|=O(k^2)$, whereas $\|R_R\|=O(k^2(1+L))$. The same estimates hold through two parameter derivatives on a fixed compact chart neighborhood. Take imaginary parts of the zero-mean projection of
$S\mu+R_R\mu+iR_I\mu=e^{ikd\cdot g}/Q+\mathrm{constant}$. The real and imaginary parts of $1/Q$ are $C_a/(2\pi)+O(k^2(1+L)^C)$ and $1/4+O(k^2(1+L)^C)$, respectively. The nonconstant real incident trace is $O(k^2)$ and its imaginary part is $k d\cdot g+O(k^3)$. Equation (1) controls the terms $R_R\Im\mu$ and $R_I\Re\mu$ at the required orders. The real static inverse on mean-zero functions now gives (3). The previous estimates extend through any fixed finite parameter order by differentiating the split inverse on the compact smooth finite-dimensional neighborhoods.

For an odd $r\le M$ normalize the $-r$ discrete log-amplitude coefficient by multiplying by $r!(-ik/2)^{-r}/(ik C_a)$. The resulting complex output has expansion

\[
 O_r = r![s^r]\left[J(s)+\tfrac{\pi k}{2}J(s)^2\right]
                  + o_{C^2}(k).
 \tag{4}
\]

For odd $r$ the real log at receiver Taylor degree $r$ gives half the *difference* of the $Z$-cumulants for $\mu,\bar\mu$. Apply (1), (3) in this difference. Its principal part is $ikC_a D\kappa[\chi_d\rho]$. The real perturbation $-\pi k\chi_d\rho/2$ yields the mixed correction $-i(\pi/2) k^2 C_a D^2\kappa[\chi_d\rho,\chi_d\rho]$, and $D^2\kappa=-r![s^r]J(s)^2$. The remaining imaginary second-order error is $O(k^2+k^3(1+L)^C)$, hence, after dividing by $k C_a$, it is $o(k)$. At the next receiver Taylor order $r+2$ the odd harmonic again needs an imaginary measure perturbation, giving $O(k^{r+3}(1+L)^C)$ before normalization. An ordinary remainder of degree $r+3$ also suffices. With $2M+3$ points the earliest possible alias has absolute order at least $r+3$, so the same estimate holds for the discrete harmonics.

To implement the denominator without knowing $a$, use any of the same radii-independent receiver values to form

\[
  \widehat{\log a}=L-\sqrt{
       (2\pi|\gamma_k|/|F(\omega)|)^2-\pi^2/4}
   =\log a+O_{C^2}(k^2(1+L)^C).
\]

The square root is positive. The centered map has $\int Z\rho=0$, hence the modulus of its normalized receiver integral is $1+O_{C^2}(k^2(1+L)^C)$ by (1) and its receiver Taylor expansion. The mass formula of §1 proves the displayed sharper error. Replacing $C_a$ by $L-\widehat{\log a}$ changes (4) by $o_{C^2}(k)$.

Use this scale reading together with $O_r$ for the odd $r\le M$ and $H_r$ of (2) for the even $r\le M$. At the disk $M(s)=1$, $J(s)=a^2 d s$. At this base the derivative of $\kappa_r$ with respect to a complex coefficient $c_h$ is $r a^{r-1}$ for $h=r-1$ and zero otherwise. The derivative of $J$ in $c_h$ begins at degree $h$, with coefficient $a^h\bar d/(h-1)!$; its only other possible term is at degree $h+2$, since differentiating the numerator introduces $t$ or $t^{-1}$ and differentiating the denominator multiplies its first variation of degree $h+1$ by the linear $J$. All these parameter derivatives are holomorphic in the complex $c_h$ in their indicated leading coefficient polynomials.

In the real physical Jacobian **divide the columns for each even $c_h$ by $k$**, leaving all odd columns and the scale column unchanged. In an odd row $r$ the order-one odd diagonal is $r a^r\bar d$ from (4), with other order-one odd terms at smaller indices. Even-column limits in this row come from $D(J^2)=2J\,DJ$ and can only have $h\le r-1$. In an even row $r$ the unscaled static contribution is at $h=r-1$, and the scaled even diagonal is $-(\pi/2)r a^r\bar d$ by (2), with other even terms only below this index. The scale row has limiting derivative $1/a$ and all its scaled shape derivatives tend to zero. Ordering by $a,c_1,c_2,\ldots,c_M$ therefore gives a limiting lower triangular matrix with invertible real diagonal blocks. Compactness in $d$ gives a uniform lower singular bound, hence the *unscaled* derivative at the disk is bounded below by $c k$. Equations (2),(4) and the sharpened scale estimate give a uniform ordinary second-derivative bound for the processed positive-frequency map. On the radius-$c'k$ ball its derivative differs from the disk derivative by at most half this lower bound for sufficiently small $c'$, giving the local lower Lipschitz inequality by integrating along each chord. Raw amplitude readings give the same exact uniqueness because all processing uses known constants and the measured scale statistic.

**What worked.** The odd angular intensity harmonics supply independent rows for the ordinary static modes. They leave the radiative correction in each even harmonic free to measure the next missing asymmetry. **What failed.** The coarse $O(k^2(1+L)^C)$ complex error in (1) alone is too large in the odd rows after division by $k C_a$. Separating the second-order imaginary error and retaining the mixed cumulant correction in (4) resolve this. This local full-bandwidth result by itself does not give a frequency-independent chart radius.

To use exactly $2M+1$ equispaced angles, the only additional alias below order $r+3$ is the $+(M+1)$ receiver harmonic when $r=M$. (For $r=M-1$ the first alias is $M+2=r+3$.) When $M$ is even, the odd $M+1$ contributes only $O_{C^2}(k^2(1+L)^C)$ in the terminal normalized even row by §2. When $M$ is odd, its contribution to the terminal normalized odd row is a fixed complex prefactor times $\bar\kappa_{M+1}/C_a$, with error $O_{C^2}(k/C_a)=o_{C^2}(k)$ from (2), including the Taylor tail after the additional factor $1/C_a$. Indeed a degree $M+2$ receiver error on this even alias does not occur by parity. The further aliases have absolute order at least $M+3$. At the disk the only nonzero shape derivative of $\kappa_{M+1}$ is in $c_M$, an odd-index unscaled column; the scaled even derivatives of this extra term vanish exactly. Its unscaled derivative tends to zero and its second derivatives stay bounded. Thus the lower triangular limit and the same radius hold for the minimal counts, including $M=1$.

### Global identification on the entire first five consecutive modes

For **each $1\le M\le5$** the same $2M+1$ equispaced ordinary magnitudes identify the full chart $a t+\sum_{m=1}^M c_m t^{-m}$ on **every compact subset of the regular univalence domain**, at all sufficiently small positive $k$. The coefficients are entirely free and unmarked, the class admits genuinely nonsymmetric walls, and the neighborhood need not shrink with frequency. For $M\ge2$ the five-parameter model with both $c_1,c_2$ already supplies a generic nonsymmetric wall. The $M=5$ case permits all eleven real shape coordinates. The constant term remains invisible by translation invariance.

Here is a recursive construction of statistics converging to the coordinates in $C^1$, with extra accuracy where needed. Replace $a$ everywhere by its sharpened measurement above; this costs $o_{C^1}(k)$ in every bounded coefficient polynomial. Write $J_r=r![s^r]J$ and $V_r=r![s^r]J^2$.

* The first odd output is $O_1=a^2d+a\bar d c_1+o_{C^1}(k)$ for $M\ge2$, since $J(0)=0$. It therefore gives $\hat c_1=c_1+o_{C^1}(k)$. If $M=1$ its additional terminal alias is $o_{C^1}(1)$, already enough.
* Now $H_2=2a c_1-(\pi k/2)2a^2\bar d c_2+o_{C^1}(k)$. Subtract the known-accuracy $2\hat a\hat c_1$ and divide by $k$ to recover $\hat c_2=c_2+o_{C^1}(1)$. In particular the minimal five point readings suffice on this full five-real-dimensional family, including at $c_1c_2=0$.
* $J_3$ is a known polynomial in $a,c_1,c_3$ with new coefficient $3a^3\bar d$. Indeed its coefficient weights are 4 and 2, and a monomial containing the odd weight 3 cannot occur. $V_3$ involves only $a,c_1,c_2$: in $J^2$ the factors have positive receiver degrees and degree at most two here. Hence subtract $(\pi k/2)V_3(\hat a,\hat c_1,\hat c_2)$ from $O_3$ and solve its triangular polynomial for $c_3$. When $M\ge4$ there is no terminal alias and the result has error $o_{C^1}(k)$, by the first two estimates and (4). For $M=3$ only $o_{C^1}(1)$ is needed and is retained also by its terminal alias.
* The static $\kappa_4=4a^3 c_3-6a^2c_1^2$ is therefore known to $o_{C^1}(k)$ when $M\ge4$. Subtract it from $H_4$ and divide by $-\pi k/2$. The resulting $J_4$ has new diagonal $4a^4\bar d c_4$, with remaining terms depending only on already reconstructed $a,c_1,c_2,c_3$. This gives $\hat c_4=c_4+o_{C^1}(1)$.
* For $M=5$ the odd output $O_5=J_5+o_{C^1}(1)$, including its terminal alias. The polynomial $J_5$ has diagonal $5a^5\bar d c_5$ and all other terms use lower known coefficients, giving $\hat c_5=c_5+o_{C^1}(1)$.

The polynomial triangular assertions about $J_r$ here need no rotational symmetry. The $t$ numerator in $\chi_d$ uses weighted degree $r+1$, the $t^{-1}$ numerator weight $r-1$; new $c_r$ thus enters only as its single linear monomial. Multiplying by $M(s)^{-1}$ introduces no new $c_r$ because the numerator has zero constant term. All constants are uniform on compact chart neighborhoods. The complete processed measurement accordingly tends to the identity map in $C^1$ on each such class. The same near- and off-diagonal compactness argument as in §3 proves exact global positive-frequency identification. For $M\ge6$ this particular recursion stops: $\kappa_6$ contains $c_2^2$, while at this stage $\hat c_2$ has only $o(1)$ accuracy. The arbitrary-bandwidth local result and the sparse global results precede this calculation.

## 6. Numerical pressure check on a nonsymmetric wall

For $a=1,c_2=.07+.04i,c_4=-.017+.013i,d=e^{.58 i}$, a deterministic logarithmic single-layer Nyström calculation used the **nine** discrete log magnitudes in §2. Its predicted second and fourth coefficients divided by $k^3,k^5$ are $.03160181-.00192547i$ and $.00131486+.00201994i$. The direct single-shape fourth-coefficient relative errors at $k=.04,.02,.01,.005$ were respectively $.167,.0687,.0302,.0149$. For the second coefficient these direct errors were $1.10,.926,.689,.476$; its leading radiative signal remains masked by substantial higher even-inversion terms over this range. Subtracting the inverted test shape in a separate validation cancels these terms: the relative errors of the halved difference at $k=.005$ were $9.95\cdot10^{-6}$ and $.00673$. The theorem requires no measurement of an inverted twin. Changing the wall quadrature from 77 to 99 nodes changed the normalized results relative to the predicted coefficients by at most $5.3\cdot10^{-6}$ at the lowest frequency. These are floating-point convergence diagnostics. The uniform fixed-chart layer expansion and algebraic rank supply the proof. An independent audit agreed on the physical conormal sign and raw angular prefactors and supplied the odd-alias saving in §2. [Nine-magnitude check](phaseless_laurent_radiation_check.py)
