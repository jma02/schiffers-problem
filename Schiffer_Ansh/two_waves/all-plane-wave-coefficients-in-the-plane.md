# No polynomial identities with arbitrary plane-wave coefficients in the plane

Let $D$ be a nonempty bounded sound-soft obstacle with $C^2$ boundary and connected exterior in $\mathbb R^N$. Fix $k>0$ and any distinct unit directions $a,b$. Write $U_j=e_j+w_j$ for the total fields with $e_j(x)=\exp(ikj\cdot x)$, $j=a,b$, and outgoing scattered fields $w_j$. Their far fields are denoted by $F_j$.

**Theorem.** In dimension two, the four fields
$$
                    U_a,\ U_b,\ \overline{U_a},\ \overline{U_b}     \tag{1}
$$
are algebraically independent on every exterior open set over the field of fractions of **all** finite sums of $e_\gamma$, $\gamma\in\mathbb R^N$. There is no restriction on these coefficient frequencies. The same conclusion holds for the four real quadratures by an invertible linear change and for the scattered fields and their conjugates by subtracting the incident terms.

In every even dimension the conclusion holds for opposite waves. More generally in even dimensions a polynomial relation would require **both**
$$
 \begin{aligned}
       &F_a(\theta)F_b(-\theta)-F_b(\theta)F_a(-\theta)=0
                                             &&\text{on the sphere},\\
       &|w_a(x)|=|w_b(x)|                    &&\text{in the exterior}.
 \end{aligned}                                                       \tag{2}
$$

**Application to prescribed two-wave uniqueness.** Consider a bounded connected region $C$ of disagreement as in [Theorem 2 on polynomial tests](polynomials-of-the-four-real-fields.md). Take a real basis $f_1,\ldots,f_h$ of the Dirichlet eigenspace at $k^2$ there. If $N=2$ and both patterns match, then for every finite set $S\subset\mathbb R^2$ and every nonnegative integer $M$ the span over $\mathbb C$ of
$$
            e_\gamma\, f_1^{j_1}\cdots f_h^{j_h},\qquad
            \gamma\in S,\qquad j_i\ge0,\quad\sum_i j_i\le M         \tag{3}
$$
has dimension at least $|S|\binom{M+4}{4}$ on any nonempty interior open set. The same holds in even dimensions for opposite incidences. Indeed the four quadratures belong to the eigenspace, so expanding their products in (3) gives the bound by the theorem.

In particular for $h=4$ **any single nontrivial dependence in (3) rules out a match** in the indicated cases, including for frequencies with arbitrarily large separation. This requires neither a size bound on additional components nor a continuation assumption on the walls. The proof only continues the free-space kernel far from all components.

## 1. Turning the kernel around and separating the phases

In this section $N$ is even. Put $\sigma=(N-1)/2$ and $\nu=(N-2)/2$. For each incident wave write the scattered field as an outgoing single layer on the obstacle with density $-\partial_n U_j$ for the normal out of the material. This is Green's representation for the Dirichlet problem. Use the same density with the incoming fundamental solution to define $\widetilde w_j$. Write $w,\widetilde w$ for the respective two-component columns.

For squared distance $Q=\sum_l(x_l-y_l)^2$, the outgoing and incoming kernels are respectively
$$
 \Phi^+(Q)=\frac i4\left(\frac{k}{2\pi\sqrt Q}\right)^\nu
                    H_\nu^{(1)}(k\sqrt Q),\qquad
 \Phi^-(Q)=-\frac i4\left(\frac{k}{2\pi\sqrt Q}\right)^\nu
                    H_\nu^{(2)}(k\sqrt Q).
$$
Both acquire the same increment $\Phi^--\Phi^+$ on one positive turn of $Q$ about zero by the [integer order Hankel continuation formulas](https://dlmf.nist.gov/10.11.E7). Indeed $Q^{-\nu/2}$ cancels the sign from the half-turn of the argument, and the coefficient of $Y_\nu$ in each kernel is the same. To make the turn for every source at once, start at $x=(R,0,\ldots,0)$ with $R$ large, hold $x_1-i x_2=R$ and the last $N-2$ coordinates fixed, and let $x_1+i x_2=R e^{iu}$, $0\le u\le2\pi$. Then $Q=R^2 e^{iu}+O(R)$ uniformly on the sources. The same turn works on a small initial chart, so the continued layer identities hold as germs. The increment kernel is single-valued. For a conjugated field the starting kernel is incoming with conjugate density, so its increment is $\bar w-\overline{\widetilde w}$ on the real slice.

If a polynomial relation exists, subtract the incident terms in its variables and clear denominators to obtain
$$
                  \sum_{\gamma\in S} e_\gamma(x) P_\gamma(w,\bar w)=0
$$
with distinct frequencies and polynomials having constant coefficients, at least one nonzero. This holds throughout the real exterior by analyticity. After $m$ turns it holds with the two columns replaced by
$$
            (1-m)w+m\widetilde w,\qquad
            (1+m)\bar w-m\overline{\widetilde w}.                  \tag{4}
$$
It holds first on the initial chart and then in the entire exterior by real analyticity for each integer $m$, hence for all complex $m$ by polynomiality.

For $x=r\theta$ put $s=1/r$ and write the full asymptotic series
$$
       w\sim s^\sigma e^{ikr} A(\theta,s),\qquad
       \widetilde w\sim s^\sigma e^{-ikr} B(\theta,s).
$$
We use formal power series in $s$, with $A(\theta,0)=(F_a,F_b)^t$. Coefficients are analytic functions of $\theta$ by the compact layer formula and the [large-argument Hankel expansion](https://dlmf.nist.gov/10.17.i). A useful exact formal symmetry is
$$
                  B(\theta,s)=c\,A(-\theta,-s),\qquad |c|=1.        \tag{5}
$$
Indeed the leading coefficients have this relation at $s=0$ by reversing the sign in the far-field exponential and conjugating the kernel constant. The outgoing coefficients obey
$$
       2ik(j+1)A_{j+1}=
        \left(\Delta_{S^{N-1}}+(j+\sigma)(j+\sigma+2-N)\right)A_j .
$$
Substitution in Helmholtz gives this formula. The incoming coefficients use $-k$ instead, and the angular Laplacian commutes with the antipodal map, giving (5). Bars on series below conjugate their coefficients.

Take one nonzero $P=P_\gamma$. With a free nonzero parameter $t$ we have the formal identity
$$
 \begin{split}
 P\big(&s^\sigma((1-m)t A+m t^{-1} B),\\
       &s^\sigma((1+m)t^{-1}\bar A-mt\bar B)\big)=0 .              \tag{6}
 \end{split}
$$
To see this, at each order in $s^{1/2}$ the original identity after (4) gives a finite trigonometric sum with frequencies $k(\gamma\cdot\theta+j)$ in $r$, $j$ an integer bounded by the polynomial degree. For generic $\theta$ these are distinct for different $(\gamma,j)$, since the exceptions lie in finitely many proper hyperplane sections. At the first order the sum is $o(1)$ and each coefficient is zero by averaging against the conjugate exponential. Subtract the zero terms and repeat at each subsequent order. Continuity gives the coefficient identities for every direction. This proves (6) with all powers of $t$ separate. No convergence of the Hankel series is used.

## 2. The determinant of the outgoing and incoming amplitudes

The functions $F_a,F_b$ are linearly independent by the [two-plane argument](polynomials-of-the-four-real-fields.md). In particular on a nonempty angular chart there is a coordinate derivative $\partial_u$ such that $A$ and $A_u$ are independent at $s=0$. We prove
$$
                 \Delta(\theta,s):=\det(A,B)=0                     \tag{7}
$$
as a formal series for every $\theta$.

If the series were nonzero, choose the chart so that its first nonzero coefficient, and the one at the antipodal chart, are nonvanishing there. This is possible by analyticity and (5). Work over the field of fractions of analytic germs in the angular chart, with formal Laurent series in $s^{1/2}$ and the variables $m,t$ taken as independent rational parameters. The Jacobian of the four arguments of (6) in $t,m,s,u$ must have determinant zero. Indeed choose a nonzero polynomial of least total degree annihilating these arguments. If the Jacobian were invertible, differentiation would make all its partial derivatives vanish at these arguments, contradicting minimality in characteristic zero.

Set $m=0$, use $t\partial_t,s\partial_s,\partial_u,\partial_m$ and remove the invertible factors $s^\sigma t,s^\sigma t^{-1}$ from the two blocks. The resulting four columns are
$$
 \begin{aligned}
   V_1&=(A,-\bar A),\\
   V_2&=(\sigma A+sA_s,\ \sigma\bar A+s\bar A_s),\\
   V_3&=(A_u,\bar A_u),\\
   V_4&=(-A+t^{-2} B,\ \bar A-t^2\bar B).
 \end{aligned}
$$
The first three are independent already at $s=0$. The coefficients at $t^{\pm2}$ in the determinant show that their span contains both $(B,0)$ and $(0,\bar B)$. Together with $V_1$ these form a basis of this span since $\Delta\ne0$. It follows by taking the determinant in each block against $B,\bar B$ that $V_2$ satisfies
$$
       2\sigma+s\left(\frac{\det(A_s,B)}{\Delta}
                     +\frac{\det(\bar A_s,\bar B)}{\bar\Delta}\right)=0.
                                                                    \tag{8}
$$
Evaluate (8) at $(-\theta,-s)$. By (5) the roles of $A,B$ are exchanged up to constant factors. The sign in the derivative cancels the sign of the parameter. Adding gives
$$
      4\sigma+s\,\frac{\partial_s(\Delta\bar\Delta)}
                              {\Delta\bar\Delta}=0 .
$$
If the series $\Delta$ starts in degree $j\ge0$, the constant term on the left is $4\sigma+2j>0$. This contradiction proves (7). In particular its degree zero gives the first line of (2).

For opposite directions this already suffices. In fact the two-by-two matrix of the two patterns at the two forward directions is always invertible. If a combination $f$ of the columns vanishes at both directions, the optical identity gives $\|f\|_2=0$. For detail use the isometry $I+c_k F_D$ on angular densities in [Section 3 here](plane-waves-plus-regular-densities.md). For an input $p$ it gives
$$
             2\Re\langle p,c_k F_Dp\rangle+\|c_k F_Dp\|_2^2=0
$$
with the inner product linear in the second entry. Approximate a sum of the two point masses with the desired coefficients by smooth densities of bounded $L^1$ norm. Continuity of the far-field kernel gives uniform convergence of the outputs, so the first term tends to zero and $f=0$. This contradicts independence. At $b=-a$ equation (7) in degree zero would make the matrix singular.

## 3. From the formal series to an identity throughout the exterior

On an angular chart where $A,B$ are nonzero, write $B=\lambda A$ by (7), with $\lambda$ a nonzero series quotient. The two arguments of (6) are multiples of $A,\bar A$. The scalar multipliers, omitting $s^\sigma$, are
$$
             (1-m)t+m\lambda/t,\qquad (1+m)/t-mt\bar\lambda .
$$
Their Jacobian in $t,m$ at $m=0$ is $\lambda/t^3-t\bar\lambda$, which is nonzero as a Laurent polynomial. Thus these multipliers are algebraically independent over the field of the angular and series coefficients, by the same differentiation argument as before. Splitting $P$ by the two degrees separately in (6), we obtain a nonzero constant polynomial $H$ homogeneous of degrees $p,q$ in its two blocks such that
$$
                        H(A,\bar A)=0 .                            \tag{9}
$$
The identity holds for all angles by analyticity. In particular $H$ is not a nonzero constant.

We give details explaining why (9) implies
$$
                        H(w,\bar w)=0                              \tag{10}
$$
in the exterior. An asymptotic expansion with every coefficient zero would in general be insufficient.

For a source $y$ and a direction $\theta$ write $y=l\theta+z$ with $z\perp\theta$. Put $t_0=r-l$ and $P_0(u)=u(u-2ik)$. For $t_0$ sufficiently large and bounded $z$ the outgoing kernel at $r\theta-y$ has the representation
$$
 C e^{ik t_0}\int_0^\infty e^{-u t_0}P_0(u)^{\sigma-1}
          \left(\frac1{|S^{N-2}|}\int_{S^{N-2}}
             \exp(i\sqrt{P_0(u)}\,\omega\cdot z)\,dS_\omega\right)du .
                                                                    \tag{11}
$$
Use the branch of the power continuous for $u>0$ from the principal logarithm. The average over the transverse unit sphere is even in the square root, hence entire in $P_0$. For $N=2$ this is a cosine.

To verify (11), first set $z=0$. The integral with its prefactor solves the radial equation $g''+(N-1)g'/t_0+k^2g=0$ by integration by parts using
$$
         (P_0^\sigma)'=(N-1)(u-ik)P_0^{\sigma-1}.
$$
The boundary terms vanish since $\sigma>0$. The leading behavior is a nonzero constant times $e^{ik t_0} t_0^{-\sigma}$ by rescaling the integral at zero. Choose $C$ to agree with the outgoing kernel. Uniqueness in the radial equation follows since the other independent solution has the incoming phase. At general $z$ the integrand solves Helmholtz since $(ik-u)^2+k^2=P_0(u)$. Differentiation under the integral is justified for large $t_0$ by exponential decay, uniformly on any fixed bounded complex $z$ set with $t_0$ sufficiently large. A rotation-invariant analytic solution in the transverse variables, even in the one-dimensional transverse case, is determined by its value at $z=0$ as a function of $t_0$. Indeed the transverse Laplacian on $|z|^{2j}$ gives $2j(2j+N-3)|z|^{2j-2}$, recursively fixing every Taylor coefficient. This proves (11) first near the axis and then for the required bounded $z$ by analyticity.

Integrating (11) over the compact source gives, for each component of $e^{-ikr}w$,
$$
             \int_0^\infty e^{-ru}u^{\sigma-1}g(u)\,du              \tag{12}
$$
with $g$ analytic near the entire real half-line including zero and of at most exponential growth there. Indeed the remaining power is $(u-2ik)^{\sigma-1}$, the other factors have these properties uniformly on the sources, and the density is integrable. Conjugation gives the same statement for $e^{ikr}\bar w$.

A product of $d=p+q$ integrals (12) has the same form with $\sigma$ replaced by $d\sigma$. For the new analytic factor integrate the product of the $g_i(u t_i)$ against $\prod_i t_i^{\sigma-1}$ over the simplex $t_i\ge0$, $\sum t_i=1$, in the first $d-1$ coordinates (with evaluation at 1 when $d=1$). This follows by absolute convergence and the substitution $u=\sum u_i$, $t_i=u_i/u$. The weight is integrable and the factors are uniformly holomorphic locally around each compact real interval of $u$. Consequently $e^{-ik(p-q)r}H(w,\bar w)$ has this representation with a single analytic factor. Its asymptotic coefficients are the Taylor coefficients of that factor multiplied by $\Gamma(d\sigma+j)$, by integrating the finite Taylor expansion with remainder at zero and bounding the exponential tail. They all vanish by (9). Hence the factor vanishes first near zero and then on the entire half-line by analyticity. This proves (10) for large radii and therefore throughout the connected exterior.

Divide (10) where $w_a\ne0$ by $w_a^p\bar w_a^q$. The ratio $R=w_b/w_a$ satisfies a nonzero polynomial equation in $R,\bar R$, by separate homogeneity. Its real differential has rank at most one since a rank-two point would give a set with interior in the plane. On the boundary,
$$
                     R(x)=\exp(ik(b-a)\cdot x).
$$
This function has nonzero tangential derivative somewhere. Otherwise each connected wall would be contained in an affine hyperplane, impossible for a compact boundary hypersurface. The fields are $C^1$ up to the wall and $|w_a|=1$ there. Near such a point one real coordinate of $R$ has nonzero tangential derivative. Use that coordinate, the other boundary coordinates and inward fluid distance as coordinates on a small half-box. The rank bound forces the other real coordinate of $R$ to depend only on the first in this box. Taking the limit to the wall shows that $|R|=1$ throughout the box. Analyticity of $|w_a|^2-|w_b|^2$ proves the second assertion of (2).

## 4. Two scattered waves cannot have identical modulus in the plane

Suppose $N=2$ and $|w_a|=|w_b|$ throughout the exterior. We give the separation argument since the two functions are **scattered** fields. The incident term by itself gives no growth test on these functions. The local coordinates are related to [the equal-modulus calculation for total fields](../scratchpad/pocket-product-rigidity.md).

In a small disk with nonvanishing fields write $w_a=\rho e^{i(P+Q)}$, $w_b=\rho e^{i(P-Q)}$. Neither $P$ nor $Q$ can be constant on an open set. Constancy of $Q$ contradicts independence. Constancy of $P$ would make one outgoing field a constant multiple of the conjugate of another, hence both incoming and outgoing, again impossible. Choose a disk where both gradients are nonzero, using real analyticity. The Helmholtz equations give
$$
     \nabla P\cdot\nabla Q=0,\qquad
     \operatorname{div}(\rho^2\nabla P)=\operatorname{div}(\rho^2\nabla Q)=0.
$$
Let $J$ be positive quarter-turn and choose $\nabla\psi=\rho^2 J\nabla P$. The coordinates $(P,\psi)$ are regular and $Q=H_0(\psi)$ locally. Since $\operatorname{div}(\rho^{-2}\nabla\psi)=0$, the equation for $Q$ becomes
$$
       H_0''+4H_0'\partial_\psi\log\rho=0.
$$
Thus $\rho=R_1(P)R_2(\psi)$ with positive factors. Define $dt=R_1^2\,dP$, $dv=R_2^{-2}\,d\psi$. Then $\nabla v=J\nabla t$ so $t+iv$ is a conformal coordinate. Write $z=x_1+i x_2=Z(t+iv)$ for its inverse. The two scattered fields have the forms $X(t)Y(v), X(t)\overline{Y(v)}$. Here $X=R_1 e^{iP}$ and $Y=R_2 e^{iQ}$. The equation for the first gives
$$
                  -k^2 |Z'|^2=X''/X+Y''/Y .
$$
The second shows that $Y''/Y$ is real, and hence $X''/X$ is real too. Write $|Z'|^2=A_0(t)+B_0(v)$. Both fields satisfy $(\partial_t^2+k^2 A_0)w_j=\lambda w_j$ for the same real constant $\lambda$ by separation.

Here are the global consequences of this local calculation. Since $\partial_t\partial_v|Z'|^2=0$, the holomorphic function $Z'''/Z'$ is real and therefore constant $\alpha$. Integrating twice yields
$$
      (Z')^2=L(Z),\qquad L(z)=\alpha z^2+\beta z+\gamma,\qquad
      Z''=\alpha Z+\beta/2
$$
for constants $\beta,\gamma\in\mathbb C$. Also
$$
       A_0-B_0=\alpha |z|^2+\Re(\bar\beta z)+\text{constant}.
$$
Indeed differentiating the left side in $t+iv$ gives the derivative of $A_0+B_0$ in $t-iv$, namely $Z'\overline{Z''}$. Using the chain rule in $\partial_t^2$ and $w_{z\bar z}=-k^2w/4$, the two fields are eigenfunctions with one common eigenvalue of the operator
$$
 L(z)\partial_z^2+\overline{L(z)}\partial_{\bar z}^2+
 \tfrac12\left(L'(z)\partial_z+\overline{L'(z)}\partial_{\bar z}\right)
       +\tfrac{k^2}2\big(\alpha|z|^2+\Re(\bar\beta z)\big) .          \tag{13}
$$
An additive constant was absorbed in the eigenvalue. These are polynomial coefficients in physical space, so the identities hold on the whole exterior. The following changes of origin and rotation can also be made directly in the local inverse $Z$. Rigid motions preserve independence of the two far fields since a common translation multiplies them by the same nonvanishing angular factor and rotation just reparametrizes them.

* If $\alpha=\beta=0$, then $\gamma\ne0$ and (13) has constant coefficients. On the far field its multiplier is a nonconstant harmonic of angular order two. An analytic nonzero pattern cannot be supported on one level of this multiplier.
* If $\alpha=0,\ \beta\ne0$, translate and rotate to make $\gamma=0$ and $\beta$ real. On Helmholtz solutions (13) divided by $\beta$ is $-\mathcal R\partial_{x_2}+\tfrac12\partial_{x_1}$, where $\mathcal R=x_1\partial_{x_2}-x_2\partial_{x_1}$. On the far field $\mathcal R$ acts by $\partial_\theta$ in angular coordinates and $\partial_{x_j}$ by $ik\hat x_j$, by the differentiated layer formula. The common eigenvalue gives a scalar first-order equation with nonzero leading coefficient on an interval where $\sin\theta\ne0$. This forces proportionality there, hence everywhere.
* If $\alpha\ne0$, translate the origin to eliminate $\beta$, then rotate to make $\gamma$ real. On solutions, (13) becomes $-\alpha\mathcal R^2+\gamma(\partial_z^2+\partial_{\bar z}^2)$. Thus both independent patterns would solve
$$
            -\alpha f''-\frac{k^2\gamma}{2}\cos(2\theta)f=\lambda_0 f
                                                                    \tag{14}
$$
for the same $\lambda_0$.

For $\gamma\ne0$, equation (14) cannot have two independent periodic solutions. If it did, translation by $\pi$ on the two-dimensional solution space would square to the identity and have determinant one by constancy of the Wronskian. It is therefore $I$ or $-I$. Both solutions have the same Fourier parity. Their Fourier coefficients satisfy
$$
    (\alpha j^2-\lambda_0)c_j
                   -\frac{k^2\gamma}{4}(c_{j-2}+c_{j+2})=0.
$$
For two such sequences $c,d$ the determinant $c_jd_{j+2}-d_jc_{j+2}$ is constant on that parity, and tends to zero as $j\to+\infty$. Thus it vanishes identically. Any pair of consecutive entries on the parity determines the whole sequence by the recurrence, forcing dependence.

This leaves $\gamma=0$ in (14). The pattern space is then exactly the span of $e^{ih\theta},e^{-ih\theta}$ for some integer $h\ge1$, since a two-dimensional periodic solution space is required. The two outgoing fields are consequently an invertible constant linear recombination of
$$
                  H_h^{(1)}(kr)e^{ih\theta},\qquad
                  H_h^{(1)}(kr)e^{-ih\theta}
$$
by far-field uniqueness and continuation in the exterior away from the new origin. The origin must be strictly inside the material since the two model fields are singular there, whereas the scattered fields are bounded up to the walls. On the surrounding boundary component the ratio $w_b/w_a$ is an invertible fractional linear function of $e^{2ih\theta}$. As the boundary is traversed once positively, $e^{2ih\theta}$ covers the unit circle with degree $2h$. The fractional linear map has neither zero nor pole on that circle and maps it onto the unit circle because the two boundary moduli are 1. Its degree there is $1$ or $-1$. The ratio therefore has winding number $2h$ or $-2h$. But the boundary formula $\exp(ik(b-a)\cdot x)$, up to a fixed phase after the change of origin, has a continuous real phase on the entire closed curve, giving winding zero. This contradiction completes the proof.

**What worked.** The turn of the kernel supplies a free scalar in addition to the radial phase. The derivative in the radial scale in (8), evaluated also at the antipodal direction, detects every finite order at which the two angular columns could separate. The integral in (11) then rules out an undetected error smaller than every power of the radius.

**Where this stops.** The planar equal-modulus argument uses two-dimensional conformal coordinates. In odd dimensions a turn of the squared distance does not give the free scalar in (4). The polynomial tests alone do not force a relation for an arbitrary eigenspace, so this is a necessary condition on a two-wave counterexample.

[Symbolic checks](check_all_plane_coefficients.py) cover the continuation matrix, determinant, scalar Jacobian, radial equation, separation operators and Fourier recurrence.
