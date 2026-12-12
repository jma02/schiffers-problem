# A plane-wave obstruction at the four-dimensional circular example

The [finite observation construction](two-prescribed-finite-receivers.md) starts with a pair of circular waves for which two complete patterns agree. It approximates both circular waves by physical illumination near the center. Can one instead change the two incident fields gradually into plane waves and move the same two walls to keep both equalities exact?

We rule out a first-order change containing a plane wave, even with additional waves radiated by distant sources under the condition below. We also rule out any first-order change by finitely many exterior point sources alone. The proof uses all the angular orders of the two equations. No differentiability of the unknown walls is assumed.

## 1. Statement and interpretation

Scale to $k=1$. Take the radii $a<b$ in [Section 2 of the annulus experiment](two-prescribed-annulus.md) and put $n=20$, $\lambda=a/b$. For $j=1,n$ choose real $c_j,s_j$ with $c_j^2+s_j^2=1$ such that

$$
Z_j=c_jJ_j+s_jY_j,\qquad Z_j(a)=Z_j(b)=0,\qquad
p_j^0=(c_j+is_j)J_j(r)e^{ij\theta}.
$$

The common total field on the two circles is the restriction of $Z_j(r)e^{ij\theta}$. The order-one radial solution has one interior zero between $a$ and $b$, and the order-$n$ radial solution has none. In particular, for $q_{j,d}=Z_j'(d)$ with $d=a,b$,

$$
 q_{1,a}/q_{1,b}>0,\qquad q_{n,a}/q_{n,b}<0.
\tag{1}
$$

Fix $L>b^2/a$. Let $S$ be a compact set outside $\overline B_L$ such that the origin is in the unbounded component of

$$
\mathbb C\setminus (S\cup\lambda^{-2}S).
\tag{2}
$$

For instance any finite set works. We identify $y\in\mathbb R^2$ with $y_1+iy_2$ when using (2). For a finite complex measure $\mu$ on the circle and a finite complex measure $\nu$ on $S$ write

$$
 P_\mu(x)=\int e^{i x\cdot(\cos\alpha,\sin\alpha)}d\mu(\alpha),
 \qquad
 R_\nu(x)=\int_S H_0^{(1)}(|x-y|)\,d\nu(y).
$$

The measures may differ for the two inputs. Point masses of $\mu$ are individual plane waves. Smooth densities include the circular inputs above. Exterior single layers with integrable densities are allowed in $R_\nu$.

**Theorem.** Suppose $t$ tends to zero through a sequence of positive numbers. Let regular local Helmholtz inputs on $\overline B_L$ satisfy, in the uniform norm,

$$
 p_j(t)=p_j^0+t f_j+o(t),\qquad f_j=P_{\mu_j}+R_{\nu_j},\qquad j=1,n.
\tag{3}
$$

Suppose there are two radial graphs tending in $C^2$ to the circles of radii $a,b$ for which the outgoing Dirichlet corrections of the two enclosed domains agree outside both domains, separately for each $p_j(t)$. Then

1. **Neither $\mu_1$ nor $\mu_n$ has any point masses.**
2. **If $S$ is finite, both $\nu_1$ and $\nu_n$ vanish.**

Thus the interpolation $(1-t)p_j^0+t e^{id_j\cdot x}$ cannot work for arbitrarily small positive $t$, even with the first-order exterior layers of (3), arbitrary $o(t)$ errors and both walls free to move. This holds for opposite directions as well. One may also use measures varying with $t$ if their total variations are uniformly bounded on the same compact sets and some weak limit has the forbidden point mass. On $\overline B_L$ weak convergence of these bounded measures implies uniform convergence of the fields by compactness of the corresponding family of continuous kernels.

**Scope.** A common exterior array can be accounted for by including all of its radiation incident on the central pair in the local inputs. If the two full patterns coincide, the exterior field and hence the radiation from the common components agree for each comparison. This follows by Green representation on contours around the common components, or by using their common conormal data. The radiation from the center must then agree as well. The theorem only applies when the *changes* of the resulting local inputs have the specified leading terms. An array sent farther and farther away need not satisfy this condition. In particular (3) is not automatic for sequences of physical waves focused by changing arrays.

## 2. Four equations for two Fourier coefficients

By [continuation through the inner wall](continuation-through-the-inner-wall.md), the two matching graphs necessarily have expansions $r=d+t h_d(\theta)+o(t)$ in $C^2$ for $d=a,b$. The speeds $h_d$ are real. Write $h_{d,l}$ for their Fourier coefficients with convention $e^{il\theta}$.

The first variations of the two total fields are $f_j+v_j$, with $v_j$ outgoing outside $B_a$. On both circles they satisfy

$$
 (f_j+v_j)(d,\theta)=-q_{j,d}e^{ij\theta} h_d(\theta).
\tag{4}
$$

To justify (4) without differentiating a family of domains, subtract the reference outgoing correction and divide by $t$. For the domain with graph near $d$ the outgoing difference has boundary data tending uniformly, in the graph parameter, to $-f_j(d,\theta)-q_{j,d}e^{ij\theta}h_d$. Pulling back the combined layer equation to the circle gives convergence on compact exterior subsets to the outgoing solution for those limiting data. The norm continuity of the layer operators for $C^2$ graphs is detailed in [the finite observation proof](two-prescribed-finite-receivers.md). The two limits coincide outside $B_b$, by the exact equality for each $t$. Hence the smaller-domain limit supplies both traces.

Use the four labels $m=1,-1,n,-n$. For $m>0$ take (4) as written. For $m<0$ conjugate the equation with $j=|m|$. In each row write $f_{m,N}$ for the coefficient multiplying $J_N(r)e^{iN\theta}$ in the regular term, for positive integer $N$. Thus the negative labels use the incident measures conjugated and reflected by $\alpha\mapsto\alpha+\pi$ and the exterior measures conjugated with the incoming kernel $H_0^{(2)}$.

In these four equations the correction at angular order $N$ is of the form $C_{m,N}J_N+D_{m,N}Y_N$, with $|C_{m,N}|=|D_{m,N}|$. On a fixed circle beyond $b$, boundedness and the large-order asymptotic for $H_N^{(1,2)}$ give $|C_{m,N}|\le A^N/(N-1)!$ for some fixed $A$. Put

$$
 y_N(r)=-\pi\frac{(r/2)^N}{(N-1)!}Y_N(r),\qquad
 g_N(r)=N!(2/r)^N J_N(r).
$$

Both tend to $1$ for fixed positive $r$. Set $N=l+m$, $l>n$. Multiply the equation at $b$ by $y_N(a)$ and subtract $\lambda^N y_N(b)$ times the equation at $a$. The $Y_N$ coefficients cancel exactly. The result is

$$
\begin{aligned}
 M_m(l)\binom{h_{b,l}}{\lambda^l h_{a,l}}+
 D_m(l)(f_{m,l+m}+C_{m,l+m})&=0,\\
 M_m(l)&=\big(q_{|m|,b}y_N(a),\ -q_{|m|,a}\lambda^m y_N(b)\big),\\
 D_m(l)&=\frac{(b/2)^N}{N!}
   \big(y_N(a)g_N(b)-\lambda^{2N} y_N(b)g_N(a)\big).
\end{aligned}
\tag{5}
$$

Any two limiting rows $M_m(\infty)$ are independent. Within one absolute order this follows from $\lambda^j\ne\lambda^{-j}$. For different absolute orders it follows from (1).

For any three distinct labels $I$, let $B_m(l)$ be the signed determinant of the other two rows in the three-row matrix, using cofactor signs in a fixed ordering. Thus $B_m(l)$ has a nonzero limit and

$$
 \sum_{m\in I} B_m(l)D_m(l)(f_{m,l+m}+C_{m,l+m})=0
 \qquad(l>n).
\tag{6}
$$

As a first check, if there are no exterior layers then all $f_{m,N}$ are bounded. Use $I=\{-1,1,n\}$ and divide by the coefficient in row $-1$. The factorial ratios give $f_{-1,l-1}=O(l^{-2})$. The triple $\{-n,1,n\}$ similarly gives $f_{-n,l-n}=O(l^{-n-1})$. Since the plane-wave coefficients are $i^N$ times the Fourier coefficients of the respective measures, averaging $i^{-N}f_{m,N}e^{iN\alpha}$ isolates a possible atom at $\alpha$ and gives zero. Exterior layers can have factorially growing regular coefficients, so this argument by size alone fails in their presence.

## 3. Continuation of the exterior terms

We prove the growth estimate needed to separate the exterior layers from the plane waves. The argument uses ordinary generating series in the index $l$ of (6).

**Series fact.** The sequences $y_N(r)$, $g_N(r)$ and

$$
 h_N(r)=\frac{(r/2)^N}{(N-1)!}H_N^{(1,2)}(r)
$$

have generating functions holomorphic near zero that continue along every path avoiding $0,1$ after leaving the initial disk. On any continued branch along an outward ray beyond radius $2$ they are bounded by $C\exp(C\sqrt{|x|})$, where $x$ is the series variable. This remains true for fixed integer shifts in the index with a finite initial segment discarded, division by $N$ for $N\ge1$, and any fixed finite number of coefficientwise products. Constants are uniform for radii $r$ in compact positive intervals and compact families of initial continuation paths away from the two exceptional points.

Here is a proof. Set $A=r^2/4$ and $D=x\,d/dx$. For $h_N$ the Bessel recurrence gives $h_{N+1}=h_N-Ah_{N-1}/(N(N-1))$ for $N\ge2$, also valid for $y_N$. Thus $H=\sum_{N\ge1}h_N x^N$ satisfies

$$
 x^2(1-x)H''-2xH'+(2+Ax^2)H=0 .
$$

For $G=\sum_{N\ge0}g_N x^N$, the recurrence $g_{N-1}=g_N-Ag_{N+1}/(N(N+1))$ gives

$$
 x(D+1)(D+2)G-D(D+1)G+\frac A x(G-g_0-g_1x)=0 .
$$

These equations give continuation. Along the stated rays the derivatives in radial distance $\rho$ of the vectors $(1,H,\sqrt{\rho}\,H')$ and $(1,G,\sqrt{\rho}\,G')$ have norm at most $C/\sqrt{\rho}$ times the corresponding vector norm. Integration proves the growth bound. Shifts cost only Laurent polynomials and division by $N$ uses the primitive of the series divided by $x$ after deleting the constant.

For the coefficientwise product of series $F,G$ use initially

$$
 \frac1{2\pi i}\int_\Gamma F(u)G(x/u)\,\frac{du}{u},
 \qquad |x|<|u|<1
\tag{7}
$$

on a circle. Along a path of $x$ avoiding $0,1$, transport the circle so it avoids $0,1,x$, keeping the continued integrands. One can move $x$ in short steps by smooth deformations supported in disks missing $0,1$. The continued integrand closes on the loop since both initial loops lie in the domains of the original series and the deformations avoid the singularities. Local contour deformation gives analytic continuation of (7). Uniformity on compact families of finite paths follows by using the same finite chain of admissible contours for sufficiently close paths, then a finite cover.

For the growth bound start at $|x_0|>8$ on the terminal ray, and put $x=x_0 e^s$. Transport each point $u_0$ on the resulting fixed contour by

$$
 u=u_0\exp(s\chi(|u_0|)),
$$

where $\chi$ is smooth nondecreasing, zero for radii at most $2$ and one for radii at least $4$. This is a radial diffeomorphism fixing $0,1$ and moving $x_0$ to $x$. Each of $u,x/u$ is fixed or moves radially outwards from modulus at least $2$. Their moduli are bounded by a constant times $|x|$, with a uniform lower bound for the fixed starting contour. The absolute integral of $|du/u|$ costs at most $C(1+s)$. The asserted estimate follows and can be iterated. This proves the series fact.

Now write $y=R e^{i\beta}\in S$. For the source at $y$ the coefficient of $J_N(r)e^{iN\theta}$ is $H_N^{(1,2)}(R)e^{-iN\beta}$ by the cylindrical addition formula. Consequently the contribution to $D_m(l) f_{m,l+m}$ of a unit source is

$$
 \frac{h_N(R)}{N}
 \left[
 y_N(a)g_N(b)(b/y)^N-y_N(b)g_N(a)(\lambda^2 b/y)^N
 \right].
\tag{8}
$$

Multiplication by $B_m(l)$ introduces only sums of products of shifted $y$ sequences and constants. By the series fact the series in $x^l$ of (8) times $B_m(l)$ continues off $0,y/b,y/(\lambda^2 b)$ and has the same square-root exponential bound along any terminal ray. By (2) there is a common continuation path from a small nonzero $x$ to outside a disk containing all these points, and from there to any desired ray. For $y\in S$ the rescaled finite paths form compact families avoiding $0,1$. The estimates are therefore uniform in $y$, so the analytic continuations may be integrated against the finite measures. Finally the $C_{m,N}$ terms in (6) have entire generating functions bounded by $C\exp(C\sqrt{|x|})$ directly from the two factorials in the denominator.

## 4. Detecting a single plane wave

Sum (6) against $x^l$. The entire series from the incident measures must, by the identity theorem and Section 3, have size at most $C\exp(C\sqrt{|x|})$ along every terminal ray. The constants may depend on the ray. Fix an angle $\alpha_0$ and put $x=2R e^{i\alpha_0}/(ib)$, $R\to+\infty$. For the plane-wave measure in row $m$ write $\sigma_m$ for $\mu_m$ when $m>0$ and its specified conjugate and reflection when $m<0$ (using $\mu_{|m|}$). Let $A_m(x)$ denote its part of the generating series in (6). Then

$$
\lim_{R\to\infty} e^{-R} R^m A_m(x)
 = (ib e^{-i\alpha_0}/2)^m B_m(\infty)\,\sigma_m(\{\alpha_0\}).
\tag{9}
$$

Indeed, insert $i^N\int e^{-iN\alpha}d\sigma_m(\alpha)$ for the plane-wave coefficient and use $N=l+m$. Apart from the displayed constant the weights are $e^{-R}R^N/N!$ times $e^{iN(\alpha_0-\alpha)}$. The remaining factors tend to $B_m(\infty)$ and are bounded, so replacing them by their limit costs $o(1)$ since the weights sum to at most one and any fixed initial segment tends to zero. For the constant factors the exponential series gives $\exp(R(e^{i(\alpha_0-\alpha)}-1))$, bounded by one and tending to zero except at $\alpha_0$. Dominated convergence proves (9).

In the triple $\{-1,1,n\}$ multiply the summed identity by $e^{-R}R^{-1}$. Only the row $-1$ can have a nonzero limit. In the triple $\{-n,1,n\}$ use $e^{-R}R^{-n}$, isolating $-n$. The growth bound forces both limits to vanish. Since the angle was arbitrary and the two minors are nonzero, this proves part 1.

## 5. What a finite group of point sources would have to satisfy

Suppose a nonzero point-source coefficient remains and let $R>b$ be the smallest modulus of such a center in either field. Multiply (6) by $l(R/b)^l$ and let $l$ increase. The plane-wave terms and the $C$ terms tend to zero by the factorial bounds, as do all farther sources by (8). At radius $R$, $h_N(R)\to-i/\pi$ for the outgoing kernel and $+i/\pi$ for the conjugate kernel. Each center at angle $\beta$ therefore contributes a constant times $e^{-il\beta}$ up to $o(1)$. Taking the Cesàro mean after multiplication by $e^{il\beta}$ isolates that center.

Use all triples in (6). For each center $y=R e^{i\beta}$, the four limiting source entries must be in the column space of the four limiting rows in (5), since all corresponding three-row determinants vanish. Apart from the factor $(b/R)^m$, the entries for $m=j,-j$ are conjugates. Explicitly put $c'_j=(-i/\pi)e^{-ij\beta}\nu_j(\{y\})$. Thus for two complex numbers $X,Y$ common to both $j=1,n$ we must have

$$
\begin{aligned}
 q_{j,b}X-q_{j,a}\lambda^j Y&=(b/R)^j c'_j,\\
 q_{j,b}X-q_{j,a}\lambda^{-j} Y&=(R/b)^j\overline{c'_j}.
\end{aligned}
$$

Eliminating the real and imaginary parts of $c'_j$ separately gives

$$
\begin{aligned}
 \Re X&=\frac{q_{j,a}}{q_{j,b}}\,
 \frac{\sinh(j\log(aR/b^2))}{\sinh(j\log(R/b))}\Re Y,\\
 \Im X&=\frac{q_{j,a}}{q_{j,b}}\,
 \frac{\cosh(j\log(aR/b^2))}{\cosh(j\log(R/b))}\Im Y .
\end{aligned}
$$

Both hyperbolic quotients are positive since $R>L>b^2/a$. By (1) the multipliers have opposite signs at the two orders. Therefore $X=Y=0$ and both coefficients vanish at this center. This contradicts the choice of $R$ and proves part 2.

## 6. A consequence for actual disks of arbitrary relative sizes

Fix finitely many distinct centers $y_s=R_s e^{i\beta_s}$ with $R_s>L$. Assume that at each center at least one of $Z_1(R_s),Z_n(R_s)$ is nonzero. Allow a common sound-soft disk of radius $\rho_s$ at each center, with radius zero meaning omission. Illuminate the full configurations by

$$
 (1-\delta_j)p_j^0+\delta_j e^{id_j\cdot x},\qquad j=1,n,
$$

where the directions are fixed and $\delta_j$ are real. For all sufficiently small $\max_j|\delta_j|$, sufficiently small radii, and walls sufficiently close to the reference circles in $C^2$, **exact agreement of both complete patterns requires every $\delta_j$ and every radius to be zero**. There is no condition on their relative rates of decrease.

To prove this, suppose a sequence of nontrivial examples tends to the reference. Set $\eta_s=\pi/(2\log(1/\rho_s))$ for a positive radius and zero otherwise. Divide by $t=\max(\max_j |\delta_j|,\max_s\eta_s)$ and take a subsequence so that $\delta_j/t\to e_j$ and $\eta_s/t\to z_s$. The largest absolute limit is one.

For the configuration with the smaller central obstacle, write the field as the incident wave plus the sum of the separate outgoing corrections from the center and from the auxiliary disks. Each correction sees the incident wave plus the other corrections. On fixed disjoint neighborhoods of the centers, the input to disk $s$ converges to $Z_j(r)e^{ij\theta}$. Indeed the central solution operator from inputs on $\overline B_L$ to these neighborhoods is uniformly bounded and converges to the circular operator. Each disk operator into the central ball and the other neighborhoods is $O(\eta_s)$. Eliminating the central response leaves a finite system of operators on the local disk inputs with interaction norm $O(\max_s\eta_s)$, so the assertion follows by a geometric series. All separations are fixed. The [small disk expansion](https://github.com/jma02/schiffers-problem/blob/e24dac2bc77ce711866ba834196bbd9a941d4d8b/one_wave_pair.tex#L364) holds on these neighborhoods with constants depending on the separations. In its Fourier proof the fixed input circle of radius one can be replaced by any sufficiently small fixed radius on which no $J_l$ vanishes, and the output circles have positive fixed separation.

Exact equality makes the disk corrections identical in the larger configuration by Green representation around each disk. The local central inputs therefore have (3) with

$$
 f_j=e_j(e^{id_j\cdot x}-p_j^0)
     -i\sum_s z_s Z_j(R_s)e^{ij\beta_s} H_0^{(1)}(|x-y_s|).
$$

Part 1 forces $e_1=e_n=0$ and part 2 forces $z_s=0$ at every center by the nonvanishing hypothesis. This contradicts the normalization. It proves the neighborhood assertion, including arbitrarily small disks whose sizes depend on both unknown walls.

## What the experiments establish

The four real boundary conditions leave two independent relations at every sufficiently high order. Even allowing the two walls to move without any initial differentiability in the parameter, these relations detect a plane-wave term that exterior layers satisfying (2) cannot cancel. For a fixed finite collection of weak monopoles the two radial sign patterns alone rule out the leading perturbation.

The proof does not give a lower bound uniform over all moving arrays. It allows changes whose leading terms are diffuse incident measures, sources escaping to infinity, or normalized source measures with unbounded total variation. It also does not address a pair far from this circular example. Equality for two full physical plane waves is still the target.
