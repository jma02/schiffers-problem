# Two prescribed waves for rational exterior maps of arbitrary pole orders

Let $D$ be a planar sound-soft Jordan obstacle. Suppose its exterior map $f$ is rational, regular and univalent on the closed unit exterior on the sphere, with a simple pole at infinity. Suppose its distinct finite poles $p_1,\ldots,p_N$ satisfy $0<|p_j|<1$. Their orders $m_j$ can be arbitrary.

**Theorem.** Suppose
$$
              f(0)\ne f(1/\bar p_j)\quad\text{for every }j.               \tag{1}
$$
At every $k>0$, any two different directions $d_1,d_2$ prescribed in advance identify $D$ against **every** admissible sound-soft competitor $D'$ with $C^2$ boundary and connected exterior. That is,
$$
        u_D^\infty(\hat x,d_i,k)=u_{D'}^\infty(\hat x,d_i,k)
                 \quad(\hat x\in S^1,\ i=1,2)
            \quad\Longrightarrow\quad D=D'.
$$
Opposite directions are allowed. There is no bound on the degree of $f$. In particular (1) holds if $f(0)$ belongs to the closed solid $D$. The images on the right of (1) are distinct exterior points, so there can be at most one coincidence. We can even allow that coincidence if its pole is simple and $f'(0)\ne0$.

We prove first that a proposed match imposes an exact integer constraint on the paths leading to each additional pole. This removes the cut restriction of the [local transform argument](a-cut-from-a-repeated-pole-to-infinity.md). We then show why a collection of lifted ends subject to even one such constraint has insufficient growth, irrespective of the orders.

## 1. The necessary lifts

We may take $N\ge1$ since the disk is already identified by one wave. Choose the rim base so its value under $f$ differs from $f(0)$ and is a regular value of the rational map. A rotation of the parameter puts this base at $1$ and preserves (1). Set
$$
   A(t)=f(1/t)-f(1),\quad B(u)=\overline{f(\bar u)-f(1)},\qquad
        r_i=\bar p_i,\quad s_j=1/p_j,\quad y_c=B(0).
$$
In particular $y_c\ne0$. Use the two physical coordinates $X=A(t)$ and $Y=B(u)$ and one incident phase $e^{\alpha X+\beta Y}$, with $\alpha=ik\bar d_1/2,\beta=ikd_1/2$ for the complex direction and $p=k^2/4=-\alpha\beta$. Normalize the incident constant to one.

If a distinct match exists, use the continued common curve and the universal disk of its normalization from [Section 1 of the pole count](two-waves-and-one-double-exterior-map-pole.md). The two projections to the covering disks are inner, with downstairs coordinates $t,u$ on the sphere punctured at $0,\infty,r_i,s_i$. Denote the heights of lifts for the two projections by $H_a,V_b$ and their measures by $\mu_a,\nu_b$. Equation (2) there says that for each $a$ over $t=0$,
$$
       \mu_a\le \sum_{j:m_j\ge2}\frac{m_j-1}{2}
                                     \sum_{b\text{ over }s_j}\nu_b . \tag{2}
$$
The different $\nu_b$ are mutually singular. We use the conclusion for the two measured fields including the opposite case. For a lift $b$ sharing positive measure with $\mu_a$, only the first measured plane and its conjugate are needed below.

Fix such a lift over $s_j$, set $m=m_j$, $y_0=B(s_j)$, so $y_c\ne y_0$. Fix a reference approach from $1$ to $s_j$ in the open unit exterior except at the start. Choose its image $\gamma$ under $B$ to be a simple arc from $0$ to $y_0$, avoiding $y_c$ and all critical values except possibly the last endpoint. It can be chosen in the translated conjugate exterior, straight near $y_0$. Use the same reference for all lifts over $s_j$. The specified lift is reached by first taking a finite list of loops based at $1$, each in the interior or exterior of the parameter circle except at its endpoints, then the reference approach. Indeed these loops generate the punctured sphere group. Any extra turns sufficiently close to $s_j$ can be left in the terminal chart.

For an interior puncture $a'$ write $n(a')$ for the sum of winding numbers of the interior loops about it. We will prove
$$
                            n(0)=n(r_i)\quad(1\le i\le N).         \tag{3}
$$
The differences are independent of the loop decomposition. They are the periods divided by $2\pi i$ of the logarithm of $u/(u-r_i)$, since exterior loops contribute zero to each difference.

## 2. A continuation test at the center value

Take the solution $M$ of the [local transform proof](a-cut-from-a-repeated-pole-to-infinity.md), based at $Y=B(1)=0$. It is entire in the first coordinate, has a small entire horizontal trace, and vanishes on the continued diagonal $(A(v),B(v))$. Its vertical trace $g$ on the reference access gives the prescribed vertical trace up to a regular summand near $y_0$. Put
$$
     C_Y(w)=\sum_{l\ge0}
           \frac{l!\,\partial_X^l M(0,Y)}{(-p)^l(Y-w)^{l+1}} .     \tag{4}
$$
These are germs at infinity. By (5) of that proof,
$$
                  C_{Y_n}(w)=C_0(w)+\int_0^{Y_n}\frac{dg(U)}{U-w} . \tag{5}
$$

**Claim.** On any fixed access in the $w$ plane from infinity toward $y_c$ disjoint from $\gamma$, if $C_0$ continues along it and on the punctured terminal disk, the resulting element extends holomorphically through $y_c$.

Indeed the estimates (2)–(6) of the local transform proof were obtained before using its cut hypothesis. They require the common part of the two measures and the trace decomposition, and hold for the present arbitrary based loops. Along a sequence $R\to\infty$ the endpoints $Y_n$ approach $y_0$ with
$$
 \log^+\sup_{|X|\le e^{mR}}|M(X,Y_n)|
      +\log^+\operatorname{var}_{[0,Y_n]}g
                  \le \exp(((m-1)/2+o(1))R).
$$
The variation is on the reference approach with turns and the radial tail in a small disk about $y_0$. This disk can be taken disjoint from the $w$ access and terminal disk in question. The integral in (5) is single valued and holomorphic throughout that access and disk. For $N_n=\lfloor e^{(m/2-1/4)R}\rfloor$, the first $N_n$ terms of (4) at $Y_n$ approximate $C_{Y_n}$ with error tending to zero on the access and around a small circle about $y_c$. This is precisely the three-circles propagation in Section 2 of that proof. The finite sums cost $\exp(o(N_n))$ there since $N_n^2/e^{mR}\to0$, and the initial tail near infinity is exponentially small in $N_n$ by (5).

Subtract the integral in (5) from these rational sums. They are now holomorphic functions on the full terminal disk, converging uniformly to the continued $C_0$ on the small circle, including the two overlapping end elements. In particular the latter agree. By the maximum principle the approximants converge on the closed disk. The limit agrees with the original element in an annulus by the same finite-chain propagation on a slightly thickened circle. This proves the claim.

## 3. What crosses a path to $B(0)$

Fix $r_i$. There is a path $\sigma$ strictly inside the unit circle from $r_i$ to zero with image under $B$ avoiding $\gamma$. In fact $B^{-1}(\gamma)$ inside the disk consists of finitely many compact arcs or trees. The open arc avoids critical values, so its inverse branches are disjoint. At the endpoint over $0$ they are separate too, since $0$ is a regular value of $B$. Branches can meet over $y_0$, forming stars. Only the exterior branch starts on the unit circle, by univalence there, and all its other points are strictly outside. No other branch can cross that circle. The interior trees miss $r_i$ and zero, and their complement in the disk is connected.

Choose $\sigma$ avoiding the other punctures, ramification points and inverse images of critical values except at allowed endpoints. Its image can avoid all images of the punctures except at its endpoints, with a terminal segment in a sector approaching $y_c$. All these choices are possible by avoiding finitely many extra points in the interior. We use $B(\sigma)$ as the access of the claim, allowing crossings of its own earlier pieces. A path and a finite number of based loops can be perturbed to have only finitely many transverse crossings of regular image pieces, away from endpoints. This can be done with piecewise analytic arcs in local coordinates. Keep loop images off $y_c$ since $y_c\ne0$.

For a diagonal-zero solution $U$ let $Q(t)$ be the derivative of $U(A(t),B(v))$ in the first parameter at $v=t$, and $L(t)=U(0,B(t))$ the vertical trace with horizontal coordinate held at the base. For a loop $\Gamma$ starting and ending at $1$ put
$$
 {\cal I}_\Gamma(X)=\int_\Gamma Q(t)
                J((X-A(t))(-B(t)))\,dt,\qquad
              J(z)=\sum_{n\ge0}\frac{(-pz)^n}{(n!)^2}.
$$
Its transform (4) at $Y=0$ is especially simple,
$$
                       -\int_\Gamma \frac{dL(t)}{B(t)-w}.          \tag{6}
$$
Indeed apply the single-kernel transform (9) of the local transform proof. In its second term integrate from $B(t)$ to zero along the remaining loop image. Interchanging the two triangular integrations gives the numerator
$$
     Q(v)+B'(v)\int_1^v Q(t)\left.\partial_U J(-A(t)(U-B(t)))\right|_{U=B(v)}dt .
$$
This is $-L'(v)$ by the [diagonal formula (2)](../scratchpad2/rational-no-centered-pole.md), since $L(v)=-\int_1^v Q(t)J(-A(t)(B(v)-B(t)))\,dt$. This proves (6).

We specify the contributions to $C_0$ so that the signed count of incident terms is fixed. Decompose the simultaneous transport into the original physical germ, a change with small entire horizontal trace, and one with small entire vertical trace, as in Section 3 of the local transform proof. At each based loop use the following rules.

* For an interior loop the original germ contributes the change of its horizontal trace under that loop alone, minus $\mathcal I_\Gamma$ for the original germ. The first change is a multiple of the horizontal period around the unit rim, by the layer logarithm. That period itself equals $\mathcal I_{\rm rim}$ by the same diagonal formula. We can evaluate the latter integral on a contour in an arbitrarily thin collar, avoiding $B^{-1}(y_c)$, since the diagonal derivative is regular and single valued near the rim. Keep it based at $1$ by a short stem. The collar can miss $\sigma$, which is compactly inside. For an exterior loop put the original change entirely in the vertical class.
* Transporting any existing horizontal change keeps its first trace and adds $-\mathcal I_\Gamma$ for that change. Each vertical change stays in the vertical class. These are exact additions, since one argues on the original base chart after each return. The horizontal solution $M$ at the end is the sum specified by this rule.

Across an image piece of a loop the continuation of (6) adds a signed $2\pi i$ times $dL(t(w))/dw$ on the continued inverse branch $B(t(w))=w$. This follows from the Cauchy integral formula in $B(t)$ as local coordinate. The orientation sign is determined by the transverse crossing, with one common convention for all loops. Continue each residue along the remaining image path. All the needed germs continue there by avoidance of the critical and puncture values. Near $y_c$ take bounded angular sectors with the histories fixed. Inverse branches ending at regular parameter points, including critical points of $B$ that are not deleted, contribute primitives with at most algebraic growth. The original undeformed integrals are regular there. These descriptions also give continuation on the punctured terminal disk as needed for Section 2.

There is no pole of $B$ over $y_c$. Under (1), the only deleted preimage is $0$. We treat the stated exception below. For an inverse branch ending at zero write $T=A(t(w))$. For the original germ, on a growing ray,
$$
     L(t(w))=-e^{\alpha T+\beta w}(1+o(1))
                     \quad\text{when }\Re(\alpha T)\ge c|T|,\ c>0 .          \tag{7}
$$
In all directions on bounded angular intervals its modulus is at most
$$
         C_\epsilon\exp\big(\max(0,\Re(\alpha T))+\epsilon|T|\big).
$$
These are the reflected trace estimates at the ordinary end, [equation (6) of the compact path proof](rational-exterior-degree-two.md), with coordinates exchanged. They apply on any fixed access. The ordinary pole of $A$ is simple and $B$ is regular in the sense of holomorphy, with $dB/dT=O(T^{-2})$ even if $B'(0)=0$. In contrast, for a horizontal change the same vertical trace has modulus at most $C e^{C\sqrt{|T|}}$ by the small entire horizontal trace and the ordered diagonal integration estimate. Consequently only the integrals for the original germ can supply (7).

Let $d$ be the local degree of $B$ at zero. There are $d$ inverse branches ending there, with leading coefficients of $T$ in $(w-y_c)^{-1/d}$ distinct and differing by $d$-th roots of unity. Each such inverse branch has a unique lift backwards along the image path, once the local choice is specified. One of them is precisely $\sigma$. A crossing contributes to this particular inverse branch exactly when the point of the parameter loop at that crossing lies on $\sigma$ at the corresponding parameter time. This follows from uniqueness of the lift away from critical values. The signed count for the original germ is therefore, up to the same overall sign,
$$
                   \sum_{\Gamma\ {\rm interior}}
                      \big(\operatorname{wind}_\Gamma(0)
                            -\operatorname{wind}_\Gamma(r_i)\big)
                           = n(0)-n(r_i).                         \tag{8}
$$
Indeed the change of the winding number of a test point moving along $\sigma$ is the signed intersection number. The projected and parameter signs agree by local conformality. The collar contour misses $\sigma$. All interior loop contributions to the original term have the same minus sign before (6). Repeated crossings can be counted separately.

Integrate the continued expression for $C_0$ once near $y_c$. By the claim this primitive is bounded on a small sector. Its terms from (6) are the continued $L$'s with the stated signs, up to constants and a regular germ. If (8) were nonzero, choose a terminal ray and determination on which $\alpha T$ for the branch $\sigma$ has positive real leading coefficient. This is possible by continuing through finitely many turns if necessary. Follow all the other branches at the same time. Their projected growth exponents are strictly smaller by the distinct roots of unity. By (7) the nonzero coefficient on the chosen branch cannot be canceled, a contradiction. This proves (3) when the sole deleted preimage of $y_c$ is zero.

If the additional inverse ends at $s_l$ with $m_l=1$ and $d=1$, then $B'(s_l)\ne0$ and the compact path estimate at this finite end bounds both types of vertical traces by $C\exp(C|w-y_c|^{-1/2})$. The ordinary incident term grows like $\exp(c|w-y_c|^{-1})$ on a suitable ray. Thus (8) still vanishes. The target $s_j$ in (2) is repeated, so the terminal arc $\gamma$ still avoids $y_c$.

## 4. Why the selected lifts cannot supply the required height

Fix one index $i$ and choose a logarithm
$$
                       W=\log\left(\frac{u}{u-r_i}\right)
$$
on the covering disk of the punctured sphere, pulled back by the second projection. For each repeated $s_j$ let $\omega_j$ be its limiting value on the chosen reference approach. This value is omitted since $s_j$ is omitted and the quotient is one-to-one. Equation (3) says that **all** lifts $b$ over $s_j$ sharing measure with any of the first lifts in (2) have this very value, with no shift by $2\pi i$ times a nonzero integer.

We give the mean argument since (2) does not permit an unrestricted sum of Poisson integrals. Use the notation of [Sections 2–4 of the pole count](two-waves-and-one-double-exterior-map-pole.md). Thus $h_j$ denotes $\log^+(1/|u-j|)$ for a finite puncture of $u$, with the same notation for $t$, and $h_\infty$ denotes $\log^+$ of the modulus. Use
$$
 D_1=\log\frac1{1-|\xi|^2},\quad D_2=\log\frac1{1-|\eta|^2},\qquad
 E=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2),
$$
where the harmonic $P_l$ control compact access lengths as there. Let $\mathcal E$ be (4) in that proof. In particular, on a conformal disk onto a component of $H_a>A_0$ centered at any $x$, with $A_0$ a large fixed cutoff, the estimates in its Section 2 give
$$
 \sup_\rho\langle E^2\rangle_\rho\le C\mathcal E(x),\qquad
 \sup_\rho\langle h_0(u)\rangle_\rho\le h_0(u(x))+C\mathcal E(x).   \tag{9}
$$
Use brackets for circular means on this conformal disk for now. The second estimate follows from the limiting estimate by subharmonicity. Replacing zero by $r_i$ in that estimate is allowed up to a bounded error by harmonicity of $\log|u/(u-r_i)|$.

Everywhere on the original disk
$$
          \log^+|W|\le C E+C\log(2+h_0(u)+h_{r_i}(u)).              \tag{10}
$$
Indeed integrate $du/u-du/(u-r_i)$ from the base. In the compact core the differential is bounded and the log of the length is at most $CE$ by the [compact prefix estimate](paired-cusps-of-a-common-zero-curve.md#2-estimates-before-taking-boundary-values). Include the turns at the cutoff circles in this bound. On a radial last segment the two listed ends cost at most their heights plus a constant, and the differential is regular near every other puncture including infinity. This proves (10). Equations (9) and Jensen's inequality bound the means of $\log^+|W|$ on the conformal disk by $C\mathcal E_1(x)$ where
$$
                   \mathcal E_1=\mathcal E+\log(2+h_{r_i}(u)).
$$

On this disk let $v_b=(V_b-A_1)^+$ and $p_b$ be its least harmonic majorant as in (8)–(10) of the pole count. For the selected lifts over $s_j$,
$$
   \sum_{b\ {\rm selected}}v_b
          \le C+\log^+\frac1{|W-\omega_j|}.                       \tag{11}
$$
Indeed their positive supports are disjoint. On each, the height agrees with $h_{s_j}(u)$ up to a uniform constant, while $W-\omega_j$ is a simple local coordinate with the same expansion on all these lifts. Choose $A_1$ large enough for that comparison. By monotone convergence of the means and harmonicity of $\log|W-\omega_j|$,
$$
   \sum_{b\ {\rm selected}}p_b(x)
         \le C\mathcal E_1(x)+\log^+\frac1{|W(x)-\omega_j|}.       \tag{12}
$$
In detail, the mean of the negative part of that logarithm equals the mean of its positive part minus its value at $x$. Equations (9)–(10) bound the first mean.

Retain only these lifts when transferring (2) to the conformal disk, as in Section 3 of the pole count. The singular part of $H_a$ there is represented by $H_a-A_0$ and that of $V_b$ is bounded by $p_b$. Restriction of the positive summands of $H_a$ and summation of their singular parts thus give from (12), uniformly on the original disk,
$$
      h_0(t)\le C\mathcal E_1+
               \sum_{j:m_j\ge2}\frac{m_j-1}{2}
                            \log^+\frac1{|W-\omega_j|}.            \tag{13}
$$
The bounded part outside the lifted components is absorbed by the constant.

Finally take circular means on the original disk centered on the real arc. Write $M_0=\langle h_\infty(t)\rangle$. Section 4 of the pole count gives $M_0\to\infty$, means $M_0+O(1)$ for each puncture height of $t,u$, and $\langle\mathcal E\rangle=O(\log^2(3+M_0))$. Jensen's inequality gives the same last bound for $\mathcal E_1$. By (10) the mean of $\log^+|W|$ is $o(M_0)$. As in (12), omission of each $\omega_j$ makes the mean of its corresponding negative logarithm $o(M_0)$ as well. The left side of (13) has mean $M_0+O(1)$, a contradiction. This proves the theorem.

**What worked.** The pole order controls the radius estimate in the transform. Its precise value no longer matters in the last mean comparison. The crossing calculation (6)–(8) converts a possible lifted partner into a specified omitted logarithm, whose mean height is too small. The [checks](check_winding_selection.py) cover the transform identity, signed intersections, period selection and examples.

**Scope.** The argument assumes a single rational exterior parametrization. It does not cover a pole at zero or the stated exceptional coincidences in general. No assumption of this kind is made about the competitor.
