# A sine test at an intermediate pole

We sharpen the [rational image theorem](rational-images-of-several-disks.md). Keep its hypotheses and notation, including (1)–(3). Use $p=k^2/4$.

**Theorem.** In the necessary condition (5) there, both neighbors $B_j$ must satisfy
$$
                 c_{B_j}>0\ \text{real},\qquad
                   k\sqrt{c_{B_j}}\in\pi\mathbb N,\quad j=1,2 .           \tag{1}
$$
This includes opposite waves, with the same neighbor for both. In particular if none of the coefficients at any pole is positive real, **every pair of distinct directions works at every frequency**. In the two-disk example there both coefficients and their conjugates are negative, since both step derivatives are negative and the outer derivatives are positive. Thus the restriction to $k\le5$ for opposite waves can be removed altogether.

**Corollary.** In the [one-parameter variation of the residues](varying-all-residues-by-one-factor.md), the exceptional parameters for the simultaneous conclusion at **all** positive frequencies form a finite set on each compact interval avoiding first-step zeros. If the first coefficients at $s=0$ are nonzero, every sufficiently small nonzero $s$ works simultaneously for all pairs and all frequencies. In fact Section 1 there already gives these assertions for the geometric hypotheses. In (3) there, $\Im c_B(s)$ is a nonzero polynomial of degree at most four by the independence (2) there and $A\ne0$. Exclude its real roots at each neighbor of each pole. This adds only finitely many parameters independent of frequency.

The proof uses the powers multiplying the largest exponentials in a change after one turn. For opposite waves we will need to continue a common zero through a half-turn in a square root variable. The bounds needed for this continuation will be proved on the selected scales even when the earlier angles are unbounded.

## 1. The leading power

Assume a distinct match. Use Sections 2–4 of the rational image theorem up to (14), including the estimates for any signed field with coefficients $\alpha,\beta$. At the fixed partner write
$$
 v=\log X,\qquad S=e^{v/2},\qquad U=e^{R/2},\qquad S_c=e^{v_c/2}.
$$
Here $R=\Re v_c\to\infty$, $\Im v_c=o(R)$ and $\tau/U\to\lambda>0$. Pass to a subsequence with $S_c/U\to\omega_0$. Then $\omega_0^2=\omega$ in the notation there. Set $a_*=\lambda\zeta/\omega_0$, so the available zeros in (7) there for bounded offsets have $T=a_*S+o(U)$, with the specified logarithms. For each signed field the maximal coefficient in (14) there occurs at just one neighbor $B$, since the $b_B$ are distinct. Put
$$
                \gamma=\alpha a_*,\qquad \gamma^2=4\kappa_B .
$$
All the other nonzero changes for this field have $2\sqrt{\kappa_{B'}}$ equal to a real multiple of $\gamma$ of modulus strictly smaller than one, by (13) there.

By [the intermediate pole calculation](passing-through-one-intermediate-pole.md) the function $Q_B$ is a polynomial plus a convergent series $\sum_{j\ge0} A_j X^{\nu-j}$, where $A_0\ne0$, $\nu=n+1/2$, $n\in\mathbb Z$, and $\Phi_\nu(-pc_B)=0$. We claim that for $|S|$ large
$$
 D_{B,1}(S^2)= e^{\gamma S}S^n P(1/S)
                           - e^{-\gamma S}(-S)^n P(-1/S),                 \tag{2}
$$
where $P$ is holomorphic near zero and $P(0)\ne0$. Neither $P$ nor $n$ depends on the selected scale. Use $u=S\sqrt{-p(C(S^2)-b_B)}$ with $2u=\gamma S+O(1/S)$. The integral of each monomial in the change is
$$
                      -2 A_j S^{2(\nu-j)}\Phi_{\nu-j}(u^2)
$$
by the unit-turn calculation there. For an integer $l$ set $m=\max(l,-l-1)$. The part multiplying $e^{2u}$ in $\Phi_{l+1/2}(u^2)$ equals
$$
 \frac{\Gamma(l+3/2)}{2\sqrt\pi}\,u^{-l-1}
        \sum_{h=0}^m\frac{(-1)^h(m+h)!}{h!(m-h)!(4u)^h}.                 \tag{3}
$$
The other part is obtained by replacing $u$ by $-u$ including in the exponential. To verify this, start at $l=-1,0$ with $\cosh(2u),\sinh(2u)/(2u)$ and use
$\Phi_{\mu-1}(t)=\Phi_\mu(t)+t\Phi_{\mu+1}(t)/(\mu(\mu+1))$
in either direction. The identity follows by matching series coefficients, and substitution of the finite sums gives (3) by induction.

With $l=n-j$ the leading power after multiplication is $S^{n-j}$. The series of individual positive-exponential parts converges normally after removing $e^{\gamma S}S^n$ near infinity. Indeed for $l=-m-1$ the absolute gamma factor is $\sqrt\pi\,4^m m!/(2m)!$, and $(m+h)!/(h!(m-h)!)\le4^m m!$ by the binomial bound. Thus the total coefficient loss is at most geometric in $j$, as is $|A_j|$. The $j=0,h=0$ term is the unique leading one. Each original monomial contribution is odd in $S$. This proves (2).

## 2. The zero equation on growing sectors

Write $Y(S^2)=y_0+O(S^{-2})$ for the final finite physical coordinate. On any fixed small disk of offsets in $v-v_c$ with $\Re(\gamma S)\ge\delta U$ for fixed $\delta>0$, the field has the following form for $T$ comparable in size to $U$ on the specified lifts with bounded log displacements:
$$
  U_\alpha(T,Y(S^2))=
    e^{\alpha T+\beta Y(S^2)}
       +e^{\gamma S}S^n\big(P_U(S,T)+O(e^{-cU})\big).                    \tag{4}
$$
We use $U$ for the scale, $U_\alpha$ for the total field. The functions $P_U$ continue holomorphically over a full annulus of $S$ with $|S|\asymp U$ and $|T|\le C U$, and there
$$
                          P_U(S,T)=P_*+O(1/U),\qquad P_*\ne0 .             \tag{5}
$$
One can prescribe the fixed inner and outer factors of the annulus and the bound $C$ first, containing the disk under consideration. The positive $c$ can depend on the disk. We verify the exponential accuracy, since a mere asymptotic expansion would not suffice for the continuation below.

Take a segment $S'=S-\theta t$, $0\le t\le\epsilon U$, with $\theta=\bar\gamma/|\gamma|$, oriented toward $S$. Choose $\epsilon$ small enough to avoid zero on the enlarged annulus and to keep $\Re(\gamma S')>\delta U/2$ on the growing disk. We first recover the trace $g$ at $C$ from (12) of the intermediate pole calculation. In that equation with one turn, integrate from $(S')^2$ backwards along the segment to $S_0^2$ with $S_0=S-\theta\epsilon U$, then radially inward by a fixed large factor, around once and back on the other lift, returning along the segment. Rearranging gives on the segment, with $L$ as in (1) there but basepoint $S_0^2$,
$$
                 L_{C,A}g((S')^2)=D_{B,1}((S')^2)+\text{error}.           \tag{6}
$$
Here $A(X)=X$. At each endpoint the error has modulus at most $\exp(\Re(\gamma S)-c_0 U)$ for some $c_0>0$. In fact (9) of the rational image theorem bounds the log of $h$ on the incoming radial portion by $\Re(\gamma S_0)+o(U)$ and on the returned portion and returned segment by $o(U)$. These bounds hold for $g$ by the same radial estimate in Section 4 there. On the inner circle use the fixed-history bound with a sufficiently large inward factor. All kernels integrated against $dC$ on the detour cost bounded factors since $C-b_C=O(U^{-2})$ throughout and $|A|=O(U^2)$. The other changes are exponentially smaller by (2) and the strict gap of the exponents. The negative exponential of (2) can also be discarded at this accuracy. This proves (6) with only $e^{\gamma S'}(S')^n P(1/S')$ on the right besides the error.

Next invert (5) of the intermediate pole calculation to recover $h$ from $g$, keeping only the segment in its integral. The earlier portion up to $S_0$ costs at most $\exp(\Re(\gamma S)-c_1 U)$ by the same radial estimate and the fixed-history bound closer to the cutoff. Finally use the characteristic formula for the scattered part with the vertical segment retained. The horizontal scattered part, the anchor and the kernels on earlier paths cost at most polynomial factors times $\exp(O(R+\sqrt U))$ apart from the previous vertical trace cost. The vertical prefix again stops at $S_0$ and hence has a strict exponential loss. The incident vertical trace on the segment is bounded.

For the claimed analytic approximant, perform exactly these three segment operations with the stated positive exponential input and no errors. In (6) the integral kernel in $S'$ has modulus $O(1/U)$ since the differentiated coordinate has derivative $O(U^{-3})$ and the other is $O(U^2)$. In the next operations the bounds are $O(U^{-3})$ for the regular integral in (5) there and $O(U^{-2})$ for the last kernel. These bounds hold over the entire annulus. The operators and required inverses cost bounded factors by ordered integration on the segment. After division by $e^{\gamma S'}(S')^n$ they differ from their leading signs by $O(1/U)$ in supremum operator norm, since the ratios for earlier points contain $e^{-|\gamma|\Delta t}$ times bounded powers. Thus (5) follows with $P_*=\pm P(0)$. Holomorphy follows from ordered integration in fixed offsets and convergence on the enlarged annulus. This proves (4)–(5).

## 3. Comparing the powers

For nonparallel directions choose signed fields growing on a common small disk of offsets. At the available zeros, taking logarithms in (4) gives
$$
       \alpha_j (T-a_* S)= n_j\log S + b_j+2\pi i m_j+o(1),               \tag{7}
$$
where $b_j$ is fixed, $m_j$ an integer, and $\log S=v/2$. Only the integers may depend on the particular zero at this scale, apart from the uniform error. Divide by $\alpha_j$ and subtract. The two integer terms now range over a discrete lattice since $\alpha_1/\alpha_2$ is nonreal. The available offsets are $o(1)$-dense by (7) in the rational image theorem. Subtract the lattice relation at one available offset from that at all the others. It follows that $(n_1/\alpha_1-n_2/\alpha_2)(w-w_0)/2$ belongs to this closed lattice for every $w$ in the disk and any fixed $w_0$ there. Connectedness gives $n_1/\alpha_1=n_2/\alpha_2$, hence both integers vanish.

Now suppose the directions are opposite. Choose the two outgoing fields with coefficients $\pm(\alpha,\beta)$. For the positive sign choose a growing disk and one available zero within it, passing to a subsequence with offset converging in its interior. Its scalar root is simple by (4)–(5) and Cauchy's estimates in $T$. On a smaller disk around the limiting offset it gives a common graph exponentially close to
$$
        T=g_U(S)=a_* S+(n_+/\alpha)\log S + b_U+O(1/U),                  \tag{8}
$$
where $\Re(\alpha b_U)$ is fixed and $b_U=o(U)$. The approximant in (8) is holomorphic on the lifted annulus with any required fixed angular extent. Indeed choose $\alpha b_U$ to be the logarithm of $-P_*e^{-\beta y_0}$ with the integer from the chosen root in (7). The estimate $b_U=o(U)$ follows from $T-a_*S=o(U)$ and $|v|=O(R)$. Omit the error in (4), substitute (8) before its $O(1/U)$ term, and solve for the remaining displacement in a small fixed disk by Rouché's theorem. The limiting scalar equation has a simple zero at displacement zero by (5). The same comparison with the error retained on the growing disk gives the exponentially close true graph. It is common since the original joint zero curve there has dimension one and lies in the simple scalar graph.

We verify in Section 4 below that on this sequence the common graph continues at some nearby radius through a half-turn in $S$, still exponentially close to (8). On the opposite ray the negative sign grows. Apply (4) for that sign at the continued zero. Its maximal neighbor is the same by (14) of the rational image theorem, since $\alpha^2=(-\alpha)^2$. Thus
$$
       \Re(-\alpha(T-a_*S))= n_-\log|S|+O(1).
$$
Equation (8) makes the left side $-n_+\log|S|+O(1)$. It follows that $n_-=-n_+$.

## 4. Justifying the half-turn on the selected scales

Use $W=U_+-\overline{U_-}$, with conjugation on the physical plane before continuation. Its incident terms cancel. It is nonzero by the incoming and outgoing radiation argument in Section 2 of the rational image theorem. In the coordinates $T,S$ it satisfies
$$
                     W_{TS}=-p\frac{d}{dS}Y(S^2)\, W .
$$
The coefficient is $O(U^{-3})$ on the annulus. We show that on the product of annuli in the comparison, allowing any fixed enlarged factors and bounded angular offsets,
$$
                           \log^+|W|\le C U^{3/4}.                        \tag{9}
$$
We also need a lower bound on a fixed nonzero holomorphic function as we go out to these possibly rotating annuli.

First apply (10) of the rational image theorem to $W$. The incident term disappears. On every compact disk of offsets in $v-v_c$ the final trace $h_W$ satisfies $\log^+|h_W|\le C U^{3/4}$. In fact the cost up to $\Re v=1.5H$ is $O(1+R+e^{0.75H})$ in positive logarithm, and the rest of the integral is absorbed in the path maximum exactly as there. To reach a good horizontal or vertical line use the paths in Section 3 there with any sufficiently large fixed last scale. The bound fills the intervening rectangles by the maximum principle. The same estimate holds **along the entire chosen paths**, including the prefixes. Consequently (5) of the intermediate pole calculation gives this bound for $g_W$ on good lines by using these paths, then throughout by the maximum principle. All statements here refer to fixed lifts with earlier turns counted by $|\Im v_c|=o(R)$.

For $W$ the intermediate pole lemma for **one** turn applies by the preceding estimate, with no coefficient condition. Thus $g_W$ satisfies (6) there. On the circle $\Re v=R$ start with a full interval of angles about $\Im v_c$ and use this inequality to advance by periods. More explicitly if $M$ bounds the preceding turn, a value a distance $s$ into the next is bounded by $(1+2\pi C)M+C\int_0^s|g_W|\,dt$. Gronwall costs a fixed factor per turn. The same argument works backwards. Hence on this vertical line
$$
                  \log^+ |g_W|\le C(U^{3/4}+|\Im v|).
$$
On the cutoff line the bound follows from (8) there. It persists throughout the intervening strip, allowing a larger constant. For clarity put $x=\Re v-\log a$, $y=\Im v$, $L=R-\log a$, where $a$ is the cutoff. The harmonic function
$$
                   C'(U^{3/4}+L+(y^2+x(L-x))/L)
$$
dominates the two side bounds and, on sufficiently distant horizontal edges, also the global estimate (8) there. The maximum principle therefore gives a bound $O(U^{3/4})$ for $|y|=O(R)$ in positive logarithm. Use the same argument with $R$ increased by any fixed constant using the initial compact offset disks. Invert (5) there along cutoff turns and a radius. The inverse has bounded reciprocal kernel, giving the same bound for $h_W$. The horizontal trace of $W$ costs $O(1+R+\sqrt U)$ in positive logarithm and the whole physical vertical path stays bounded. The characteristic formula proves (9), also **inward** to fixed large cutoffs in the two coordinates for $|\arg T|+|\arg S|=O(R)$.

Here are the details of the lower bound needed to use [the half-turn proof](carrying-a-zero-graph-through-a-half-turn.md). The central lifted angles of $T$ and $S$ may drift independently by $o(R)$. We avoid any fixed choice of their lift difference. On a product of disks of small fixed radii in the two logarithms, centered within bounded offsets of the chosen scales, we have
$$
                         \sup\log|W|\ge -o(U).                            \tag{10}
$$
Otherwise the log modulus would be $\le-cU$ there along a subsequence. Work in the two rectangles of the logarithms from fixed large cutoffs to $\log U+C_0$, with $|\Im|\le 2R$, where $C_0$ is a sufficiently large fixed constant. The upper bound throughout is $C U^{3/4}$ by (9) and its inward version. Join the starting disks to a fixed pair of interior points with $W\ne0$ by chains in the rectangles, one variable at a time. Only $O(\log R)$ disks are needed in each variable. Indeed grow the radii geometrically with distance from the right edge to a small fixed fraction of the width, adjust the imaginary part by $o(R)$ there, then decrease geometrically approaching the left edge. Use quadrupled disks inside the rectangles and the preceding disk inside the double of the next, subdividing each doubling into boundedly many steps. The three-circle inequality at radii $1,2,4$ times the next radius loses at most a factor two in the deficit from the common upper bound per step. This propagates a deficit of at least $cU/R^C$ to the fixed pair, which contradicts nonvanishing. This proves (10).

For completeness apply the rest of Sections 2–3 of the half-turn proof as follows. On the approximate graph (8) the restriction of $W$ is exponentially small on the starting disk by (9), Cauchy's estimate and agreement with the true graph. By (9) this propagates by a fixed chain of scaled disks to the entire required compact lifted portion of the annulus, with a reduced positive exponential constant. On each small fixed scaled disk the supremum log modulus of $W_T$ on the graph is at least $-o(U)$. Otherwise both data are exponentially small there. Integrating the mixed equation in the two variables from the graph as in Section 2 of that proof gives an exponentially small bound on a product of smaller scaled disks, contradicting (10). The double integral norm is $O(U^{-1})$ here and $g_U'=a_*+o(1)$ by (8) and Cauchy's estimate.

Choose a radial interval inside the starting disk and lift the half-annulus over it. The Jensen and Blaschke estimate (8) of the half-turn proof now applies. In a finite cover by scaled disks the number of zeros of the transverse derivative on smaller disks is $o(U)$ by the preceding lower bound and (9). Each Blaschke factor contributes a bounded integral of its worst negative logarithm over the radial interval, and the zero-free factor costs $o(U)$ there by Harnack. Thus one radius gives a lower modulus bound $\exp(-o(U))$ all along its arc. Rouché's theorem about (8), with exponentially small radius dominating the exponentially small residual divided by this lower bound, continues the simple root of $W$. All the signed fields vanish on that graph by continuation from the starting disk. This justifies the step in Section 3, without any bound independent of scale on the earlier winding numbers.

## 5. Two half-integer orders

It remains to show that $\Phi_{1/2+n}$ and $\Phi_{1/2-n}$ have no common zero when $n$ is a positive integer. We give an elementary proof. Write a putative zero as $-x^2/4$, $x\ne0$. Define
$$
 f_n(x)=x^{n+1}\Phi_{n+1/2}(-x^2/4)/(2n+1)!!,\qquad
 g_n(x)=-(2n-1)!!\,x^{-n}\Phi_{-n-1/2}(-x^2/4),
$$
using $(-1)!!=1$ and $n\ge0$. Thus $f_0=\sin x$, $g_0=-\cos x$. Both functions $y=f_n,g_n$ solve
$$
              y''+(1-n(n+1)/x^2)y=0,\qquad y'+ny/x=y_{n-1}
                       \quad(n\ge1)
$$
by the series, with the differential equation valid also at $n=0$. Here $y_{n-1}$ denotes the same family one index lower. Any nonzero zero of $f_n$ is real. Indeed $F(t)=f_n(xt)$ vanishes at $0,1$ and
$$
     x^2\int_0^1|F|^2=\int_0^1 (|F'|^2+n(n+1)|F|^2/t^2)>0
$$
by integration by parts. We may take $x>0$ by parity. Our two vanishing conditions now say $f_n(x)=g_{n-1}(x)=0$.

The function $M_n=f_n^2+g_n^2$ is a polynomial in $x^{-2}$ with constant one. Indeed $f_n+i g_n$ is $e^{ix}$ times a polynomial in $1/x$ of degree at most $n$, with leading constant of modulus one, by applying $y_n=(n/x)y_{n-1}-y_{n-1}'$ successively from $-i e^{ix}$. Use conjugation for real $x$ and parity. Write $M_n=\sum_{j=0}^n a_j x^{-2j}$. The equation for $y$ gives, with $V=1-n(n+1)/x^2$,
$$
         M_n'''+4V M_n'+2V'M_n=0,\qquad
   a_{j+1}=\frac{(2j+1)(n(n+1)-j(j+1))}{2(j+1)}\,a_j\quad(0\le j<n).
$$
All coefficients are positive. Therefore $(x^{2n} M_n)'>0$ for $x>0$. But this derivative equals $2x^{2n}(f_nf_{n-1}+g_n g_{n-1})$, impossible at the proposed common zero.

Consequently in the opposite case Section 3 forces $n_+=n_-=0$ too. In both cases the leading order is $\nu=1/2$, and $\Phi_{1/2}(-pc_B)=\sin(k\sqrt{c_B})/(k\sqrt{c_B})$. Its zeros give exactly (1), completing the proof.

**What worked.** The square root makes the powers integral. Nonparallel phases give a discrete lattice, while the opposite phases give opposite powers at the very same neighbor. The polynomial identity in Section 5 excludes all nonzero opposite powers. [Checks](check_sine_test.py) verify the finite exponential expansions, the derivative relations and the positivity recurrence.

**Scope.** Condition (1) is necessary. This argument does not decide what happens at its positive real resonances when the remaining geometric tests also pass.
