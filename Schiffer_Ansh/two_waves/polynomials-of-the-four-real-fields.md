# Polynomial tests for two prescribed plane waves using only the region of disagreement

Let $k>0$, $n\ge2$. Fix two distinct unit incident directions $a,b$ and a nonempty bounded sound-soft obstacle $D$ with $C^2$ boundary and connected exterior, allowing disconnected material. Write $U_a,U_b$ for the two total fields. The four real fields are
$$
          \Re U_a,\quad \Im U_a,\quad \Re U_b,\quad \Im U_b.          \tag{1}
$$
All assertions about identities on an open set require only a nonempty exterior open set.

**Theorem 1.** No nonzero polynomial with constant complex coefficients in the four fields (1) vanishes on an open set. This includes $b=-a$ and polynomials mixing different degrees.

There are stronger statements with variable coefficients. For a subgroup $\Gamma$ of the additive group $\mathbb R^n$, allow finite sums of $e_\gamma(x)=\exp(ik\gamma\cdot x)$, $\gamma\in\Gamma$, and their quotients with nonzero denominator. Denote this field of coefficients by $\mathcal F_\Gamma$. The frequencies here need not be unit vectors. Clear denominators when testing an identity.

1. **All four** fields remain algebraically independent over $\mathcal F_\Gamma$ if the rational span of $\Gamma$ does not contain both $a$ and $b$. For nonparallel incidences one can therefore use arbitrary frequencies along any one fixed line. For opposite incidences any line other than their common axis works.
2. Over $\mathcal F_{\mathbb R^n}$, **any three** independent linear combinations of (1) are algebraically independent. The three coefficient rows can themselves have entries in this field, provided the matrix has rank three over the field.
3. Write $F_a,F_b$ for the two complex far fields. All four are algebraically independent even over $\mathcal F_{\mathbb R^n}$ if the ratio $F_b/F_a$ on $F_a\ne0$ is contained in no real polynomial curve in the complex plane. Precisely, no nonzero real polynomial in its real and imaginary parts may vanish identically there. A sufficient condition is real differential rank two at one point.

**Theorem 2.** Suppose $D,D'$ are distinct obstacles with identical full complex far-field patterns at both prescribed directions. Let $G$ be the unbounded component of the common exterior. Take any nonempty connected component $C$ of $E_D\setminus\overline G$ or $E_{D'}\setminus\overline G$, where $E_D$ denotes the open exterior. Define
$$
       X=\{u\in H^1_0(C;\mathbb R):\Delta u+k^2u=0\},\qquad h=\dim X .
$$
For any real basis $f_1,\ldots,f_h$ of $X$ and integer $M\ge1$, take all monomials
$$
                 f_1^{j_1}\cdots f_h^{j_h},\qquad
                         j_i\ge0,\quad\sum_i j_i\le M.              \tag{2}
$$
Include 1. Their span on any nonempty open part of $C$ has dimension at least
$$
 \begin{array}{c|c}
  \text{coefficient field} & \text{dimension at least}\\ \hline
  \mathbb C\ \text{or any }\mathcal F_\Gamma
     \text{ as in Theorem 1, part 1} & \binom{M+4}{4}\\
  \mathcal F_{\mathbb R^n} & \binom{M+3}{3}.
 \end{array}                                                       \tag{3}
$$
If $h=4$ and any polynomial relation holds in a basis with coefficients supported at finitely many frequencies, then (9) below gives an explicit finite list of possible incident pairs from just these frequencies and the degree. If their diameter is less than 1 in the normalization of $e_\gamma$, the list is empty.

In particular, if $h=4$, **one** nontrivial polynomial relation with constant coefficients in any basis rules out a match, regardless of the degree. A relation in just three independent basis combinations rules it out even with arbitrary finite exponential sums as coefficients. For $h=4$, a relation in all four with coefficients supported on the line $\mathbb R v$, $v\ne0$, forces the prescribed pair to be opposite and parallel to $v$. Two such relations on distinct lines exclude every pair.

These are tests inside one bounded region. They allow other components anywhere and need no analytic continuation of the walls. They strengthen the four-dimensional multiplicity requirement. In particular, knowing that the gap has a four-dimensional eigenspace is insufficient for passing the tests.

## 1. A family of planes in four-dimensional space

Complexify the four coordinates by the invertible constant change from (1) to
$$
     U=(U_a,U_b,\overline{U_a},\overline{U_b}),\qquad
     Z=(e_a,e_b,e_{-a},e_{-b}).
$$
Put $\sigma=(n-1)/2$ and for each observation direction $\theta$ set
$$
  v_\theta=(F_a(\theta),F_b(\theta),0,0),\qquad
  w_\theta=(0,0,\overline{F_a(\theta)},\overline{F_b(\theta)}).
$$
Along $x=r\theta$, the exterior expansion gives
$$
          U=Z+r^{-\sigma}\big(e^{ikr}v_\theta+e^{-ikr}w_\theta
                                             +O(r^{-1})\big).      \tag{4}
$$
Let $L_\theta$ be the complex span of $v_\theta,w_\theta$ where $F_a\ne0$.

The patterns are independent. Indeed a dependence would make a nonzero combination of the incident plane waves vanish on the entire boundary, by Rellich's lemma and the Dirichlet condition. Division by one exponential leaves a function constant on each line perpendicular to $a-b$. Following the line through any material point to an endpoint makes it zero throughout the material, which is impossible. In particular the ratio $F_b/F_a$ takes infinitely many values on every open patch where defined by real analyticity.

**Lemma.** For any complex linear map $T:\mathbb C^4\to\mathbb C^3$ onto $\mathbb C^3$, a polynomial vanishing on all $T L_\theta$ is identically zero.

Indeed for two different ratios the two planes $L_\theta$ have zero intersection and together span $\mathbb C^4$. Thus at most one distinct plane can meet the kernel line of $T$ nontrivially. All the others map to planes of dimension two, and no two of these images can coincide since together they span $\mathbb C^3$. A polynomial vanishing on a plane of dimension two in $\mathbb C^3$ is divisible by its linear defining equation, by changing coordinates. Infinitely many distinct factors are impossible for a nonzero polynomial.

If the hypothesis of part 3 holds, even before projection no nonzero polynomial vanishes on the union of the $L_\theta$. In fact write $R=F_b/F_a$ and substitute $(s,sR,t,t\bar R)$ in such a polynomial. Each coefficient in $s,t$ is a polynomial in $R,\bar R$ which must vanish for all these ratios. By the hypothesis all such coefficient polynomials vanish identically, since $R,\bar R$ are an invertible linear change from the real and imaginary parts. Distinct original monomials give distinct monomials in $s,t,R,\bar R$, proving the assertion.

## 2. The first nonzero Taylor terms

Let $P(x,Y)$ be a nonzero polynomial in four variables $Y$ with finite exponential sums as coefficients. Suppose $P(x,U(x))=0$ on an open set, hence throughout the exterior by real analyticity. In the formal polynomial identity
$$
              P(x,Z(x)+y)=\sum_{j=0}^{M} H_j(x,y)                   \tag{5}
$$
let $H_j$ be homogeneous of degree $j$ in $y$. Each coefficient is again a finite exponential sum. Let $l$ be the smallest index for which $H_l$ is nonzero as a polynomial with coefficient functions. Such an index exists since translation is invertible. We claim that
$$
                 H_l(x,y)=0\qquad(x\in\mathbb R^n,\ y\in L_\theta)
                     \quad\text{for every eligible }\theta .       \tag{6}
$$

Indeed multiply the identity at $r\theta$ by $r^{l\sigma}$ and use (4). The coefficients are bounded on real space, so
$$
     H_l(r\theta,e^{ikr}v_\theta+e^{-ikr}w_\theta)=o(1).
$$
The left side is a finite sum of exponentials of $ikr(\gamma\cdot\theta+2j-l)$, where $\gamma$ runs through the grouped frequencies of $H_l$ and $0\le j\le l$ counts factors from $v_\theta$. Distinct pairs $(\gamma,j)$ give distinct real frequencies for $\theta$ outside finitely many proper hyperplane sections of the sphere. At every such $\theta$ all the grouped coefficients are zero, by averaging against each conjugate exponential on $[0,R]$ and letting $R\to\infty$. By continuity the coefficients vanish for every $\theta$. We may therefore restore the factors $e_\gamma(x)$ with arbitrary $x$ and replace the two radial phases by arbitrary complex numbers $s,t$, giving (6). This argument treats exact coincidences among the incident frequencies by grouping them *before* taking the ray.

For part 2 apply the calculation to a putative polynomial in $T(x)U$, where $T$ has three independent rows, and clear all denominators. After translating by $T(x)Z(x)$ its first nonzero homogeneous term has the form $H_l(x,y)=Q_l(x,T(x)y)$. It is nonzero since $T(x)$ is onto on a dense open set. Choose $x$ there at which $Q_l$ is nonzero. This contradicts (6) by the lemma. Part 3 follows immediately from (6) without projection.

## 3. A finite list of directions from one identity

Here is a more precise version of part 1. Suppose the coefficients of $P$ use a finite frequency set $S\subset\mathbb R^n$, and its degree in the four fields is at most $M$. All frequencies are normalized as in $e_\gamma$. Form the set of integer rows
$$
  \mathcal R(a,b)=\{(p,q)\in\mathbb Z^2:\ |p|+|q|\le 2M,\
                                     pa+qb\in S-S\}.               \tag{7}
$$
**A necessary condition for an identity is $\operatorname{rank}\mathcal R(a,b)=2$.** The rank is over the rationals or equivalently over the reals. For $M=0$ an identity is already impossible by independence of distinct exponentials.

To prove the claim, suppose otherwise and take a nonzero real vector $(\alpha,\beta)$ annihilating every row. In place of $Z$ in (5) insert the vector
$$
       Z_\tau=(e^{\alpha\tau}e_a,e^{\beta\tau}e_b,
               e^{-\alpha\tau}e_{-a},e^{-\beta\tau}e_{-b}).
$$
For each fixed $y$-monomial, every exponential in its coefficient before this change has frequency $\gamma+m a+n' b$ with $\gamma\in S$ and $|m|+|n'|\le M$. Under the change it acquires the factor $\exp(\tau(m\alpha+n'\beta))$. Whenever two frequencies coincide, the difference of their integer pairs belongs to (7), so both terms acquire **the same factor**. All zero coefficients of degrees below $l$ remain zero for every $\tau$. We know $l\ge1$ since (6) excludes a nonzero term of degree zero.

Differentiate the degree $l-1$ terms at $\tau=0$. Only the first variation of the center in $H_l$ contributes, so
$$
       c(x)\cdot\nabla_y H_l(x,y)=0,\qquad
       c(x)=(\alpha e_a,\beta e_b,-\alpha e_{-a},-\beta e_{-b}).    \tag{8}
$$
This is an ordinary polynomial directional derivative, without conjugation. Choose $x$ for which $H_l(x,\cdot)$ is nonzero. Since $c(x)\ne0$, equation (8) makes that polynomial constant on every line parallel to $c(x)$, hence a polynomial on the three-dimensional quotient by this line. Equation (6) contradicts the lemma of Section 1 on this quotient. This proves the rank claim.

For a polynomial over $\mathcal F_\Gamma$ clear denominators, so $S\subset\Gamma$. Two independent integer rows in (7) put both $a,b$ in the rational span of $\Gamma$, proving part 1. Taking $\Gamma=\{0\}$ proves the constant-coefficient assertion for all pairs. In particular, when $b=-a$, integer multiples of $(1,1)$ may always occur in (7), but they have only rank one.

The promised list is explicit. Choose two integer rows $(p,q),(r,s)$ of length at most $2M$ in the sum norm with $ps-qr\ne0$. For any $\delta,\epsilon\in S-S$ include the pair
$$
        a=\frac{s\delta-q\epsilon}{ps-qr},\qquad
        b=\frac{p\epsilon-r\delta}{ps-qr}                           \tag{9}
$$
if the two vectors are distinct and have unit length. This is a finite calculation even if the coefficients of $P$ are unknown. With $b=-a$ it suffices to test $a=\delta/j$ with $0<|j|\le 2M$ an integer. In particular an opposite pair is impossible if no two frequencies in $S$ have a positive integer distance at most $2M$.

**A direction-free exclusion.** If $\operatorname{diam} S<1$, the list is empty for every $M$. In fact $|pa+qb|<1$ implies $\big||p|-|q|\big|<1$, hence $|p|=|q|$ by integrality. Two independent rows then require both $|a+b|<1$ and $|a-b|<1$, contrary to the sum of their squares being four. In unscaled frequency coordinates this says the support must have diameter at least $k$. The numerical threshold 1 cannot be increased using the row test alone. For instance $S=\{0,a,b\}$ with $|a-b|=1$ has diameter 1 and supplies the two coordinate rows. This is a statement about the necessary arithmetic test only.

## 4. Applying the tests to one region

Take, for instance, $C\subset E_D$. The total fields of $D$ vanish on $\partial C$. Indeed they vanish on their own wall, and on the boundary of $G$ in $E_D$ they agree by exterior uniqueness and continuity with the zero traces of the other obstacle. They are in $H^1(C)$ by boundary regularity, and each real component $u$ belongs to $H^1_0(C)$ by approximating it with $(u-t)_+-(-u-t)_+$ as $t\downarrow0$. These approximants are supported away from $\partial C$ by continuity, and the gradients converge in $L^2$ since $\nabla u=0$ almost everywhere on the zero set. The same argument works on the other side. Thus the four fields belong to $X$.

Theorem 1 gives four independent elements of $X$ whose monomials up to degree $M$ are independent over the first coefficient field in (3), and three for the second. Expanding these monomials in (2) proves (3). When $h=4$ the four fields are a basis. Any given identity in the $f_i$ becomes one of the same degree and with no additional coefficient frequencies in the four fields, by an invertible constant linear substitution. Theorem 1 and (9) now give all the stated exclusions and the finite list.

There is also a version of (9) for $h>4$. If the functions
$$
                 e_\gamma f_1^{j_1}\cdots f_h^{j_h},
          \qquad \gamma\in S,\quad \sum_i j_i\le M                 \tag{10}
$$
span **fewer** than $|S|\binom{M+4}{4}$ complex dimensions, (9) is necessary. Indeed the corresponding functions for the four physical fields are in their span and must be dependent. Grouping by the four exponents gives a nonzero polynomial since distinct coefficient frequencies are independent. A basis of $X$ and the Gram matrix of (10) over any interior ball suffice to test this, without knowing the subspace spanned by the physical fields. The test is exact. Numerical near-dependence does not imply an identity.

**Example.** Suppose in a planar region $h=4$ and some basis on a patch is of the form
$$
     (f_1,f_2)=A(x)(\cos m\varphi(x),\sin m\varphi(x)),\qquad
     (f_3,f_4)=B(x)(\cos n'\varphi(x),\sin n'\varphi(x))
$$
with real amplitudes and positive integers $m,n'$. There is no assumption on $\varphi$ beyond these identities. Then
$$
            \Im\big((f_1+if_2)^{n'}(f_3-if_4)^m\big)=0
$$
is a nonzero real polynomial relation. In particular the circular example with orders 1 and 20 in [the four-mode construction](two-prescribed-annulus.md) fails this degree-21 test even with arbitrary additional material outside the outer wall. The circular case was also excluded by [rotation symmetry](two-prescribed-symmetries.md). Here the test uses only the formula on a patch and allows an arbitrary common phase coordinate.

**What worked.** At infinity the incident terms alone satisfy polynomial relations. In the first nonvanishing Taylor term around the incident values the outgoing and incoming phases separate. Varying the observation direction produces infinitely many different planes. Projection away from just one direction then detects every nonzero polynomial in the remaining three variables. The finite frequency count in (7) supplies the missing direction even for opposite incidences.

**What remains.** A region whose eigenfunction products pass these tests could still support a match. We have no reason to expect all four-dimensional eigenspaces to satisfy polynomial relations. In particular the tests do not prove that two waves suffice for arbitrary obstacles.

[Exact checks](check_field_polynomials.py) verify the finite frequency rule on examples, the projection argument on finite lists of planes, and the high-degree relation in the example.
