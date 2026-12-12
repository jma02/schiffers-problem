# Tests for two prescribed plane waves using only the region between the walls

Let $K,W\subset\mathbb R^n$, $n\ge2$, be nonempty bounded sound-soft
obstacles with $C^2$ boundaries and connected exteriors. Assume
$\overline K\subset W$ and that $C=W\setminus\overline K$ is connected.
Fix $k>0$. Use the real Dirichlet eigenspace

$$
 E=\{f\in H^1_0(C;\mathbb R):(\Delta+k^2)f=0\},\qquad h=\dim E .
$$

The tests below require eigenfunctions only in $C$. They allow $K$ to
have several components. A common array **outside** $W$ would change
the argument at infinity and is excluded here.

Choose a smooth surface $\Sigma$ in $C$ enclosing all of $K$, oriented
outwards, for example the boundary of a slight enlargement of $K$.
For a real polynomial $P$ in $n$ variables put

$$
 [f,g]=\int_\Sigma (f\partial_\nu g-g\partial_\nu f)\,dS,\qquad
 B_P(f,g)=[f,P(\nabla)g].
 \tag{1}
$$

Extend bilinearly over the complex numbers. All derivatives are taken
strictly inside the region. Let $r_o,r_e$ be the real dimensions of the
spans of $B_P$ on $E$ for odd and even $P$, respectively.

## 1. Necessary conditions

**Theorem.** Suppose the two obstacles give the same full complex far
field for each of two distinct directions $d_1,d_2$ at $k$. Then $h\ge4$.
There is a single real four-dimensional subspace $V\subset E$ with the
following properties.

* On $V$ the odd forms are symmetric and span at most six dimensions.
  The even forms are skew-symmetric and span at most five dimensions.
  For $d_2=-d_1$ these bounds drop to five and four, respectively.
* For **every** even real $P$ with
  $p(\theta)=P(ik\theta)\ge0$ on the unit sphere, $p\not\equiv0$ there,
  and $p(d_1)=p(d_2)=0$, the form $B_P$ is nonsingular on $V$.
  In particular its rank on $E$ is at least four.

Thus the direction-independent bounds are

$$
 r_o\le h(h+1)/2-4,\qquad r_e\le h(h-1)/2-1 .
 \tag{2}
$$

Subtract one more from both right sides for opposite directions.
For the rank test one can always use

$$
 P(\xi)=\prod_{j=1}^2\big(1+(d_j\cdot\xi)^2/k^2\big).
 \tag{3}
$$

If a unit vector $v$ is perpendicular to both directions, even
$P(\xi)=-(v\cdot\xi)^2/k^2$ suffices. This includes every pair in
$n\ge3$ and opposite waves in the plane. These tests can disqualify
a pair of obstacles without solving an exterior scattering problem.
By (4) below one can move the first quadratic factor of (3) to
the other entry of the bracket, so derivatives through order three
on the interior surface suffice for this test.

**Proof.** The bracket is independent of the enclosing surface by
Green's identity for two Helmholtz solutions. Translate the surface
slightly in the $j$-th coordinate and differentiate the same identity.
This gives $[\partial_j f,g]=-[f,\partial_j g]$. Consequently

$$
 [P(\nabla)f,g]=[f,P(-\nabla)g].
 \tag{4}
$$

The symmetry assertions follow by interchanging the two entries.
Also $[f,g]=0$ for $f,g\in E$, by bringing the integral to the inner
wall where both traces vanish.

Write $U_j=e_j+w_j$ for the total field of $K$, with
$e_j(x)=\exp(ikd_j\cdot x)$ and $w_j$ outgoing. Rellich's lemma and
the boundary condition for $W$ give $U_j=0$ on $\partial W$. Take $V$
to be the span of the real and imaginary parts of $U_1,U_2$ on $C$.
The [independence argument](two-prescribed-eigenspaces.md) gives
$\dim V=4$. In brief, a relation $\Re\sum c_jU_j=0$ continues throughout
the exterior of $K$. Its incident part tends to zero and hence vanishes
by averaging the finite sum of exponentials on a generic ray. The
scattered sum is purely imaginary and outgoing, hence zero. The remaining
incident sum vanishes on $\partial K$. For nonopposite directions the
first averaging already gives both coefficients zero. For opposites
the incident sum depends on one coordinate only, so following lines
perpendicular to $d_1$ from points of $K$ to its boundary gives the same
conclusion.

Two entire fields have zero bracket by Green's identity. Two outgoing
fields have zero bracket by taking the surface to infinity. This also
applies to their constant coefficient derivatives, as follows for
instance by differentiating the exterior Green representation outside
a fixed large sphere. Thus $[U_i,U_j]=0$ gives
$c_{ij}=[e_i,w_j]=[e_j,w_i]$. Expanding (1) and using (4) yields

$$
 B_P(U_i,U_j)=c_{ij}\big(P(-ikd_i)-P(ikd_j)\big).
 \tag{5}
$$

For a real bilinear form on $V$, its complexification in the basis
$U_1,U_2,\overline U_1,\overline U_2$ is determined by the upper left
and upper right two-by-two blocks. For symmetric or skew-symmetric
forms the upper right block is Hermitian or skew-Hermitian, respectively,
and costs four real parameters. By (5) the upper left block for odd $P$
costs at most two more, since $P(ikd_j)$ is purely imaginary. For even
$P$ only the real difference of the two values occurs. Opposite
directions save one parameter in each case. Restriction from all
symmetric or skew-symmetric forms on $E$ to those on $V$ is onto, so
these deficits persist on $E$. This proves (2).

For $P$ as in the second assertion, the upper left and lower right
blocks vanish. In $B_P(\overline U_i,U_j)$ all terms involving a plane
wave vanish by (4) and the two zeros of $p$. Write

$$
 w_j(r\theta)=r^{-(n-1)/2}e^{ikr}\big(a_j(\theta)+O(r^{-1})\big).
$$

Taking the bracket to infinity now gives

$$
 B_P(\overline U_i,U_j)=2ik\int_{S^{n-1}}
       p(\theta)\overline{a_i(\theta)}a_j(\theta)\,dS(\theta).
 \tag{6}
$$

Indeed each derivative of the leading outgoing term contributes
$ik\theta_\ell$ in coordinate $\ell$, and the two radial derivatives
in the bracket have opposite signs. The error estimate for the
differentiated expansion follows from the same exterior representation.

The integral matrix is positive definite. Otherwise a nontrivial
combination of the far fields vanishes on the open set $p>0$, hence
everywhere by analyticity. Rellich's lemma would make the corresponding
incident combination zero on $\partial K$. If both coefficients are
nonzero, division by one exponential would make
$\exp(ik(d_1-d_2)\cdot x)$ constant on $\partial K$. It would then be
constant in $K$ by following lines perpendicular to $d_1-d_2$, which
is impossible. A single exponential never vanishes. This proves the
rank assertion. $\square$

**A check for just one wave.** With one incidence the real and imaginary
parts give a two-dimensional subspace. The same proof of (5) leaves
one real parameter for each of the two blocks of a symmetric form.
Consequently $r_o=h(h+1)/2$ excludes even a single matching plane wave.
The rank test (6) then requires rank at least two.

**What worked and what remains.** These are finite exclusion tests in
the sense that enough independent matrices, or a single rank failure
in (6), suffice. There is no asserted upper limit on the derivative
order needed to find all the independent matrices. For $h=4$, the
two-wave test already excludes $r_o=7$, while the one-wave dimension
test would require $r_o=10$. The next experiment checks whether the
dimensions in (2) can genuinely fail for smooth fourfold resonances.

## 2. Fourfold resonances where both spans are maximal

**Proposition.** In the plane at every $k>0$ there are strictly nested,
strictly convex, analytic walls, each without Euclidean symmetries other
than the identity, for which

$$
                 h=4,\qquad r_o=10,\qquad r_e=6 .
 \tag{7}
$$

In a finite-dimensional analytic family preserving the fourfold
eigenvalue through the circular example below, (7) holds on an open
dense subset of the parameter neighborhood. In particular these
equalities need no assumption on the incident directions.

**Proof.** Scale to $k=1$. Start with the [circular crossing and ten
independent variations](two-prescribed-annulus.md) in Sections 2 and 3
of that note. The annulus $a<r<b$ has precisely the angular orders
$1,20$ at eigenvalue one, each with its sine and cosine. Use the complex
basis

$$
 u_m=R_{|m|}(r)e^{im\theta},\quad m\in M=\{-20,-1,1,20\},\qquad
 R_j=c_jJ_j+s_jY_j,\quad q_j=R'_j(b)\ne0 .
 \tag{8}
$$

Here the radial coefficients are real and $(c_j,s_j)\ne(0,0)$.
The two mean radii and the outer sine and cosine displacements of
orders $2,40,19,21$ adjust the ten entries of the symmetric matrix
of the isolated spectral cluster independently. Indeed the two radial
levels have different slopes in the $(a,b)$ plane, and products of
their angular functions give precisely these four nonconstant
frequencies. Use radial graphs and the analytic implicit function
theorem as in the linked proof. We may prescribe any finite set of
higher frequencies on either wall and correct the ten controls so the
matrix stays exactly $I_4$. The first derivatives of the corrections
vanish for these higher frequencies.

Consider first an outer radial velocity with Fourier coefficient
$\eta\ne0$ at $-L$, $L>100$, and the conjugate coefficient at $L$.
The inner velocity is zero. Use a fixed intermediate circle in (1).
The analytic eigenfunction frame can be chosen on this circle with
all the finitely many derivatives used below. For example take the
pullback diffeomorphism to be the identity on a collar of the circle
and use interior elliptic estimates there. The derivative $\dot u_m$
at fixed spatial points solves Helmholtz with inner trace zero and outer
trace $-q_{|m|} e^{im\theta}$ times the outer velocity. Its term of
order $m-L$ is

$$
 -\eta q_{|m|} T_{L-m}(r)e^{i(m-L)\theta},\qquad
 T_N=A_NJ_N+B_NY_N,\quad T_N(a)=0,\quad T_N(b)=1 .
 \tag{9}
$$

The only other possible orders are $m+L$ and those in $M$, the latter
from freedom to add an eigenfunction. For $N>20$ set

$$
 (A_N,B_N)=\frac{(Y_N(a),-J_N(a))}
                  {J_N(b)Y_N(a)-Y_N(b)J_N(a)} .
 \tag{10}
$$

The denominator cannot vanish since $N$ is not a resonant order.

Put $D_+=\partial_x+i\partial_y$. For $\ell>40$ the matrix of
$B_{D_+^\ell}$, meaning (1) with differential operator $D_+^\ell$,
vanishes at the circle pair. The operator raises angular order by
$\ell$, and no two orders in $M$ sum to $-\ell$. By (9), an entry
$(m,n)$ of its derivative can be nonzero only when

$$
                      \ell=L-m-n .
 \tag{11}
$$

For this order put $\sigma_j=1$ for $j>0$ and
$\sigma_j=(-1)^{|j|}$ for $j<0$, and write

$$
 X_{m,n}(L)=q_{|m|}\sigma_n
          (A_{L-m}s_{|n|}-B_{L-m}c_{|n|}).
$$

The derivative entry is exactly

$$
 -4\eta(-1)^\ell
 \big(X_{m,n}(L)+(-1)^{\ell+1}X_{n,m}(L)\big).
 \tag{12}
$$

In fact $D_+$ sends $Z_j(r)e^{ij\theta}$ to
$-Z_{j+1}(r)e^{i(j+1)\theta}$ for $Z=J,Y$ and signed integral $j$.
Converting (8) to signed order contributes $\sigma_n$. The bracket of
the two resulting radial combinations is $4$ times the determinant
of their coefficient rows, by $J_N Y'_N-J'_N Y_N=2/(\pi r)$ and
angular integration. This gives the first term. Interchanging the
arguments using (4) gives the second.

For fixed positive $a<b$, the leading fixed-argument large-order
formulas $J_N(x)\sim(x/2)^N/N!$ and
$Y_N(x)\sim-(N-1)!(2/x)^N/\pi$ give

$$
 A_N\sim N!(2/b)^N,\qquad
 B_N\sim \frac{\pi}{(N-1)!}\left(\frac{a^2}{2b}\right)^N .
 \tag{13}
$$

In particular $A_{L+c}/A_L\sim(2L/b)^c$ and
$B_{L+c}/B_L\sim(a^2/(2bL))^c$ for each fixed integer $c$.
For $m\ne n$ the two terms of (12) have different leading sizes.
If both $s$ coefficients are nonzero, the larger index of $A$ wins.
If just one is nonzero, its $A$ term wins. If both vanish, the smaller
index of $B$ wins. Thus every allowed off-diagonal entry is nonzero
for large $L$. For $m=n$ and odd $\ell$ the two terms add and are
nonzero by the same estimates.

Here is how to choose a finite collection of rows, each row being a
matrix flattened into its independent entries. For symmetric matrices
use odd $\ell$ and for skew-symmetric ones use even $\ell$.

| Unordered pairs | Sum $m+n$ | $L$ for symmetric rows | $L$ for skew rows |
|---|---|---|---|
| Four diagonal pairs | $\pm2,\pm40$ | odd | omitted |
| Four pairs with different absolute orders | $\pm19,\pm21$ | even | odd |
| Two opposite pairs | $0$ | two odd choices | two even choices |

Each nonzero sum isolates one entry. At sum zero divide out the common
factor in (12). For the pair $(-j,j)$ the remaining entry is asymptotic
to a nonzero constant times $A_{L+j}$ if $s_j\ne0$, or $B_{L-j}$ if
$s_j=0$. In either parity the ratio of the order-20 entry to the
order-one entry tends in magnitude to infinity or to zero. If the
two use the same sequence it grows as a positive constant times
$L^{19}$ in magnitude. If they use different sequences (13) settles
the ratio. Two sufficiently separated choices therefore give independent
rows for each parity.

Use a **single** real outer velocity containing these two odd and two even
frequencies, with every separation greater than $80$. Then the ranges
$[L-40,L+40]$ are disjoint, and (11) prevents interference from the
other frequencies. The selected rows have independent first derivatives
in sizes ten and six. The two square determinants have nonzero leading
terms of degrees ten and six in the deformation parameter. Although
we used complex operators and a complex basis, their matrices belong
to the complexifications of the real spans in (1). This proves (7) for
all sufficiently small nonzero parameter values.

One can take the first odd frequency $L_1$ and the first even frequency
$2L_1+2$ coprime and large, and choose the remaining two afterwards.
Assign the first two cosines phase shifts $0,\delta$ with
$\delta/\pi$ irrational. The phases just multiply individual rows by
nonzero scalars. Give the inner wall a sufficiently small fixed positive
multiple of the same velocity. Both leading determinants stay nonzero
by continuity. Each wall has centroid stationary to first order since
the first angular harmonic is absent. About the moving centroid the
two coprime coefficients therefore remain nonzero, excluding rotations.
A limiting reflection axis at angle $\alpha$ would require
$L_1\alpha,(2L_1+2)\alpha+\delta\in\pi\mathbb Z$, impossible.
Strict convexity and separation persist by smallness in $C^2$.

Finally allow the chosen high sine and cosine coefficients on the two
walls to vary independently in a connected small parameter ball, always
correcting the ten controls. The product of the two determinants is
real analytic in the parameters and nonzero somewhere, so its nonzero
set is open and dense there. Maximal ranks are themselves open by the
same finite-minor test. Rescaling the walls by $1/k$ preserves the
ranks at frequency $k$. $\square$

**What worked and what remains.** The shell eigenvalue can retain
multiplicity four while both spans become as large as possible.
The [numerical check](check_shell_translation.py) evaluates the two
terms of the differentiated bracket separately at two radii, using
$L=151,304,451,606$. It checks (12) and the two ranks at the level of
the first variation. The existence proof above does not depend on it.
The integral tests thus detect information missed by multiplicity
alone. The examples lie near concentric disks, where
continuity of the exterior problem would already separate the two
obstacles. The new point here is the independence of the integrals
under the exact spectral constraint. These arguments neither rule out
all shells satisfying the tests nor treat matching in the presence of
an arbitrary common exterior array.
