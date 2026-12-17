# Prescribing a reflected coincidence without losing uniqueness

Use the four parameter disks (4) in the [noncircular image proof](two-waves-for-noncircular-images-of-disk-arrays.md), their open exterior $G$ including infinity and their reflection limit set $\Lambda$. Let $f_0$ be any holomorphic change of coordinates regular and injective on a neighborhood of the closed exterior, with expansion $az+b+O(1/z)$ at infinity, $a\ne0$.

**Proposition.** Given any $K>0$, one can approximate $f_0$ uniformly on the closed exterior and a fixed collar by maps $f$ with the same $a,b$ such that:

* At every $0<k\le K$ and for **all** pairs of distinct directions the obstacle with exterior $f(G)$ is determined against arbitrary admissible sound-soft competitors. At every $k>0$ the same holds for all nonparallel pairs.
* The first derivative comparison (1) of the noncircular image theorem fails for $f$. In fact a prescribed list of length three with three distinct indices has identical first and last values and identical nonzero first and last coefficients.
* Alternatively one can require **no** derivative coincidence, in which case every distinct pair works for every $k>0$.

The collar may depend on $f_0$. Uniform approximation at infinity refers to the difference. It gives approximation with derivatives on smaller collars. This concerns a fixed conformal type of four-component exteriors.

## 1. Interpolation away from the original exterior

By the construction in Section 3 of the noncircular image proof, there is a finite positive measure $\mu$ supported on $\Lambda$ with
$$
            \mu(B(z,r))\le C r^{1+1/1000}
$$
for small $r$, charging each of the four disks. Indeed add four measures obtained by starting the construction in one four-letter disk inside each. They have no atoms. Use the complex vector space of functions
$$
                   h(z)=\int\frac{\psi(\xi)}{z-\xi}\,d\mu(\xi)
$$
with bounded measurable $\psi$. These are single valued off $\Lambda$, Hölder continuous by the same dyadic estimate, and vanish at infinity.

Take the closed exterior enlarged by a sufficiently small fixed collar, disjoint from $\Lambda$. Include in its union any finite number of small disjoint closed disks about prescribed points of the reflected tiles away from the enlarged exterior and $\Lambda$. Call the resulting compact set $B$. Each of the four complementary components contains an infinite subset of the support of $\mu$ with an accumulation point there. Use circular collars so deleting the small additional disks from these components preserves connectedness. We claim the displayed functions approximate on $B$ every function holomorphic near $B$ and vanishing at infinity.

Indeed at each point $q$ of the support the kernel $1/(z-q)$ is a uniform limit on $B$ by taking normalized restrictions of $\mu$ to shrinking balls. If a continuous linear functional on $C(B)$ annihilates the approximating space, its value on that kernel is holomorphic in $q$ off $B$. It thus vanishes on every complementary component by the identity theorem. By the Cauchy integral formula on a slightly enlarged set with boundary in these components, the functional annihilates the target as well. For the exterior component there is no term at infinity since the target vanishes there. Hahn–Banach proves the claim.

Finitely many derivatives at the added centers can be prescribed exactly. Cauchy's formula gives convergence of their values under approximation. The range of the corresponding linear map on the approximating space is closed by finite dimensionality, hence full by taking polynomial targets on the small disks independently. Correct the approximants by fixed inverse images of the coordinate vectors with coefficients tending to zero. Use $f=az+b+h$ and approximate $f_0-az-b$ on the enlarged exterior. Sufficient accuracy ensures regularity and injectivity on the original closed exterior by the local derivative bound and compactness argument in Section 1 of the noncircular image proof.

## 2. Choosing the reflection data

Every finite nonempty reduced list, in order of application, determines a distinct point of the physical parameter plane by applying those real circle inversions to infinity. Indeed the point belongs to the interior of the tile for that word, and distinct tile interiors are disjoint. For a list ending in the conjugate plane its ending parameter is the conjugate of this point. There is just one choice of starting plane for a specified list ending in the conjugate plane. Also the first-step point is always the appropriate disk center. All such points are off $\Lambda$, and a common small collar avoids all of them, since the centers and all first-generation child disks have positive separation from the original rims.

In the notation of the [candidate direction test](candidate-angles-for-reflected-end-coincidences.md), the ending parameter has expansion $q+B_1/S+B_2/S^2+O(S^{-3})$ with $B_1\ne0$ fixed, and $B_2$ fixed, since the inverse exterior map begins with $(S-b)/a+O(1/S)$ or its conjugate version. The steps are fractional linear. For the physical map $P=f$ or $f^\#$ at the end this gives
$$
       u=P(q),\qquad v=B_1P'(q),\qquad
       w=B_2P'(q)+B_1^2P''(q)/2.                                        \tag{1}
$$
Thus the coefficients at distinct word points are freely prescribable. For a word ending in the other plane the data are conjugated, with no new independent conditions.

Choose three distinct indices in the desired order, ending in the conjugate plane. Require $u_1=u_3=0$, $v_1=v_3=1$ and $w_1=0$. At the second prefix take $u_2=0$, $v_2=2$ and at all remaining first-step points take first coefficients one. Fix a number $C_*$ with
$$
                              0<|C_*|<4\pi/K .
$$
Set $w_3=-C_*/3$. The sum in (1) of the candidate test vanishes. Its displacement is $C_*$ and its center difference is zero. The second prefix does not give another coincidence. These finitely many data can be imposed by the interpolation above.

We can avoid all other coincidences. For a bounded neighborhood of this particular $h$ in the Hölder norm of the noncircular image proof, (2) there gives geometric decay with a common constant, since $a,b$ stay fixed and we keep exterior injectivity on a common collar. Hence all sufficiently long words have $|v_l|<1/2$ throughout that neighborhood. For the finitely many remaining words of length at least two apart from the specified prefixes, choose a single further Cauchy integral with zero jets through order two at the already specified points and nonzero first derivatives at each remaining endpoint, by Section 1. Adding a sufficiently small real multiple preserves all imposed data, stays in the chosen neighborhood and keeps the desired approximation accuracy. Each unwanted equality $|v_l|=1$ rules out at most two real multiples by (1), so choose one outside the finite forbidden set. The same construction starting only with the prescribed first-step derivatives avoids every coincidence for the alternative assertion.

The sole retained list in the first construction fails (2) of the candidate test since $C_*\ne0$ and $D_0=0$. It fails (3) for $0<k\le K$ since $|\bar d C_*|$ is strictly between zero and $4\pi/k$. This proves the proposition.

**What worked.** The first and second derivatives can be adjusted independently at a finite collection of reflection points. Geometric decay keeps longer words from introducing further equalities. [Checks](check_one_coincidence.py) verify the jet inversion, displacement and strict phase bound.

**Scope.** The construction shows the use of the extra coefficient for the specified parametrization. It does not assert that this obstacle has no other parametrization passing the earlier test, or that a match occurs above $K$.
