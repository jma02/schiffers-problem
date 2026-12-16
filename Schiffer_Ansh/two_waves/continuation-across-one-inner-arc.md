# One short arc of the inner wall

Use the planar sound-soft problem at $k=1$. Let $a<b$ be the [radii for orders 1 and 20](two-prescribed-annulus.md). Compare
$$
                       K_n\cup C_n,\qquad W_n\cup C_n
$$
in a fixed ball. The boundaries of the central solids $K_n,W_n$ are radial graphs converging in $C^2$ to the circles of radii $a,b$. The common material $C_n$ lies in $|x|\ge b+\delta$ for a fixed $\delta>0$. Assume $C^2$ boundaries and connected exteriors. The two incident directions are distinct and may vary, with
$$
                         |d_{1,n}+d_{2,n}|\ge\eta>0.              \tag{1}
$$
In particular they may approach each other arbitrarily fast. Fixed opposite directions are also allowed under the exterior condition in the [forced circle theorem](a-forced-circle-at-the-crossing.md).

**Theorem.** Suppose the full complex far fields agree at both incidences for every $n$. Write $\rho_n(\theta)$ for the radius of the inner wall $\partial K_n$. Let $H_n$ be the real span of the real and imaginary parts of the two smaller-obstacle total fields, with the $L^2$ norm on the gap $\operatorname{int}W_n\setminus K_n$.

1. On **no nonempty fixed open interval** of angles can $\rho_n$ have uniformly bounded holomorphic extensions to a fixed complex neighborhood, even along a subsequence. In particular a uniform bound $|\rho_n^{(j)}|\le A B^j j!$ there for all $j\ge0$ suffices for the two waves to distinguish the obstacles eventually.
2. Choose **any** $u_n\in H_n$ of gap norm one, allowing the coefficients to change with $n$. On any fixed open disk crossing the limiting inner circle, if $u_n$ continues through the wall as a real Helmholtz solution on the disk, its $L^2$ norm there must tend to infinity. The assertion applies also on any subsequence where continuation is possible.
3. More precisely let $y$ be fixed in $a<|y|<b$ and fix
$$
                |y|-a<R<\min(1,b-|y|).                           \tag{2}
$$
If the same $u_n$ continues from $y$ to a neighborhood of $\overline{B_R(y)}$, its trace on $\partial B_R(y)$ must change sign an unbounded number of times, tending to infinity. This requires no assumed bound on the continued values.

Here continuation on a disk crossing the wall means agreement on the gap side locally at the arc in question. In part 3 this agreement follows by continuing along the segment from $y$ toward the origin and to its nearby points. These assertions concern continuation through the smaller material. The physical fields are only required in its exterior.

The first assertion eliminates the exceptional radius $b^2/a$ of the forced circle theorem under an additional hypothesis on **only the inner wall**. The other two give conditions involving just one real field. A uniform extension of the outer wall is not requested.

## 1. The exterior estimates when the directions vary

We first justify applying the [forced circle proof](a-forced-circle-at-the-crossing.md) under (1). Take a subsequence with limiting directions. For distinct limits the proof is unchanged. The four real incident terms in the limit are independent at infinity, and the exterior estimate for each incident wave is uniform in direction.

If the directions coalesce, replace the second complex field by its difference from the first divided by the signed small angular difference. The new incident fields converge smoothly on compact sets to
$$
                   e^{id\cdot x},\qquad i(d^\perp\cdot x)e^{id\cdot x}.
$$
Here $d$ is the common limit and $d^\perp$ its rotation by $\pi/2$. We need uniform exterior bounds for the **divided differences** of the scattered fields, since estimates for the two original waves alone would introduce the reciprocal angle.

For completeness the annular estimate (4) in the [uniform exterior proof](unrestricted-planar-enclosure.md) holds for any total field vanishing on the obstacle. Take $S\ge1$ enclosing all obstacles strictly. If the maximum on $|x|=3S$ were unbounded for the new second total field, divide by that maximum. The incident term would tend smoothly to zero on compact sets. The normalized outgoing corrections have bounded Dirichlet data on $|x|=3S$, so converge on a subsequence smoothly on compact subsets of $|x|>3S$ to an outgoing field. Indeed expand in outgoing Hankel functions divided by their values at $3S$. The Fourier coefficients of the boundary data are bounded, and the quotients decay geometrically in the order on each larger compact annulus, by the large-order asymptotics. Equivalently use the exterior Dirichlet solution operator for the fixed disk. The limit is nonzero by (4) of that proof on $6S\le |x|\le 8S$. But the imaginary part of the flux of each normalized total field through $|x|=7S$ is zero by Green's formula and the zero trace. Thus the outgoing limit is zero by its expansion, a contradiction. This gives the required exterior compactness without any assumption on the rate of coalescence.

Every nontrivial limiting real combination of the two incident terms above fails to decay at infinity. On a ray with nonzero longitudinal and transverse components the derivative contribution is the radial variable times a sinusoid, so its two coefficients must vanish for decay, and then so must the original two. Consequently every real row, after normalizing its coefficients in this new basis, has a subsequence with nonzero smooth limit in the far exterior. This is precisely what Section 1 of the forced circle proof uses for the component count and doubling. For the argument excluding a path to infinity use the first original plane wave. The four normalized rows in the gap span the same space after the difference operation. The complex zeros and all later arguments there are local in those rows. Hence the full forced circle conclusion holds also under (1).

## 2. Continuing all four fields across the arc

Suppose the bounded extensions of $\rho_n$ in part 1 exist. Shrink to a small closed subinterval about an interior angle. By compactness of bounded holomorphic functions and uniqueness from the real interval, the extensions converge with all derivatives to $a$ on a smaller complex neighborhood. The derivative condition in part 1 gives such bounded extensions by Taylor's formula on a smaller interval with disks of a fixed radius less than $1/B$, using agreement on overlaps.

Write $z=x_1+ix_2$, $v=x_1-ix_2$ as independent variables for continuation. The parametrizations
$$
                 z=\rho_n(t)e^{it},\qquad v=\rho_n(t)e^{-it}
$$
give a holomorphic function $v=S_n(z)$ on a fixed patch about the arc, converging with its derivatives to $a^2/z$. In fact the first map converges with derivatives to a locally invertible map, so the inverse exists on a common smaller patch by the simple-root theorem or Rouché's theorem. The function $S_n$ equals $\bar z$ on the inner wall and maps its exterior side to the interior side of the conjugate wall. This follows by local invertibility and the reversal of orientation of conjugation on the boundary, or directly by convergence to $a^2/z$ with the indicated boundary values. Its inverse exists on a fixed smaller patch.

Use the notation of Sections 1–2 of the [forced circle proof](a-forced-circle-at-the-crossing.md), in particular its four real gap-normalized fields $U_n$ after a fixed change of basis, complexification $\Phi$, anchor $c$ in the gap and formula (8)
$$
                 \Phi(z,v)=P^z(z,v)+Q^v(z,v).
$$
Here and below suppress $n$ on histories. We need $Q^v$ holomorphic on a neighborhood of the conjugate inner arc of **fixed size**, converging there in the trial norm. We supply the continuation because a varying real analytic wall by itself does not give a uniform extension radius.

The horizontal history $P^z$ and its derivative on the exterior side up to the inner boundary converge by the gap estimates and the characteristic triangle calculation of that proof. Indeed the fields converge in $C^1$ up to the moving inner wall, and all paths to the anchor can be kept in a short sector of the closed gap. The histories of the circular reference have holomorphic continuations across the arc from their explicit Bessel formulas away from the origin. Start at a point $z_0$ of the moving arc with the known vertical history $Q^{\bar z_0}$. With $z$ on the exterior side define a trial function $T(z)$ by
$$
\begin{aligned}
  T(z_0)&=Q^{\bar z_0},\qquad v=S_n(z),\\
  \frac{dT}{dz}
   &=-J_{c,v}\left[
      \Phi_z(z,\bar c)+(P^z_x+T_x)(z,v)
                         +S_n'(z)(P^z_y+T_y)(z,v)\right].         \tag{3}
\end{aligned}
$$
The subscripts $x,y$ act on the two trial arguments, not on the history indices. The kernel $J_{c,v}$ is the entire function of these arguments in Section 2 of the forced circle proof. In (3) we have differentiated the desired zero $P^z(z,v)+T(z)(z,v)=0$, using $J_{c,v}(z,v)=1$ and $J_{z,\bar c}(z,v)=1$. The right side of (3) is affine in $T$ with uniformly bounded operator coefficient, continuous up to the edge and holomorphic inside, with convergence to its circular counterpart.

To justify integration from the edge use the first parametrization above on a small lower half-disk of the $t$ plane centered at the chosen real parameter. It lies on the exterior side by the formula for the limit and the boundary correspondence. Composing (3) with this map adds its bounded derivative as a factor. Integrate on straight segments from the center. The integral is a contraction for the supremum norm on continuous trial-valued functions on the closed half-disk holomorphic inside, if the radius is sufficiently small. Indeed the uniform linear bound times that radius is less than one, and primitives from the edge are holomorphic inside by approximation from within. The solutions converge to the circular one by the contraction estimate. On the real diameter the actual $Q^{\bar z}$ satisfies the same equation along the edge, by the zero trace on $\partial K_n$ and the $C^1$ formulas there. Ordinary uniqueness gives equality on the arc.

Thus $T(S_n^{-1}(v))$ defines the desired continuation of $Q^v$ on the inner side of the conjugate wall. It agrees with the exterior trace and glues holomorphically by Morera's theorem. The covered patch contains a fixed smaller neighborhood of the middle of the limiting arc by convergence and invertibility of the parametrizations. We have uniform convergence there, also for derivatives after shrinking, by the half-disk argument on one side and the original gap estimates on the other.

Now take a Hausdorff limit of the common material. Outside a countable set of angles the first hit radius is $z_*=b^2/a$ by the forced circle theorem. Choose one such angle in the smaller arc, with hit $p$. Along this ray every compact initial piece from the gap to strictly before $p$ is clear. In a fixed neighborhood of this hit the vertical argument $b^2/z$ is near the conjugate arc just treated. Consequently the **one-column** equation (10) of the forced circle proof is available here with fixed margins. It starts from the real outer wall, first following the outer zero on the individual compact initial segments with vertical coordinate in the gap. Near the hit use the extended $Q^v$ from (3). The reference vertical derivative is nonzero, so the initial simple-root argument and the continuation on short paths are unchanged. No second zero coordinate $I$ is needed.

For clarity, its reference column is a nonzero multiple of the vector with signed entries
$$
                    Z'_{|m|}(b)(z_*/b)^m,\qquad m=\pm1,\pm20,
$$
after rotation. Its real and imaginary parts in the real row basis are independent since $\log(z_*/b)>0$. The real limiting value $V=U^*(p)$ is nonzero by [the radial calculation](weak-obstacles-at-every-exterior-radius.md), Section 2. It is outside this complex line because the two signed entries of a nonzero order in $V$ coincide whereas their column multipliers differ. These are exactly both conditions (7) of the forced circle proof. In particular the loss of rank of the **two-column** calculation at this radius is irrelevant here.

We may choose arbitrarily many distinct nearby rays in the arc having this same first radius. Take the fixed finite list of levels and rows in Section 3 of that proof at $p$. A common starting sector near but strictly before $p$ is available by clearance on its ray, after taking the other rays close enough. The continuation estimates just obtained are uniform in this selection since the conjugate arc is in the fixed extended patch. Sections 3–4 then give both excursions (5) there for some member of the list on every selected ray. The component count and alternating paths of Section 1 exclude arbitrarily large finite selections. This contradiction proves part 1.

## 3. From one field or its signs to the inner arc

Suppose part 2 fails on a subsequence with bounded norms there. By compactness in the gap, $u_n$ has a limit of gap norm one in the four-dimensional real space (4) of the forced circle proof. The same limit holds locally on the continuation disk near the chosen arc, by interior estimates and agreement on its gap side. In particular its radial derivative at $a$ is a nonzero trigonometric polynomial of orders 1 and 20, since each radial zero is simple. Pick a point in the arc where this derivative is nonzero.

The continued fields are uniformly bounded holomorphic functions of the two independent complexified coordinates on a fixed smaller neighborhood of this point, with convergence on smaller patches. For example take the harmonic functions $e^t u_n(x)$ in three real variables $(x,t)$. The Poisson formula on an interior ball gives this assertion by extending its kernel about the center to a sufficiently small complex ball, since the distance denominator stays away from zero and the real boundary values are bounded by interior estimates. Set $t=0$ and use the analytic polar parametrization. A small circle in the complex radial variable around $a$ now encloses one simple root for each nearby complex angle, uniformly for large $n$, by convergence and the simple root of the limit. This gives bounded holomorphic radial graphs on a fixed angular patch. On real angles they must be $\rho_n$ since the actual moving boundary is a zero within that circle. This contradicts part 1.

For part 3 we give the sign argument separately. It applies to any sequence of real Helmholtz solutions on neighborhoods of $\overline{B_R(y)}$, $R<1$, bounded on a fixed smaller disk about $y$. That last bound holds here by the gap norm and interior estimates. Write
$$
 f_n(\theta)=u_n(y+R(\cos\theta,\sin\theta)),\qquad
 F_n(l)=\frac1{2\pi}\int_0^{2\pi} f_n(\theta)e^{il\theta}\,d\theta .
$$
For each fixed integer $l$ the moments $F_n(l)$ are bounded. In fact the coefficient at any smaller radius $s>0$ is $F_n(l)J_{|l|}(s)/J_{|l|}(R)$ by the radial equation and regularity at the center. The Bessel series gives for $0<s\le R<1$, $j\ge0$,
$$
        \tfrac34 (s/2)^j/j!\ \le J_j(s)\le (s/2)^j/j!
$$
by its alternating terms. Thus we may take $s$ in the smaller disk. The trace cannot be identically zero by the same radial formula and nontriviality.

Suppose on a subsequence there are a fixed $m$ sign changes. The traces are analytic and real, so $m$ is even. Put $\zeta_j=e^{i\theta_j}$ at the sign changes and $P(\zeta)=\prod_{j=1}^m(\zeta-\zeta_j)$, allowing the empty product. Then $e^{-im\theta/2}P(e^{i\theta})$ is a constant phase times a real product of sines changing sign precisely there. Consequently
$$
 \frac1{2\pi}\int |f_n(\theta)P(e^{i\theta})|\,d\theta
   =\left|\frac1{2\pi}\int f_n(\theta)e^{-im\theta/2}
                            P(e^{i\theta})\,d\theta\right|\le C . \tag{4}
$$
Here the integrals run over a whole period. Only the moments with $|l|\le m/2$ enter, with coefficient sum in absolute value at most $2^m$.

Let $E$ advance a sequence by one index. Equation (4) gives $|P(E)F_n(l)|\le C$ for every $l$. Undo the factors one at a time. If $G(l+1)-\zeta_jG(l)$ is bounded by $C(1+l)^h$ for $l\ge0$, then $|G(l)|\le |G(0)|+C(1+l)^{h+1}$ by $|\zeta_j|=1$. Every initial value needed is bounded by the fixed moments up to order $m$. This proves
$$
                        |F_n(l)|\le C'(1+|l|)^m
$$
also at negative indices by reality. No lower bound on the separation of sign changes enters. At every fixed radius less than $R$ the polynomial bound times the geometric radial ratio is summable. Thus the solutions are uniformly bounded on every smaller closed disk. By (2) one of these disks crosses the inner arc, contradicting part 2. This completes the proof.

**What worked.** At the exceptional radius the outer zero requires access only just beyond the inner wall. Uniform analytic control on a single short arc supplies this for all four fields. A count of sign changes of just one continued real field is enough to get that control, even if arbitrarily close zeros occur.

**What remains.** A general $C^2$ wall need not allow continuation through any arc. Even individually analytic walls can have shrinking neighborhoods of bounded continuation. The theorem does not exclude those cases or treat arbitrary limiting central shapes.

[Checks](check_inner_arc.py) cover the history derivative on the circular model and the moment calculation with clustered sign changes. The analytic arguments above are independent of the numerical checks.
