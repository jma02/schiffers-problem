# Any two prescribed directions for every finite planar disk array

**Theorem.** Let $D$ be the union of any finite positive number of pairwise disjoint closed disks in the plane. Fix $k>0$ and any two distinct incident directions $d_1,d_2$ before either measurement. Then
$$
      u^\infty_D(\hat x,d_i,k)=u^\infty_{D'}(\hat x,d_i,k)
        \qquad(\hat x\in S^1,\ i=1,2)
            \quad\Longrightarrow\quad D=D'
$$
for every bounded sound-soft solid $D'$ with $C^2$ boundary and connected exterior. In particular $d_2=-d_1$ is allowed. There are no further assumptions on disk positions, sizes, number or phases. The competitor may have several components and need not have any circular arcs.

Use the [single disk theorem](../scratchpad/soft-disk-angular-fibers.md) for one disk, and the [nonparallel theorem](every-finite-disk-array.md) for $d_1\ne\pm d_2$. We give the proof for opposite waves and at least two disks. Rotate so that $d_1=1$ in complex notation. The key is to get a common zero graph with the first coordinate going to **its original infinity**. The earlier mean estimates over finite covers in the [pairing theorem](one-wave-pairing-of-all-ends.md) give zero limiting weight to any individual tile. We will instead use the singular measure of one specified lift.

## 1. A fixed direct end

Use the doubled exterior $Y$ and reflected domains of Sections 1–2 of the nonparallel theorem. The two infinities on $Y$ are $p_z,p_w$. Their complement $Y^o$ has disk cover. An end of a reflected tile unfolds to infinity with coordinate $T$ in one of the two exterior planes. The actual coordinate at that end is either $T$, called direct, or $X_l(T)$ with a nonempty reduced list of $l$ circle inversions as in the [direct and reflected graph theorem](one-direct-and-one-reflected-end-for-opposite-waves.md). In the first variable the direct tile has end $p_z$. In the second variable the direct tile has end $p_w$. In particular **every lift over $p_z$ in the second variable is reflected**.

Suppose there is a regular real analytic arc of common zeros off all original circles, on a physical continuation of the total fields. It suffices to consider the arcs in the original exterior or in a first reflected tile as in Section 7 of the nonparallel proof. Continue the fields and their physical conjugates on the product of disk covers of $Y^o$. Take the closed irreducible component of common zeros through the arc, normalize and take the universal disk of this normalization. The two projections $\xi,\eta$ to the disk covers are nonconstant. The normalization is proper over compact subsets of their product. We write $v_1=\xi,v_2=\eta$ in this note.

On the parameter disk put
$$
   D_i=\log\frac1{1-|v_i|^2},\qquad
   E=1+P_1(\xi)+P_2(\eta)+\log(2+D_1+D_2).
$$
Here $P_i$ are the positive harmonic functions on the covers bounding lengths in the [paired cusp proof, Section 2](paired-cusps-of-a-common-zero-curve.md). For each projected point use access paths with compact prefixes followed if needed by a ray at the indicated end. Let $M$ be two plus the sum of the unfolded compact lengths and the numbers of crossings, counting turns at cutoff circles in the lengths. We can take
$$
                        \log M\le C E.                                    \tag{1}
$$
Indeed Section 3 of the nonparallel proof constructs precisely these paths. The angular measure of excess penetration $s$ beyond $3\log(2+j)$ in a horoball starting at distance in $[j,j+1)$ is at most $C e^{-s}(2+j)^{-3}$ summed over those horoballs. Hence the boundary densities of $P_i$ have finite second moments. The function $E$ is subharmonic by $|\nabla D_i|^2\le\Delta D_i$. On any conformally parametrized subdisk or covering disk of a subdomain the means of $P_i(v_i)^2$ are bounded by the values of their squared-density Poisson majorants at the center.

Write $h_e$ for a height equal to $\log|T|$ near end $e$, smoothly cut off outside its chart. On any of the indicated disks, with brackets for normalized circle means about its center, Section 3 of the nonparallel proof gives
$$
         \langle D_i\rangle \le C+C\langle h_e(v_i)\rangle,\qquad
         \langle h_{p_z}(v_i)-h_{p_w}(v_i)\rangle=O(1).                   \tag{2}
$$
Here heights on the cover are pulled back from $Y^o$. The constants can depend on the center. Indeed the comparison function of hyperbolic Laplacian one is a positive multiple of the selected height minus the two log-log terms up to bounded errors. The two choices differ by a harmonic function. For an individual lifted end use the harmonic height on the cover, a positive multiple of its Poisson kernel agreeing there with $\log|T|+O(1)$ by the usual cusp coordinate. Above one common large cutoff its positive superlevel sets are disjoint horoballs.

Both projections are inner. For completeness we check the input of [Section 1 of the innerness proof](one-wave-inner-projections.md). If the first projection stays in any fixed compact subdisk, the first actual coordinate and access can be kept bounded. When the other coordinate is sufficiently deep in either end, write $S$ for its unfolded coordinate. If $\log|S|>C_\epsilon E$, then
$$
                        |\Re(ikS/2)|<\epsilon |S|                         \tag{3}
$$
for every fixed small $\epsilon>0$, with the threshold chosen accordingly. Otherwise choose the sign giving real exponent at least $\epsilon |S|$. For a reflected end the leading trace in Section 2 of the nonparallel proof is a nonzero constant times that exponential with relative error $O_\epsilon(1/|S|)$. Its terminal integral with bounded other argument has the same relative error bound. The constant and its reciprocal are bounded independently of the list. The remaining terms have modulus bounded by $\exp(C_\epsilon M^{C_\epsilon}+\epsilon |S|/2)$ after choosing the smaller error rate there. This is negligible by (1) and the height threshold. For a direct end use the full incident term and the small scattered trace with bounded opposite coordinate. This proves (3) and the corresponding assertion with coordinates exchanged.

Now the angular subharmonic inequality (3) of the innerness proof uses just (3) here, subharmonicity of $E$ and the squared-density majorants. In its notation extend $C_0E$ harmonically from the circle and apply the inequality on the positive part of $\log|S|$ minus that extension, in the selected end chart. It gives $\langle h_e(\eta)\rangle\le C+C\langle E^2\rangle$. With (2) and the bounded first projection this bounds the means of $D_2$ by absorption of $C\log^2(2+D_2)$. The reverse estimate also holds. The compact-subdisk argument at the end of that section therefore gives innerness: a set of interior radial limits of positive length for either projection would give a subdomain over a compact subdisk with almost everywhere interior limits for both projections. Properness and covering force corresponding interior limits in the parameter disk, contradicting the harmonic measure comparison there. Consequently the measures of the individual harmonic heights after composition with the projections are nonzero and singular with respect to length.

Fix a lifted end $a$ of the first projection in the direct tile, so the first coordinate is $T$ itself. Write $H$ for its harmonic height pulled back to the parameter disk. We will show that its measure must meet a fixed second lift. The key angular estimate is needed only over $p_z$ in the second variable.

## 2. Excluding growth with a reflected second coordinate

We first claim a pointwise assertion. Write $S$ for the second unfolded coordinate at **any** reflected end and $R=\max(|T|,|S|)$. For each fixed small $\delta>0$ no point of the continued curve with the first lift as specified can have
$$
       R>C_\delta M^{C_\delta},\qquad
           \max(|\Re(ikT/2)|,|\Re(ikS/2)|)\ge\delta R .                   \tag{4}
$$
Here both coordinates are in their end charts. The threshold is independent of the second list and of the compact paths.

Indeed choose the sign $\alpha=\pm ik/2$ giving the indicated largest positive rate. The scalar comparison in Section 2 of the nonparallel proof, **before** it uses the other direction, applies. The estimates are also given in Section 2 of the pairing theorem for a possibly small angular margin. At least one of the actual coordinates is bounded, namely $X_l(S)$. For clarity, the direct contribution is $e^{\alpha(T+X_l(S))}$, and the reflected leading term is $(-1)^l e^{\alpha(S+u_1)}$ on its growing sector, with $u_1=X_1(\infty)$. The error from compact histories is bounded by $\exp(C M^C+C\sqrt R)$ with constants for the chosen margin, and the small trace errors can be given rate less than $\delta/4$. A reflected terminal contribution whose real rate is less than $\delta R/2$ cannot balance a direct rate at least $\delta R$, nor can the opposite configuration. This uses the crude bound for the smaller trace and the kernel bound $C(1+R)e^{C\sqrt R}$ on its finite coordinate path. On the growing reflected side $|S|\ge c_\delta R$, and the terminal integral relative to its leading term is $O_\delta(1/R)$ by the last-half estimate there. Thus both rates are at least $\delta R/2$, the moduli are comparable and the equation is
$$
             e^{\alpha(T+u_l)}(1+O_\delta(1/R))
               +(-1)^l e^{\alpha(S+u_1)}(1+O_\delta(1/R))=0,             \tag{5}
$$
where $u_l=X_l(\infty)$. Here $X_l(S)-u_l=O(1/R)$ uniformly by contraction.

Fix one such point $(T_*,S_*)$. Choose the solution $C_0$ of
$$
             e^{\alpha(C_0+u_l)}=(-1)^{l+1}e^{\alpha u_1}
$$
for which $T_*-S_*=C_0+O_\delta(1/R)$. Although $|C_0|$ can be large, it is now fixed. Keep $T$ in a small fixed tube about $S+C_0$ and take $S=S_*+t/\alpha$ with $t\ge0$, also allowing a narrow sector of displacements about this ray. Both growth rates stay above $c_\delta(R+t)$ and both sizes are comparable to $R+t$. Terminal rotations can be made at the cutoff with bounded extra lengths on the indicated sheets. Thus (5) holds as an expansion of the scalar field in the tube with $R$ replaced by $R+t$. Divide by $e^{\alpha(S+u_1)}$. The limiting scalar equation has a unique simple zero in a small fixed disk about $T-S-C_0=0$. Rouché gives a simple graph passing through the chosen point and extending along the sector. All other identities continue on it since the common curve through the point is one-dimensional and the scalar zero is simple. This gives on a sector at infinity exactly
$$
                              T=S+C_0+o(1).
$$
The direct and reflected graph theorem forces the equation of a single original circle. Continuing its polynomial identity back contradicts the arc. This excludes (4).

## 3. Forcing a fixed pair of lifts

Consider a component of $H>A_0$ for a sufficiently large fixed $A_0$. It is simply connected by the minimum principle. On its conformal disk put $h=\log|T|=H+O(1)$. Over the second end $p_z$ use $v=\log|S|$ and let $\theta,\varphi$ be the signed deviations of $\arg(ikS/2),\arg(ikT/2)$ from $\pi/2$ modulo $\pi$ when small. For $\varepsilon=10^{-8}$ and $C_0'$ sufficiently large,
$$
 \begin{array}{rl}
        v\ge C_0' E,\quad h\le v &\Longrightarrow |\theta|<\varepsilon,\\
        v\ge C_0' E,\quad v-2\le h\le v &\Longrightarrow
                                |\theta|,|\varphi|<\varepsilon .
 \end{array}                                                              \tag{6}
$$
Indeed every one of these second lifts is reflected. Failure gives (4) by (1), with $\delta=(k/2)e^{-2}\sin\varepsilon$ or smaller. This choice of the second end avoids imposing any condition on a pair of direct ends in the transition.

We give the passage to the measures explicitly. Apply the subharmonic inequality (3)–(5) of the [fixed pair proof](one-wave-paired-lifts.md) on this disk. Its angles and logarithms are exactly (6). With $B_0$ the harmonic extension of $C_0'E$ from each circle, its scalar variable is $v-\max(h,B_0)$, and its angular terms are supported where this variable is between zero and one. The term using $\varphi$ occurs only for $h>B_0-1$. Thus (6) suffices even though the second end chart has many disjoint lifted pieces. The functions glue by zero on their inactive parts. The mean inequality gives
$$
              \langle h_{p_z}(\eta)\rangle\le C+C\langle E^2\rangle .
$$
The means of $D_1$ are bounded by (2) applied at the *other* first puncture $p_w$. Hence (2) for $\eta$, the squared-density bounds and absorption of $\log^2(2+D_1+D_2)$ bound the means of $D_2$ and $E^2$. Both second height means are bounded. In particular $E$ has a positive harmonic majorant $B_1$ with absolutely continuous measure, by weak compactness of the $L^2$ data on circles.

For each second lift $j$ over either end let $V_j$ be its harmonic height pulled back to the original disk and restricted to this conformal disk. Take a common large cutoff $A_1$. The functions $(V_j-A_1)^+$ have disjoint positive sets and their sum differs from the sum of the two end heights by a bounded amount. Their least harmonic majorants $p_j$ satisfy $p_j\le V_j$ and $\sum_j p_j(0)<\infty$ on the conformal disk, by monotone convergence of the circular means. Put $P=\sum_j p_j$.

As in (7) of the fixed pair proof we have
$$
                             H\le C(1+B_1+P).                             \tag{7}
$$
For detail, in the reverse strict region the other size is at most $C'e^P$, and (1) bounds the access cost by $e^{C'E}$. The large actual coordinate $T$ has magnitude $e^{H+O(1)}$. After subtracting the plane the positive logarithm of the modulus of either signed field is bounded, for any fixed small $\epsilon>0$, by
$$
           C_\epsilon M^{C_\epsilon}+\epsilon |T|
                  +C_\epsilon(1+e^P+\sqrt{|T|(1+e^P)}).
$$
This follows by the uniform trace estimates used for (5) and the characteristic formula, with the full plane subtracted on both traces. The second trace costs at most exponential growth in its unfolded size; on an ordinary tile use the scattered bound. The kernel has the displayed square-root cost. In particular these bounds apply also with the second projection in the compact part. Choosing $\epsilon$ small and then the constant in (7) large confines $\arg(ikT/2)$ to within $1/8$ of $\pi/2$ modulo $\pi$ in the reverse strict region.

On a component of that region the imaginary part of a holomorphic logarithm of $ikT/2$ is bounded by connectedness. Its real part has bounded square means on the component's conformal disk by harmonic conjugacy. Hence the positive harmonic difference $H-C(1+B_1+P)$ there has absolutely continuous measure. Almost all radii of this disk have interior limits in the original parameter disk by the boundary argument in Section 3 of the fixed pair proof. In fact the first projection stays in a horoball, so (2) gives bounded distance means and hence interior limits for that projection almost everywhere. Innerness on the original disk and Lindelöf's theorem exclude escape of the conformal map to the boundary on a set of positive length, as proved there. Its interior limits are on the component boundary and still in $H>A_0$ since $C>A_0$. The difference thus has radial limit zero almost everywhere, which proves (7).

Apply the same boundary argument on the conformal disk of $H>A_0$. The singular part of $H$ on it is $H-A_0$. This function is nonzero on a nonempty such component, which exists since the original nonzero measure is singular and $H$ is unbounded. By (7) that singular part is dominated in measure by $C$ times the sum of the measures of the $p_j$, so it shares nonzero mass with at least one fixed $V_j$. The resulting positive harmonic function dominated by $H-A_0$ and $V_j$ on the component extends by zero to a subharmonic function on the original disk, by the bound at its interior boundary. Its least harmonic majorant there is nonzero and dominated by both $H$ and the original $V_j$. Thus the two measures on the **original disk** have a nonzero common part. No unrestricted sum over the lifts on that original disk was needed.

## 4. Contradiction on the selected lifts

Use the [all-scale comparison (1)–(3)](affine-comparison-on-every-scale.md) for this fixed pair. Its proof uses the two holomorphic half-plane coordinates, singular measures and interior limits when both projections stay compact, which we have by normalization and covering. In particular write $z=\log T$, $v=\log S$ on the fixed lifts, using translated coordinates $T-b,S-b$ instead for two direct ends if desired. The logarithms differ from the half-plane coordinates by fixed constants and exponentially small errors because the end parameters have simple zeros. There are centers with
$$
                 v_c=L+o(L),\qquad z_c=qL+o(L),\qquad L\to\infty,\ q>0 ,
$$
for which on every sufficiently large fixed disk of displacements of $v$ the relation
$$
                          z-z_c=q(v-v_c)+o(1)
$$
holds at joint zeros with missed projections on both axes of length $o(1)$ on smaller disks. Here $q$ is a positive finite differentiation ratio on the common part. The compact path cost is $O(1+L)$ since the lifts are fixed and the earlier turns can be taken at cutoff circles.

If the second lift is reflected, choose whichever coordinate has larger modulus at the centers, passing to a subsequence. A bounded imaginary change of $v$ with real change tending to zero can make that coordinate have real incident exponent of absolute value at least $k/4$ times its modulus. Indeed take the desired angle displacement modulo $2\pi$, dividing by $q$ for the first coordinate, and approximate it by points of the covered disk. Both moduli change by factors tending to one. This gives (4) with a fixed positive margin, a contradiction.

If both ends are direct, put $X=T-b,Y'=S-b$, so the scattered traces in these translated coordinates are small. More precisely their bounds and derivative bounds on the rays are $C e^{Cn+C\sqrt{|X|}}$ and $C e^{Cn+C\sqrt{|Y'|}}$ with compact variations at most $C e^{Cn}$, by Section 1 of the direct and reflected graph proof for empty lists. Here $n$ counts the cutoff turns, including those for the two lifted logarithms. Translation of the ray changes only bounded angles at the cutoff. Section 4 of the all-scale proof for two ordinary poles now applies. To recall the argument, if one size dominates by a factor tending to infinity, rotate it as just described. The scattered field costs at most
$$
          C(1+n+\sqrt{|X|}+\sqrt{|Y'|}+\sqrt{|XY'|})
$$
in positive logarithm by the characteristic formula. It cannot cancel the growing sign. Thus $q=1$ and the moduli are comparable. Apply the modified-coordinate conclusion (3) there to $(\log X+\log Y')/2$. We can take a point where this quantity has imaginary part in $\pi\mathbb Z$, with bounded displacement from its central value. Hence $XY'$ is positive real, $|X|,|Y'|$ are comparable, and $n=o(L)$ by the center estimates. The [oscillatory estimate (4)](separating-the-two-exterior-measures.md) for the two small traces gives a bound $C e^{Cn}|XY'|^{-1/4}=o(1)$ for both scattered parts. This estimate is an integral on the two characteristic paths and uses no rational exterior map once the trace bounds hold. The incident moduli are reciprocal, so they cannot both be canceled. This excludes the last pair.

Thus no off-circle arc as in Section 1 exists. Section 7 of the nonparallel proof now applies without a direction restriction. A point of the competitor outside the true solid gives a last exit in the common exterior and a forbidden arc by Rellich uniqueness. For an included competitor contact with each original circle is open and closed there unless such an arc already occurs. An entirely retained circle includes its filled disk since the competitor exterior is connected. A missed circle gives a free collar. The component of free fluid in the first reflected tile adjoining this collar can have no relative boundary there, since that would give the forbidden continued arc. Thus the entire tile including its center is free, using solidity at the center. The bounded field and first derivatives near that point would give bounded traces by differentiating the characteristic formula along the two finite actual paths and using Gronwall, as in Section 7 there. The one-reflection trace grows exponentially on a growing ray by the leading trace estimate used in (5), a contradiction. This proves the theorem.

**What worked.** A single specified direct end can be compared to all lifts over the second variable's *opposite* infinity, which are automatically reflected. This supplies the two angular restrictions in (6). The harmonic majorant then selects a fixed partner over either infinity, permitting the direct comparison or the oscillatory estimate. [Checks](check_fixed_array_end.py) test the choice of end, the scalar continuation tube and the scale margins.

**Scope.** The proof treats arbitrary competitors but assumes the true solid is a finite planar disk array. In particular the reflections, growth and contraction in Section 2 are properties of the true circles. This is not a proof for arbitrary true solids or for higher dimensions.
