# Transporting all four rows using only one measured wave

We keep the [planar circular limit](a-forced-circle-at-the-crossing.md). The sound-soft obstacles are $K_n\cup C_n$ and $W_n\cup C_n$ in a fixed ball, with $C^2$ boundaries and connected exteriors. At frequency one the central radial graphs converge in $C^2$ to the circles of radii $a,b$ of the [order 1 and 20 crossing](two-prescribed-annulus.md). The common material lies in $|x|\ge b+\delta$, $\delta>0$. Assume agreement of both full complex patterns at two distinct prescribed directions for every $n$. Allow the directions to vary **without any angle restriction**, including exact opposites.

For one of the two waves let $H_n^1$ be the real span of the real and imaginary parts of its total field for the smaller configuration. Write $\Omega_n=\operatorname{int} W_n\setminus K_n$. Use zero extensions on material.

**Theorem.** Suppose for each fixed bounded disk $B$ there is a constant $M_B$ such that
$$
                     \|u\|_{L^2(B)}\le M_B\|u\|_{L^2(\Omega_n)}
                                  \qquad(u\in H_n^1).              \tag{1}
$$
Then
$$
           \sup_{|x|=z_*}\operatorname{dist}(x,C_n)\to0,\qquad
                               z_*=b^2/a.                        \tag{2}
$$
In each Hausdorff limit of the surrounding material **all but finitely many** rays have first hit radius exactly $z_*$, and no first radius exceeds $z_*$. The three conclusions about continuation in the [inner arc theorem](continuation-across-one-inner-arc.md) hold. In particular a fixed short arc of the inner graph with uniformly bounded holomorphic extensions to a fixed neighborhood precludes agreement.

**Corollary.** In the geometry above, (1) and hence the theorem follow from the local capacity assumption
$$
 \int_0^1\omega(s)\frac{ds}{s}<\infty,\qquad
 \omega(s)=\limsup_{n\to\infty}\sup_x
         \operatorname{cap}_{H^1(\mathbb R^2)}(C_n\cap\overline B_s(x)).
                                                                    \tag{3}
$$
Thus in the situation of (3), two prescribed waves distinguish the two configurations eventually if the surrounding material avoids even one fixed open disk meeting $|x|=z_*$, or if the uniform inner arc hypothesis holds. Neither outgoing pattern has to be bounded away from zero. For example this covers arbitrary arrays in the [small disk condition (3) here](vanishing-local-capacity-near-the-crossing.md) under either geometric test. For directions separated from opposite incidence, that earlier proof excludes agreement under the capacity condition alone.

To verify the corollary use Sections 1–3 of that [capacity proof](vanishing-local-capacity-near-the-crossing.md). For the single wave, on subsequences with limiting direction the total fields are locally bounded in $L^2$, with strong local subsequential convergence. Their real and imaginary parts in the limit are independent on the gap. Indeed a real relation propagates by that proof to the far exterior. No nonzero real sinusoid of the limiting plane wave decays at infinity, whereas its outgoing correction does. Thus on each such subsequence the two-by-two real Gram matrix on a compact subannulus is bounded below, which proves (1) by contradiction. No independence assertion for **four** limiting exterior fields enters.

The key point in the theorem is local. Integrating two controlled derivatives on one small circle bounds the other two fields there. This works even if the controlled rows both vanish at the limiting contact and even if the small circle is not initially known to avoid the material.

## 1. The angles where two rows determine the zero coordinates

The real and imaginary parts of the two complex fields are independent in the gap for each $n$, also for opposite directions by [the real independence argument](two-prescribed-eigenspaces.md). Take a real orthonormal basis on the gap starting with two rows for $H_n^1$. Denote the resulting column by $U_n$ and its first two entries by $G_n$. By the gap compactness in [Section 1 of the local growth proof](local-field-growth-at-the-nearest-component.md), pass to a subsequence such that $U_n$ on the gap converges to an invertible real recombination $U^*$ of the four circular modes
$$
                  Z_j(s)\cos(j\theta),\quad Z_j(s)\sin(j\theta),
                                         \qquad j=1,20 .
$$
There is convergence in $C^1$ up to the two moving edges from the gap side. Indeed the uniform gap $H^1$ bounds, extension by zero for the gap restrictions and the two-dimensional Sobolev bounds give $L^p$ bounds for every fixed finite $p$. The boundary $W^{2,p}$ estimates in uniform $C^2$ graph patches with zero data give compactness of first derivatives there. On compact interior patches one has smooth convergence.

Take a Hausdorff limit $C$ of the common material. For this argument allow $C=\varnothing$ to represent a subsequence of empty sets. In the component of $\{|x|>a\}\setminus C$ containing the limiting gap, (1) gives smooth convergence on compact sets of $G_n$ to the first two rows $G^*$ of $U^*$, continued by the circular formulas. This follows by interior estimates and uniqueness of continuation. This component cannot reach infinity. Indeed the original first complex field has an exterior limit on a subsequence by the [uniform exterior estimate](unrestricted-planar-enclosure.md). Its coefficients in $G_n$ are bounded by the gap norm, bounded above since the restrictions to a fixed compact subannulus have norm comparable to the gap norm and the original field is bounded on that subannulus if there is a passage to infinity. For the latter bound, apply Sections 3–4 of the [fluid disk proof](planar-doubling-along-fluid-paths.md) from the far exterior to that subannulus. Thus in the far exterior the limiting total field would be a combination of decaying circular modes, impossible for a plane wave with outgoing correction. In particular every ray has a first hit at finite radius.

Use independent coordinates $z=x_1+ix_2$, $v=x_1-ix_2$ for the analytic continuation. Write $G^*$ in the signed basis $Z_{|m|}(s)e^{im\theta}$, $m=1,-1,20,-20$, with a constant complex $2\times4$ matrix $T$ of rank two. This is just an invertible change from real cosines and sines followed by the two rows. Put $\lambda=a/b$ and $q_{j,d}=Z'_j(d)$. We use the columns
$$
    B(z)=T\big(q_{|m|,b}(z/b)^m\big)_m,\qquad
    A(z)=T\big(q_{|m|,a}(\lambda z/b)^m\big)_m .
$$
These are the projections of the two derivative columns of Section 2 of the [forced circle proof](a-forced-circle-at-the-crossing.md), now including the angular phases in $z$.

**Claim.** The Laurent polynomial $\det(B(z),A(z))$ is not identically zero. Consequently off a finite set of ray angles it is nonzero at every positive radius.

For a pair of signed labels $m,l$ of different absolute orders, the coefficient of $(z/b)^{m+l}$ is, with the corresponding column ordering,
$$
 \det(T_m,T_l)\,q_{|m|,b}q_{|l|,b}
     \left(\frac{q_{|l|,a}}{q_{|l|,b}}\lambda^l
                 -\frac{q_{|m|,a}}{q_{|m|,b}}\lambda^m\right).
$$
The four exponents $21,19,-19,-21$ are distinct. The parentheses do not vanish since the two real derivative ratios have opposite signs by the radial zero counts. If every such minor vanishes, rank two requires the two columns in one order to be independent and both columns of the other order zero. The constant term is then nonzero since $\lambda^j\ne\lambda^{-j}$. This proves the claim.

## 2. Recovering the other rows along the ray

Take a ray outside this exceptional list and let $p$ be its first hit with $C$, $r=|p|$. We consider three possibilities:
* $r<z_*$,
* $r>z_*$,
* $r=z_*$ with the stated uniform analytic inner arc about this angle.

We will exclude each. In the third case the arc refers to the radius of $\partial K_n$ as a function of angle. The argument below is for one fixed ray.

We use the histories (8)–(11) of the [forced circle proof](a-forced-circle-at-the-crossing.md). We recall the details relevant to not having bounds for the last two rows. With a fixed anchor $c$ in the gap and trial variables $x,y$, the histories $P^z,Q^v$ satisfy
$$
 \begin{aligned}
       \Phi(z,v)&=P^z(z,v)+Q^v(z,v),\\
       dP^z&=J_{z,\bar c}\alpha,\quad
       dQ^v=J_{c,v}\beta,\quad
       \partial_z U_n=P^z_x(z,\bar z)+\overline{P^z_y(z,\bar z)}
                                                        +\alpha/dz .
 \end{aligned}                                                    \tag{4}
$$
Here $\Phi$ is the complexified field, $\partial_z=(\partial_1-i\partial_2)/2$, $J_{u,w}(x,y)=\sum_{l\ge0}(-(x-u)(y-w)/4)^l/(l!)^2$, and subscripts $x,y$ differentiate the trial variables only. The differential $\alpha$ on the horizontal access is the actual anchored derivative $\Phi_z(z,\bar c)\,dz$. The physical formula in (4) uses the conjugate access vertically. The moving $v$ below instead follows zeros. One may keep all trial functions in the fixed norm of square summable Taylor coefficients weighted by the powers of the bidisk radii as there. Derivative evaluations are uniformly bounded on the smaller bidisks used here.

**Starting and following the first zero.** Near the outer wall the first two rows have smooth convergence on a fixed fluid patch since the common material is separated. The reference outer zero at $v=b^2/z$ is simple in at least one of those rows, by $B(z)\ne0$. Its nearby zero $v=v(z)$ agrees with $\bar z$ on the actual outer arc, hence is a common zero of all four rows by holomorphic uniqueness. All rows are physically defined across this wall for each $n$. Moreover the inverse zero coordinate exists on a fixed smaller patch by convergence for the first two rows and the nonzero reference derivative of $b^2/z$. Thus the outer wall gives a uniformly holomorphic reflection on a patch. All four histories converge across that patch. To see the last statement apply equation (3) of the [inner arc proof](continuation-across-one-inner-arc.md) starting on the outer arc, with the gap now on its interior side. The test is just that the known side of the graph maps to the opposite side of its conjugate graph. The linear equation continues each vertical history from the known gap values. Reflection gives the horizontal one. The estimates there apply because we have $C^1$ gap convergence up to this arc.

On any compact initial part from the outer wall to strictly before both $p$ and radius $z_*$, the first two rows converge on a narrow sector and thus on the characteristic product with the conjugate gap by the triangle integration in [Section 1 here](continuation-through-the-inner-wall.md). Their common simple zero continues near $v=b^2/z$ by $B(z)\ne0$, using finitely many row patches and uniqueness on overlaps. For all four rows differentiation at this zero gives
$$
          \alpha=-(P^z_x+Q^v_x)(z,v)\,dz
             -\left((P^z_y+Q^v_y)(z,v)+\Phi_v(c,v)\right)dv .      \tag{5}
$$
Once $v(z)$ is known, this is linear in the unknown horizontal history with coefficients converging on the compact path. Indeed $Q^v$ and the vertical anchored derivative are known in the gap and the short initial collar. Hence the last two horizontal histories converge to their circular values too, by integration of (4)–(5). This convergence holds in a neighborhood of each compact part by the same argument there. The equations give the actual horizontal histories because the common zero identity persists and each physical horizontal germ continues along the fluid access.

**At and beyond the change of coordinates.** In the third case the assumed inner arc extends all vertical histories across the inner boundary on a fixed patch, by the same equation (3) of the inner arc proof. Thus we can use (5) also near the hit. In the second case the first two rows converge on a sector reaching **beyond** $z_*$, since that part of the ray is clear. Sections 1–2 of the [inner-wall continuation](continuation-through-the-inner-wall.md) applied to these two rows give a uniformly holomorphic reflection across the inner arc. In detail, for horizontal $z$ moving down from the outer arc to the inner edge the outer zero in the vertical coordinate is simple in some row by $B(z)\ne0$, and all its vertical arguments have their conjugates in the clear sector. The two vectors for the inner and outer zeros in equation (3) there at the inner edge are nonzero multiples of $A(z_*e^{i\theta})$ and $\overline{B(z_*e^{i\theta})}$, where $\theta$ is the angle of our ray. The first vector is real and the determinant is nonzero by Section 1. The one-sided differential equation there therefore supplies the reflection with a uniform patch and convergence. As before it extends the vertical histories for **all four** rows. We do not assume bounds beyond the outer wall for the last two in this step. Equation (5) now carries their horizontal histories to a short distance beyond $z_*$ too.

In the second case continue using two zeros $(z,v),(I,v)$ with reference values $v=b^2/z$, $I=\lambda^2 z$. These start in the short overlap just obtained. The inner zero comes from the reflection at the inner arc, by the identity theorem, with the same vertical coordinate. Write
$$
 \begin{aligned}
  A_o&=(P^z_x+Q^v_x)(z,v),& D_o&=(P^z_y+Q^v_y)(z,v),\\
  A_i&=(P^I_x+Q^v_x)(I,v)+\Phi_z(I,\bar c),&
  D_i&=(P^I_y+Q^v_y)(I,v).
 \end{aligned}
$$
Differentiating gives the equations
$$
        \alpha=-A_o\,dz+A_i\,dI+(D_i-D_o)\,dv,\qquad
        \beta=-A_i\,dI-D_i\,dv .                                 \tag{6}
$$
The first two rows determine $dI,dv$ using the actual horizontal increments of these rows. Indeed the two columns there at the reference span $A(z),B(z)$ and are independent. Thus their states converge on every compact preterminal part, by the ordinary differential equation argument after (11) in the forced circle proof. For the last two rows, (4) and (6) are then linear in their two moving histories, with the earlier evaluation at $I$ known. This last assertion uses finite induction: subdivide the compact segment so that the reference values $\lambda^2 z$ in each next piece lie strictly in the already covered part, starting with the inner collar and gap. This is possible by the fixed factor $\lambda^2<1$. Use slightly smaller neighborhoods if necessary. Consequently the last two histories converge on every compact preterminal part as well. The equations continue the actual horizontal histories by holomorphic uniqueness from the overlap, even if the auxiliary vertical history has to be followed on another sheet.

**Near the hit.** In (5) the known vertical arguments stay in a fixed compact patch of the gap or its extension. In (6) the earlier reference coordinate $\lambda^2 p$ lies strictly before the hit and in the fluid. Thus all the earlier coefficients just used are bounded with convergence on fixed neighborhoods. Let $X$ collect the moving histories for **all four** rows and the zero coordinates in use. In a sufficiently small fixed state neighborhood of their circular values at $p$ we have on fluid paths
$$
              |X'|+|\nabla U_n|\le C(1+|\nabla G_n|).            \tag{7}
$$
Indeed (4) bounds the first two anchored increments by the right side times $|dz|$. The corresponding nonzero entry in (5) or invertible minor in (6) bounds the moving coordinate derivatives. Substitution back into all four rows then proves (7). On each configuration the first two anchored derivatives are holomorphic along the fluid paths, locally on their continued branches. These equations continue the states until they leave the chart. There is no presumed derivative bound for the other rows. In particular a path starting well inside the chart with sufficiently small integral of $(1+|\nabla G_n|)\,ds$ stays there. These are local statements about continuation from the chosen access, with no requirement of returning to the same history on a loop.

## 3. A circle around the contact and a ball tangent to the material

The $L^2$ bound (1) and the Helmholtz equation give a uniform bound on the Dirichlet integral of the two entries of $G_n$ in a fixed neighborhood of $p$. Test the equation with the field times a cutoff squared and use the zero trace on material. For $0<h_-<h_+$ small, Cauchy–Schwarz gives
$$
  \int_{h_-}^{h_+}
       \left(\int_{\partial B_h(p)}|\nabla G_n|\,ds\right)^2
                                      \frac{dh}{h}\le C .          \tag{8}
$$
Use the zero extensions, so the integral includes only actual fluid gradients almost everywhere. First choose $h_+$ sufficiently small and then the logarithmic interval sufficiently long. For every large $n$ some $h\in[h_-,h_+]$ has the integral of $1+|\nabla G_n|$ on this circle as small as needed in (7).

Start on the circle at its point on the chosen ray of radius $r-h$. These starting points run over a fixed compact preterminal part. By Section 2 the starting states are uniformly close to the reference at $p$ by our choices. The full field $U^*(p)$ is nonzero by the [radial check](weak-obstacles-at-every-exterior-radius.md), Section 2, and invertibility of the recombination. Follow the circle up to any first material point. Equation (7) ensures that all four physical entries together stay within $|U^*(p)|/2$ of this reference, by reducing the prescribed smallness if needed. Such a first material point is impossible by the zero trace and continuity for each $n$. Thus the circle is clear and all four entries are bounded there. The maximum principle gives a uniform bound throughout the enclosed fluid, using a multiple of $\cos(x_1-p_1)$ to dominate both signs of each field in this small disk. In particular **all four fields are uniformly bounded on the fixed disk** $B_{h_-}(p)$, with zero extension.

We finish with the local gradient comparison. We include the change in the center of the comparison disk because $p$ need not be closest to the origin. Choose a fixed point $o$ of the ray strictly before $p$, as close as needed with $|p-o|<h_-/10$. Let $y_n$ be a closest point of $C_n$ to $o$, and take a subsequence with
$$
             y_n\to y,\qquad R_n=|y_n-o|\to R_0>0,\qquad
                      y=o+R_0 e,\qquad R_0\le|p-o|.
$$
Positivity follows from clearance at $o$. The open ball $B_{R_0}(o)$ is in the limiting fluid. Thus all four fields converge there to $U^*$ on compact subsets, by the bound just obtained, convergence near $o$, and ordinary continuation. Use a real row $u_0$ with $u_0^*(y)>0$, possible by nonvanishing, and travel from $o$ toward $y_n$ along unit direction $e_n=(y_n-o)/R_n$. Stop at the first point $s_n$ where
$$
                          |\partial_z(u_0-u_0^*)|=\eta
$$
for a fixed small $\eta>0$. There is such a stop before $y_n$ and $s_n\to y$, by compact convergence on the open segment and zero trace at $y_n$. A derivative bound to the end would contradict $u_0^*(y)>0$.

Section 2 of the [local growth proof](local-field-growth-at-the-nearest-component.md) gives, uniformly from $o$ to the stop,
$$
    U_n-U^*=o(1),\qquad
    \partial_z(U_n-U^*)=E_n U^*(y)+o(1),\qquad
    E_n=\partial_z(u_0-u_0^*)/u_0^*(y).                            \tag{9}
$$
Here $u_0$ depends on $n$. To check all local hypotheses, translate by $o$ and rotate to put $e_n$ on the positive axis. Near $y$ we have the uniform field bound on a fixed disk, a limiting interior segment with smooth convergence up to every strict initial point, and no material at distance less than $R_n$ from $o$. The comparison circle of that proof uses the logarithmic angular energy estimate in this fixed disk and positive values on the interior segment. The boundary measure of $u_0$ is positive locally and dominates those of the other fields. The growth bound (8) there uses only $|\xi-o|\ge R_n$ for each material point $\xi$ in this disk and bounded radial derivatives before the stop. The logarithmic potential comparison and subtraction of derivatives at $s$ and $o+(R_0-h)e_n$ now apply without change. The reference functions need only smoothness here. The rotation contributes the same unit factor to all complex derivatives and cancels in (9). On the part away from $y$ use ordinary compact convergence. This argument involves no circular assumption around the new center $o$.

Choose $o$ close enough to $p$ that the chart at $p$ works on this final segment and the reference at $y$ has the same rank and value separation. The latter follows from the full four-row test (3) of the radial check, keeping the same side of the transition in the first two cases and using just the outer column in the analytic arc case. In that case shrink the patch to stay inside the extension. Equation (9) bounds all gradients on the segment and the difference from the reference gradients tends to zero in the integral along it. Indeed the differences converge on strict initial parts and are bounded on the remaining short part. The size of the gradient bound can be chosen independently of sufficiently close $o$ by using a row nonzero already at $p$. The starting state at $o$ converges by Section 2. Thus (7) keeps the lift in the chart and the states converge to the reference at the stop. For this convergence one may integrate (4)–(6) using the physical derivatives in (4) and continuous dependence, or first take strict initial parts and bound the variation on the final short part by (7).

Finally (4) and (5) or (6) give for the four entries
$$
                      \partial_z U_n=D_n+B_n\tau_n',
$$
where $D_n,B_n$ converge at the stop to their reference values at $y$, and $\tau_n'$ consists of the bounded derivatives of the moving zero coordinates. The reference satisfies the same identity. Subtract it, pass to a subsequence at the stop and use $|E_n(s_n)|=\eta/u_0^*(y)$. Equation (9) puts $U^*(y)$ in the complex column space of the reference $B_n$ limit. This contradicts the value separation just checked. The three cases are excluded.

## 4. Conclusion

Only the finitely many exceptional angles of Section 1 can have a first radius different from $z_*$. Lower semicontinuity excludes even one larger radius since it would imply larger radii on an open interval. Closedness gives the entire circle in $C$. Applying the argument to subsequences proves (2). A uniformly analytic arc would contain a nonexceptional angle, and all three alternatives there have just been excluded. The remaining two conclusions in the inner arc theorem follow by Section 3 there using only the compactness of the four gap restrictions and this impossibility.

**What worked.** The first two rows suffice to follow the zeros on all but finitely many rays. The equations for the other two histories are then linear. Controlling the length of a circle measured by the first two gradients bounds the remaining fields on an entire neighborhood, irrespective of how many obstacles are inside it. A new center for the nearest-point comparison lets the argument work at first hits along rays.

**What remains.** Without the uniform inner arc, a general first hit exactly at $z_*$ still needs a continuation through the inner wall. Without (1) the small-circle step lacks the uniform energy bound. The theorem does not require small total capacity and does not resolve the general two-wave problem.

[Checks](check_two_bounded_rows.py) verify the Laurent coefficients, the exceptional-ray calculation on examples, and the translated kernel inequality used in the gradient comparison.
