# One prescribed plane wave distinguishes rational exterior maps with no pole at their centers

Let \(f_i\), \(i=1,2\), be rational functions, regular and univalent on \(|t|\ge1\) as maps of the sphere with simple pole at infinity. They parametrize the exteriors of filled planar Jordan obstacles \(D_i\). Suppose
\[
                            f_1(0), f_2(0)\ne\infty .
\]
**For every \(k>0\) and every prescribed traveling plane, equality of the complex far fields implies \(D_1=D_2\).** All noncentral poles, their multiplicities, the degrees, capacities and locations are free. The result permits two different rational functions, and is separate from the [finite Laurent theorem](laurent-against-semialgebraic.md).

If a map has no finite pole it describes a disk, covered against arbitrary rivals by the [disk result](../scratchpad/soft-disk-angular-fibers.md). Henceforth each map has at least one finite pole. We first show that the incident part detects the distinguished inverse root after any continuation, including around loops where the lifted total can have nontrivial periods. Then we reduce the two maps to a common rational function on two parameter circles and use the [two-track theorem](two-pole-track-rigidity.md).

## 1. Analytic continuation with one entire characteristic trace

For one of the maps put
\[
 f^\#(v)=\overline{f(\bar v)},\qquad
 A(t)=f(1/t),\qquad B(v)=f^\#(v),\qquad \lambda=k^2/4 .
\]
Use the punctured parameter sphere \(X\) omitting the poles of both \(A\) and \(B\), including 0 and infinity. They are disjoint sets of poles because every finite pole of \(f\) lies strictly inside the unit disk. In characteristic coordinates \(Z=x_1+i x_2,\ W=x_1-i x_2\) write the complexified physical total as
\[
             G(t,v)=U(A(t),B(v)).
\]
At the basepoint \((1,1)\) this is holomorphic by analytic homogeneous Dirichlet regularity. Its local equation and trace are
\[
          G_{tv}=-\lambda A'(t)B'(v)G,\qquad G(t,t)=0.                  \tag{1}
\]
In particular the diagonal is the complexification of the true wall. Write \(a(t)=G(t,1), b(v)=G(1,v)\) for its two characteristic traces.

We will continue (1) using the formula, with \(Q(s)=G_t(s,s)\),
\[
 G(t,v)=\int_v^t Q(s)R(t,v;s)\,ds,\qquad
 R(t,v;s)=\sum_{n\ge0}
     \frac{[-\lambda (A(t)-A(s))(B(v)-B(s))]^n}{(n!)^2}.                 \tag{2}
\]
Direct differentiation gives (1) and the specified diagonal derivative, since the kernel is 1 at both endpoints and its other endpoint derivatives drop out in the mixed derivative. Uniqueness follows locally from the analytic Cauchy problem on the diagonal. On a continuation of \(Q\) the integral uses the corresponding paths in the covering. In particular continuation of \(a\) along a path from 1 supplies continuation of \(Q\) there, by the scalar equation
\[
                Q(t)=a'(t)-\int_1^t Q(s)R_t(t,1;s)\,ds.
\]
This is a second-kind Volterra equation with holomorphic kernel over each compact path. Its iterates have a factorial bound by ordering the integration variables along the path. It yields successive holomorphic germs by keeping each previous history and solving on a short final disk. The analogous identity from \(b'\) starts with \(-Q\) and has the same property. No derivative of \(A\) or \(B\) is inverted.

Call a trace small entire in a physical coordinate if it is the pullback of an entire function \(H(z)\) with
\[
                         |H(z)|\le C\exp(C\sqrt{1+|z|}).
\]
Consider the two linear spaces of germs (1) with \(a\) small entire in \(A\), respectively with \(b\) small entire in \(B\). Each space is invariant under simultaneous continuation of \((t,v)\) around any loop of \(X\) based at 1. Indeed the specified trace continues along all paths, so the same is true of \(Q\). For the first space, continuing both variables around a loop changes the horizontal trace from its continuation in \(t\) alone by
\[
                  -\int_{\text{loop}}Q(s)R(t,1;s)\,ds .                \tag{3}
\]
Here the integrand uses the continued \(Q\) along the loop. This follows by splitting the path of integration in (2) at the initial basepoint. The correction is small entire in \(A(t)\), by the factorial series and compactness of the history. The horizontal trace continued in \(t\) alone retains its original value. The same argument with the endpoints exchanged proves invariance of the other space.

## 2. Periods of the physical germ and growth at a pole

For a loop inside the unit circle based at the rim, the horizontal trace \(a(t)\) has a continuation and its change is small entire in \(A(t)\). In fact \(A(t)\) stays in the physical exterior on the interior portion of that loop. At fixed \(W=B(1)\) use the compact-boundary layer for the scattered field. The physical factor \(A(t)-y\) winds the same number of times for all \(y\) on the connected wall. The jump of the Hankel logarithm is an integer multiple of the regular Bessel layer, small entire in \(A(t)\). To make the winding count on an open exterior loop one can start just inside the parameter circle using a short access stem from 1, then retrace it at the end. The fixed second characteristic lies on the wall. The formula there follows by an exterior limit, since the logarithmic singularity in \(B(1)-\bar y\) is integrable on the analytic wall, uniformly under a short transversal approach. Away from \(A(t)\) on the wall this gives a holomorphic trace in \(A(t)\). At the starting and ending rim germ the initial analytic solution and the entire jump give the continuation. Equivalently compute the jump at an exterior \(W\) and continue its entire kernel through the short initial boundary chart. The incident term has no jump. [Period computation](schwarz-period-exclusion.md)

The corresponding statement for \(b(v)\) holds for loops in the unit exterior. Consequently the simultaneous continuation of the native germ around each such interior or exterior loop differs from the initial germ by an element of the sum of the two spaces in Section 1. Indeed for an interior loop use (3) and the horizontal trace jump, and use the vertical argument for an exterior loop. This proves continuation and the same conclusion for **any** simultaneous loop. The interior and exterior loops generate the fundamental group of \(X\), using a thin overlap collar of the unit circle. More explicitly, a compact path can be represented by successively traversing the two regions, inserting short connecting arcs to 1 in their shared collar. Continuations of the native traces in the respective regions extend over that collar by the analytic crossing charts and their entire jumps. At each return to 1 the added germs continue everywhere by the Volterra equation, and their spaces are invariant. Thus \(Q\) is continuable along every path in \(X\). Homotopy invariance of analytic continuation then gives (2) on the product of the two universal covers.

Fix a first-coordinate lift \(t_*\) reached from 1 on a compact path. When \(v\) tends to a pole of \(B\) along a lift of a far \(W\)-ray, the values of **both** model spaces at \((t_*,v)\) are \(O(\exp(C\sqrt{|W|}))\). Here \(W=B(v)\) and the preceding access paths are fixed.

* For a small entire vertical trace \(b(v)\), integrate (1) over the rectangle of the two paths starting at \((1,1)\). The lengths in the respective physical coordinates are bounded by \(C\) and \(C(1+|W|)\). The free edge values grow at most as claimed, and the \(n\)-th integration contributes at most \((C(1+|W|))^n/(n!)^2\) by ordering in the two variables.
* For a small entire horizontal trace \(a(t)=H(A(t))\), define \(V(Z,v)\) by
\[
       V(Z,1)=H'(Z),\qquad
       V_v(Z,v)=-\lambda B'(v)\int_{A(v)}^Z V(\xi,v)\,d\xi .
\]
Then the \(Z\)-primitive of \(V\) from \(A(v)\), evaluated at \(A(t)\), solves (1) with that horizontal trace. Uniqueness from (2) gives the model germ. Along the \(v\)-path, \(A(v)\) has finite total variation, since the pole of \(B\) is regular for \(A\) in the sense of finite holomorphic value. The motion of \(A(v)\) on the terminal ray is along a converging Puiseux germ. For each \(n\) ordered integrations in \(v\) contribute length in \(B\) to the power \(n\) divided by \(n!\). The nested spatial primitives contribute at most \(C^n/n!\), by following the common ordered path of \(A(v)\) and then a final segment to \(Z\). This is the ordered-contour estimate in the [two-track proof](two-pole-track-rigidity.md). All spatial points used here stay compact, so \(H'\) is bounded on them. Summation gives the asserted estimate.

If the second parameter alone is continued around a loop before continuing to its final value, the difference in (2) from continuing both parameters simultaneously around that loop and then along their original paths is an integral along the fixed extra first-parameter history. At fixed terminal \(t_*\) it is small entire in \(B(v)\). Together with the two model estimates this proves that changing the access path to a given pole end changes \(G(t_*,v)\) by at most \(C\exp(C\sqrt{|W|})\) along the terminal ray. The comparison is for the same terminal inverse branch. Paths to different determinations near a multiple pole can each be compared with an appropriate direct access to that determination.

Take \(Z_*=A(t_*)\) in the physical exterior, with \(t_*\) on the native interior determination. On direct access to the pole at infinity of \(B\), \(|v|>1\), the native product formula gives
\[
  G(t_*,v)=\exp\!\left(\frac{ik}{2}
       ((d_1-i d_2)Z_*+(d_1+i d_2)W)\right)+O(\exp(C\sqrt{|W|})) .      \tag{4}
\]
This follows from the compact-boundary Hankel kernel on a fixed far ray. All finite poles of \(B\) are inside the unit circle and nonzero. On direct access through that interior to one of these poles, \(A(v)\) stays in the physical exterior and tends to a finite exterior point. The diagonal trace and the horizontal native exterior edge then give \(O(\exp(C\sqrt{|W|}))\) for the entire total, using the same ordered-contour argument in exterior charts. In detail, lift the \(A(v)\)-path to the logarithmic exterior parametrization, joining it at the end to the fixed \(t_*\)-chart by a compact path in the lifted exterior. The full path has bounded physical length, with an initial crossing chart at 1. The initial derivative of the horizontal trace in the physical coordinate is bounded along the compact history on this sheet. The track starts at 1 and stays inside the unit disk thereafter. One can choose the \(t_*\)-path in this same disk. These are precisely the continuation equations used in Section 2 of the [two-track proof](two-pole-track-rigidity.md).

By the access comparison, (4) and the finite-pole bound hold with the same distinction after arbitrary paths. Along the ray of maximal exponential growth of the incident term, the pole at infinity of \(B\) is thus distinguished from every other pole even if the field has infinitely many continued germs.

## 3. The rational maps agree up to an affine change of parameter

Choose \(Z_*=W_*\) large positive and outside both physical obstacles, avoiding the finite exceptional values below. At that point take the native inverse roots for both maps and the physical germs, using conjugate paths in the two characteristic coordinates. Equality of the measured columns identifies the germs by Rellich and analytic continuation. In the \(W\)-plane remove infinity, both sets of critical values of \(B_i=f_i^\#\), and the finite images under \(B_i\) of all punctures for the two corresponding parameter problems. Over this punctured plane each \(B_i\) is an unbranched connected finite covering.

Lift any loop from \(W_*\) and then continue along one common path to the far growing ray chosen in Section 2, using a path to that ray in the region of large \(|W|\). The resulting growth is of the form (4) exactly when the loop fixes the distinguished inverse root. Indeed the large exterior inverse is single-valued near infinity and belongs to the simple pole there. All other inverse roots near infinity lie at finite poles. Hence the two distinguished inverse roots have the same loop stabilizer.

For clarity, match the endpoints of lifted paths starting at the distinguished roots and covering the same path. The stabilizer identity makes this matching well defined and injective by reversing one access path. Connectedness makes it onto, and local inverse charts make it holomorphic in both directions. It extends over the finitely many missing points. Around a puncture, compactness and finiteness of the fiber force the connected cluster set into one point, so the singularity is removable as a sphere-valued map. The inverse extends in the same way. This gives a Möbius matching fixing infinity, hence an affine map. Conjugating back from \(B_i\) gives one rational function \(f\) representing the two exteriors on the outsides of two parameter circles
\[
                         \Gamma_i=\{|t-c_i|=R_i\}.
\]
Every finite pole of \(f\) lies strictly inside both circles, and neither center is a pole, by the initial hypothesis on \(f_i(0)\).

## 4. Unequal parameter centers are impossible

Suppose \(c_1\ne c_2\). After relabeling, \(R_1\ge R_2\). Choose a unit complex number \(e\) near \((c_1-c_2)/|c_1-c_2|\) so that
\[
 z_0=c_1+R_1 e,\qquad c_1+re\quad(r\ge R_1)
\]
are strictly exterior to the second disk. Also arrange that the segment from \(z_0\) to \(c_1\) avoids \(c_2\) and all finite poles of \(f\). This is possible by the strict exterior inequality in the indicated direction, the finiteness of the poles, and the fact that \(c_1\) is neither a pole nor \(c_2\). The segment is either exterior to the second disk or enters it just once, possibly ending at its rim. Indeed distance to \(c_2\) increases strictly in the direction \(e\) along that ray.

Immediately beyond \(z_0\) the two pullbacks of the physical total agree by continuation along the ray from infinity in the intersection of the two parameter exteriors. Thus the second physical field vanishes on an open arc of the image of the first rim. In the independent parameter variables \(Z=f(t), W=f^\#(v)\) its complexified zero identity continues initially along
\[
       v=\bar c_1+\bar e\,r,\qquad t=c_1+e R_1^2/r,\qquad r\ge R_1 .
                                                                        \tag{5}
\]
Here \(v\) stays in the conjugate second exterior and \(t\) runs along the chosen segment.

We verify horizontal access to its endpoint, since \(t\) might enter the second disk. Initially the second physical product gives the required continuations on the exteriors of the two copies of the second parameter disk. At a crossing of the second rim use the analytic boundary germ there and rectangular Goursat continuation in the second coordinate to reach any compact part of its lifted exterior. If \(t\) enters the disk, the second wall identity pairs this \(t\) with the reflected parameter
\[
                            v_2(t)=\bar c_2+R_2^2/(t-c_2).
\]
It stays in the conjugate exterior and ends at a finite point since \(c_1\ne c_2\). In the logarithmic exterior chart the equation for the derivative in \(W\) is
\[
       \partial_t U_W(f(t),W)
           =-\lambda f'(t)\int_{f^\#(v_2(t))}^W U_W(f(t),\xi)\,d\xi .
\]
Together with the zero trace at that moving point this supplies the continuation through the full segment, including \(c_1\). This is the construction in [Section 2 of the two-track theorem](two-pole-track-rigidity.md) with the characteristic variables exchanged and the circle translated and scaled. The reflected parameter may start its motion on a different angular part of the second rim from \(v\) in (5). Use continuous logarithms along the actual paths, starting at the physical crossing. All compact vertical accesses in the logarithmic exterior are available by the horizontal and vertical edge construction. In particular the horizontal edge at \(v=\bar z_0\) extends along the entire segment and across a neighborhood of its endpoint. Such continuation also permits a critical point of \(f\) along the segment, since the equation uses \(f'\) only as a multiplier.

To control large \(|W|\), subtract the entire physical incident term from the continued solution in both variables. The difference still satisfies the homogeneous equation
\[
                    G_{tv}=-\lambda f'(t)(f^\#)'(v)G.
\]
Its horizontal edge at \(v=\bar z_0\) is bounded on the chosen compact path and a small terminal disk. Its vertical edge at \(t=z_0\) is the native scattered trace. It grows at most as \(C\exp(C\sqrt{|W|})\) on the ray in (5) followed by a rotation through bounded arguments at large radius. This follows from the second physical obstacle's compact layer, since \(f(z_0)\) lies in that exterior. Integrate on this product of paths. Their lengths measured by \(|df|\) and \(|df^\#|\) are \(O(1)\) and \(O(1+|W|)\) respectively. The rectangular Goursat series therefore gives the same \(C\exp(C\sqrt{|W|})\) estimate for the scattered term throughout the continued product. The horizontal edge was prepared on the actual path (5), so uniqueness of continuation gives the zero identity of the total there.

Finally rotate the terminal \(v-\bar c_1\) at large modulus to the direction of maximal growth of the incident term in \(W\), using the simple pole of \(f^\#\) at infinity. Keep \(t=c_1+R_1^2/(v-\bar c_1)\) in its terminal disk. The total remains zero by the complex trace identity. The incident term now has modulus \(e^{k|W|/2+O(1)}\) since \(Z\to f(c_1)\) is finite. This contradicts the bound on the scattered term.

## 5. Concentric circles

Thus the centers coincide. A translation and scaling of the common parameter make the smaller circle the unit circle. All finite poles are inside it and none is at the center. If the two radii differ, the [two-pole-track theorem](two-pole-track-rigidity.md) applies at any one of these poles. This contradiction proves equality of the two circles, hence equality of their image solids.

**Scope.** The finite value of \(f_i(0)\) is used when comparing the growth of all changes of branch near the exterior pole and when continuing to the center in Section 4. The finite Laurent case has its own proof. Rational maps with a pole at zero and additional poles, and competitors outside the two stated shape classes, require further analysis.
