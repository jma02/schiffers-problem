# Three receiver readings distinguish translated shape templates

Fix a positive frequency \(k\), a single traveling incidence \(d\), and a finite or countable library of nonempty admissible sound-soft templates in \(\mathbb R^n,\ n\ge2\). Suppose their complex receiver columns \(F_\ell\) are distinct modulo the factors \(\chi_a(\omega)=e^{ik(d-\omega)\cdot a}\). Then **three common ordinary point receivers**, all in any specified open aperture, distinguish the template with a positive separation between each pair, uniformly over all their translations:
\[
 \inf_{a,b\in\mathbb R^n}
   \left(\sum_{j=1}^3|\chi_a(\omega_j)F_\ell(\omega_j)
                       -\chi_b(\omega_j)F_h(\omega_j)|^2\right)^{1/2}
   >0\qquad(\ell\ne h).
\]
For finite libraries these gaps have a positive minimum. Adding \(n-1\) receivers gives exact determination of both template and position. Individual positions need not be bounded.

For pairwise nontranslate templates a single \(d\) satisfying the hypothesis exists in any open subarc of any prescribed great circle. Each pair has finitely many exceptional directions on that circle, so their countable union leaves directions in the subarc. Translation covariance handles arbitrary placement of the true member as well. This is a deterministic selection at the prescribed frequency. [All-dimensional great-circle theorem](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/translated-columns-on-algebraic-curves.md)

One common incidence and one common triple of receiver directions also serve a countable prescribed set of positive wavenumbers. Remove the countable union of the pair-and-frequency exceptional directions on the chosen circle. The receiver construction below uses the same geometric chart for all these wavenumbers, so the countably many pair-and-frequency exclusions there can be imposed simultaneously. The frequency of the actual measurement is known. Finite libraries on finite frequency sets have a uniform inter-template margin; otherwise the guaranteed margins are for each pair and frequency separately.

The receiver argument applies to any nonidentically zero complex real-analytic columns with \(F_\ell(d)\ne0\). For a physical soft obstacle the forward optical theorem gives this automatically: the scattered column is nonzero by Rellich and the inability of a nonvanishing incident wave to satisfy the soft wall. The [five-receiver version](five-receivers-for-translated-templates.md) permits zeros at \(d\) even for abstract columns.

## One adjustable triangle inside the receiving aperture

Choose an integer \(M\ge2\), write \(\tau=1/(2M)\) and \(A=1-\tau\), and use receiver triples with
\[
      (x+y)/2=m(z)=Az+\tau d .
\]
For each \(z\ne d\), \(0<|m(z)|<1\), and all choices are
\[
       x=m(z)+\sqrt{1-|m(z)|^2}\,w,\qquad
       y=m(z)-\sqrt{1-|m(z)|^2}\,w,\qquad
       w\perp m(z),\quad |w|=1 .
\]
Fix any \(z\ne d\) in the aperture. The uniform bounds \(|m(z)-z|\le2\tau\) and \(\sqrt{1-|m(z)|^2}\le2\sqrt{\tau}\) put a whole open chart of triples inside the aperture when \(M\) is sufficiently large. The three sites are distinct; for example \(x=z\) would make \(y=(1-2\tau)z+2\tau d\) a strict convex combination of two different unit vectors. On these triples one can compute the following two translation invariants from just the three complex readings:
\[
            |F(z)|^2,\qquad
            F(x)^M F(y)^M\,\overline{F(z)}^{\,2M-1}.                 \tag{1}
\]
Indeed the weights \((M,M,1-2M)\) give angular sum \(d\) and total weight one.

For \(n\ge3\) the complete manifold of these ordered triples is connected and real analytic: the base sphere with \(d\) removed is connected and the fibers form a sphere bundle with connected fiber \(S^{n-2}\). For \(n=2\) there are two sheets, obtained by choosing either sign of the quarter-turn of \(m(z)/|m(z)|\). Interchanging \(x,y\) interchanges the sheets and leaves (1) invariant. Thus equality of (1) for two columns on one open chart extends to every valid triple. The \(z\)-projection also gives \(|F|=|G|\) throughout the sphere.

## The forward second derivatives calibrate the phase

Since both columns are nonzero at \(d\), their quotient \(q=F/G\) has unit modulus and a real-analytic local argument near \(d\). Letting \(z\to d\) in the continued product identity sends \(x,y\to d\) and proves \(q(d)=1\). Choose the argument \(h\) with \(h(d)=0\). For triples sufficiently close to \(d\), continuity and (1) give the genuine real equality
\[
                     h(x)+h(y)=2A h(z).                              \tag{2}
\]
Every physical linear phase \(b\cdot(\omega-d)\), \(b\in\mathbb R^n\), satisfies (2) exactly. Subtract a phase with tangential \(b\) chosen to make \(dh(d)=0\), and continue to write \(h\) for the remainder.

Take any tangent unit vector \(v\) at \(d\), and put \(z(t)=\cos(t)d+\sin(t)v\). For any tangent unit vector \(w_0\) choose \(w(t)\perp m(z(t))\) of unit length, real analytic near zero, with \(w(0)=w_0\). Projection and normalization of \(w_0\) will do. In the triple formula use the signed square root \(2\sqrt{\tau A}\sin(t/2)\). Then \(x(0)=y(0)=d\), with tangents \(Av\pm\sqrt{\tau A}\,w_0\). Write \(H\) for the spherical Hessian of the remainder at \(d\). Its gradient vanishes, so differentiating (2) twice gives
\[
 2A^2 H(v,v)+2\tau A H(w_0,w_0)=2A H(v,v).
\]
Thus \(H\) is a scalar multiple of the tangent metric. A phase with \(b\) parallel to \(d\) has zero tangent derivative and Hessian \(-(b\cdot d)\) times that metric at \(d\). Subtract it as well. The remaining \(h\) has vanishing Taylor coefficients of degrees zero, one and two.

On each meridian \(z(t)\) choose the analytic \(w(t)\) in its plane with \(w(0)=v\). Then \(x(t)\) and \(y(t)\) lie on the same meridian, at angles with derivatives \(L_\pm=A\pm\sqrt{\tau A}\) at zero. If the restriction of \(h\) to the meridian had a first nonzero Taylor term of degree \(r\ge3\), (2) would give \(L_+^r+L_-^r=2A\). But \(L_\pm>0\), \(L_+>1\), and
\[
        L_++L_-=L_+^2+L_-^2=2A .
\]
The sum of the two powers is strictly convex as a function of real exponent, so it exceeds \(2A\) at every \(r>2\). Hence each meridian restriction vanishes near zero. Equivalently, all homogeneous Taylor coefficients at \(d\) vanish in every tangent direction, so real analyticity makes the remainder identically zero on a neighborhood. Restoring the removed linear phases gives \(F=e^{ib\cdot(\omega-d)}G\) there and everywhere by continuation of the undivided equation. This is exactly the physical translation \(a=-b/k\).

## A common choice and its error margin

For a pair of inequivalent columns, add the squared difference of the intensities in (1) to the squared modulus of the difference of products. The result is a real-analytic function with zero set of empty interior on the same connected in-aperture chart for every pair. The Baire category theorem selects one triple avoiding the countably many zero sets. The templates can also all have nonzero values at the three chosen sites. For each column and each of the three sites, its zero condition is a real-analytic equation on this chart; were it identically zero, continue to the connected full manifold (to the same chosen sheet in dimension two) and take \(z\to d\), contradicting \(F_\ell(d)\ne0\).

For this fixed triple the two invariants are continuous functions on \(\mathbb C^3\). All translated sample vectors of each template lie on a compact torus of fixed coordinate moduli. The closures of two orbits lie in different invariant fibers and hence are disjoint compact sets. Their distance is positive, as claimed.

For exact positions, the two vectors \(k(d-x),k(d-y)\) are linearly independent, since a line through \(d\) meets the unit sphere at most once more, and \(x,y\) are distinct and differ from \(d\). The latter follows from the triangle equation since, e.g., \(x=d\) would give \(|2Az-(1-2\tau)d|=1\) and force \(z=d\). Add \(n-2\) aperture sites so that their frequency vectors together with these two form a basis. Any remaining period is in its dual full lattice. Choose one more aperture direction avoiding the countably many sets \(k(d-\omega)\cdot a\in2\pi\mathbb Z\) for nonzero lattice elements. Require all selected responses nonzero for the countable library by the same empty-interior argument. After the template is identified, its \(n+1\) chosen phase readings determine the shift exactly. In total this uses \(3+(n-2)+1=n+2\) receivers. [Translation period argument](../scratchpad/algebraic-receiver-unwrapping-translations.md)

**What worked.** The nonlinear product is linear in the three unknown translation phases after taking a local argument. Its two forward derivatives permit precisely the unknown physical displacement. Higher angular coefficients are incompatible with the same relation. The resulting samples distinguish intrinsic templates even if their full receiver magnitudes coincide.

**Where the experiment stops.** No finite bank has a uniform position margin for unbounded translations of one template, by recurrence in its finite phase torus. The margins can also shrink between different members of an infinite library. The selected incidence and three receiver sites need not come with effective coordinates or a published numerical noise tolerance.

For the larger class of abstract analytic columns nonzero at forward, three is sharp. On any aperture avoiding \(d\), two distinct receiver vectors \(d-\omega\) are independent, so any two templates of equal receiver magnitudes can have their phases matched exactly at these sites by a relative translation. For example, \(1\) and \(\exp(i(d\cdot\omega-1)^2)\) have equal magnitudes and do not differ globally by a translation, as seen by their second angular harmonic on a meridian. Similarly, with only \(n+1\) sites position recovery requires that the frequency vectors span \(\mathbb R^n\) and have no nonzero integer relation. Otherwise the first \(n\) independent vectors give a period lattice, and the extra vector is rational in them if an integer relation exists, leaving nonzero periods. Without integer relations the phase image is dense in the whole coordinate torus by the character criterion for a dense subgroup of a torus. Equal-modulus columns then have zero sampled inter-template margin. These lower bounds concern analytic column functions; they do not require or provide two physical nonequivalent shapes with equal complete magnitudes.
