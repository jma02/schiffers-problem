# Distinct analytic walls with the same physical continuation core at every wave

Fix any filled real-analytic Jordan region \(C\subset\mathbb C\). There is a strictly nested one-parameter family of real-analytic sound-soft Jordan obstacles \(K_s\), \(0<s<\infty\), with the following property. For every member, every positive wave number and every real incident plane wave, the set reachable from infinity by local physical Helmholtz continuation of the total field is exactly \(\mathbb C\setminus C\). The walls approach \(\partial C\) as \(s\downarrow0\) and escape every bounded set as \(s\to\infty\).

In particular one can take \(C\) to be the measured core of an unchanged reference in the disk-chart reconstruction theorem. The full collection of its reachable sets over all waves then agrees with that of every \(K_s\). At each fixed wave, sufficiently remote members have a different far field from the reference. [Disk-chart reconstruction and pointwise physical obstruction](physical-natural-boundary-determines-the-analytic-wall.md)

## Prescribing the core by an annulus

Choose a bounded Jordan domain \(O\) with \(C\Subset O\) whose boundary contains no regular real-analytic open arc. Let \(u_O\) be harmonic in \(O\setminus C\), with boundary values zero on \(\partial C\) and one on \(\partial O\). Annular uniformization gives a conformal bijection
\[
 \psi:\{R^{-1}<|t|<R\}\longrightarrow O\setminus C,\qquad R>1,
\]
taking the inner end to \(\partial C\). Jordan boundary correspondence gives a homeomorphism of the closures. In this parameter \(u_O(\psi(t))=\log(R|t|)/(2\log R)\). The level \(u_O=1/2\) is therefore the regular analytic Jordan curve \(\psi(|t|=1)\). Denote the solid it bounds by \(K(O)\). [Annular uniformization and Jordan boundary correspondence, Theorems 1.3.1 and 1.3.2](https://www.mas.ucy.ac.cy/nickp/lectncm.pdf)

The analytic inner boundary allows both \(\psi\) and its inverse to extend through the inner circle by local Schwarz reflection. Compactness gives a univalent collar. The outer circle is a full natural boundary of \(\psi\). Any holomorphic extension through an outer arc would be regular on a smaller arc, since zeros of the derivative are isolated. Its image would give a regular analytic open arc of \(\partial O\). [Schwarz reflection at analytic boundary arcs](https://abel.math.harvard.edu/~ctm/home/text/class/harvard/213a/06/html/home/course/course.pdf)

These annular properties suffice for the physical natural-boundary proof. On each inward spoke \(t=\rho e^{i\theta}\), \(R^{-1}<\rho<1\), the reflected point \(\psi(e^{i\theta}/\rho)\) lies outside \(K(O)\). The wall identity and the two characteristic Volterra equations continue the total field on the inner half-annulus. Angular overlaps agree with the native germ near \(\partial K(O)\), giving the single-valued continuation on \(\mathbb C\setminus C\). If continuation through \(p=\psi(R^{-1}e^{i\theta})\) were possible, the narrow collar through the inner circle permits a source contour dented into the extension ball at \(p\). The Green representation then complexifies at the terminal pair of that spoke. Both physical tracks, including the outer endpoint on \(\partial O\), avoid the contour. The plane wave is entire. The resulting nonzero holomorphic germ \(V\) satisfies
\[
                V(\psi(t),\psi^\#(1/t))=0,
         \qquad \psi^\#(v)=\overline{\psi(\bar v)}
\]
on the one-sided terminal neighborhood. Composition with the regular first coordinate, removal of any vertical factor, and Weierstrass preparation continue the opposite coordinate through a nearby ordinary edge arc. This contradicts the full outer natural boundary. The first-hit argument from infinity now identifies the entire unreachable set as \(C\). Every part of this proof uses the annular chart only as far inward as its narrow collar through \(R^{-1}\). [Annular spoke equations](../Schiffer_Ansh/scratchpad/analytic-soft-all-waves-inner-probes.md) · [Dented-contour and Weierstrass proof](physical-natural-boundary-determines-the-analytic-wall.md)

## Strictly ordered walls of arbitrarily different sizes

Take the exterior conformal coordinate \(f:\widehat{\mathbb C}\setminus C\to\{|\zeta|>1\}\cup\{\infty\}\), normalized at infinity. Let \(h\) be a positive continuous \(2\pi\)-periodic function with \(1\le h\le2\) having distinct one-sided derivatives at a dense set of angles. For example, for distinct dense angles \(\theta_j\) modulo \(2\pi\), put
\[
          h(\theta)=1+\sum_{j=1}^{\infty}2^{-j}
                             |\sin((\theta-\theta_j)/2)|.
\]
At \(\theta_j\) the \(j\)-th summand has a positive derivative jump. All the other summands have matching one-sided derivatives there, and the summable Lipschitz bounds justify taking each one-sided derivative term by term. For \(s>0\) choose \(O_s\) with outer boundary
\[
          f^{-1}\big((1+s h(\theta))e^{i\theta}\big).
\]
It is a Jordan curve enclosing \(C\). Its corner points are dense, since the two tangents of the radial graph are distinct at each jump and \(f^{-1}\) is conformal there. Thus \(O_s\) satisfies the outer-boundary hypothesis.

For \(s_2>s_1\), the closure of \(O_{s_1}\) lies in \(O_{s_2}\). The potential \(u_{O_{s_2}}\) is strictly below one along \(\partial O_{s_1}\). The maximum principle gives \(u_{O_{s_2}}<u_{O_{s_1}}\) throughout \(O_{s_1}\setminus C\). In particular the entire first midpoint curve is inside the second one. Set \(K_s=K(O_s)\).

On the annulus \(O_s\setminus C\), the two harmonic functions
\[
       \frac{\log|f|}{\log(1+2s)}
       \ \le\ u_{O_s}\ \le\
       \frac{\log|f|}{\log(1+s)}
\]
give the stated comparison by their inner and outer boundary values. Consequently
\[
        \sqrt{1+s}\ \le\ |f(z)|\ \le\ \sqrt{1+2s},
                   \qquad z\in\partial K_s .
\]
The bounds give escape as \(s\to\infty\), and convergence to \(\partial C\) in Hausdorff distance as \(s\downarrow0\). For the latter, every exterior-coordinate radial ray crosses the enclosing wall, and \(f^{-1}\) is uniformly continuous on a compact collar of the unit circle.

For any fixed reference with this core and any fixed incident plane wave, its scattered field tends uniformly to zero at physical infinity. The total field is therefore nonzero outside a sufficiently large disk. Once \(K_s\) encloses that disk and the reference, equality of far fields would make the reference total equal to the \(K_s\) total in the exterior of \(K_s\) by Rellich uniqueness. The latter vanishes on \(\partial K_s\), contradicting nonvanishing there. Thus these remote walls exhibit directly the information lost by retaining only the physical continuation domain. Identification of the unchanged reference against general matching rivals still requires a constraint on the continued field values.

## A geometric test when the Schwarz function reaches through the open shell

Suppose an analytic Jordan wall \(\partial K\) surrounds \(C\) and matches a field with this full natural core. Its Schwarz function is the holomorphic germ \(S(z)=\bar z\) along the wall. Assume this germ extends single-valuedly and meromorphically over the open shell \(A=K^\circ\setminus C\). Then \(f(\partial K)\) is strictly star-shaped about zero, with positive radial component of its outer unit normal everywhere. This test allows arbitrary singular behavior at \(\partial C\).

In fact \(T(z)=\overline{S(z)}\) takes \(A\) into the finite exterior of \(C\). To verify this, start at the inner wall collar, which \(T\) reflects outside \(K\). On any path in \(A\) avoiding poles and critical points the first regular hit of \(T(z)\) on \(\partial C\) would continue the field through that hit by the two characteristic trace equations. The known track \(z\) stays in the open shell, and the arriving track \(T(z)\) is locally invertible. These exceptional point sets are locally finite, so paths in the shell can avoid them. An exceptional point mapped into \(C\) would, by openness, have nearby ordinary points mapped into \(C^\circ\), which the same path argument excludes. At a pole internal to the shell take an inverse tail for \(S(z)\) along the ray of exponential incident growth. The other coordinate \(z\) tends to a finite point of the open shell. The incident factor grows as \(\exp(c|S|)\) and the continued layer grows at most as \(\exp(B\sqrt{|S|})\), contradicting the wall identity. Both arguments use only compact subregions of the open shell around the paths and their finite \(z\) endpoints. [Trace transfer and pole estimates](rational-inner-maps-against-a-physical-natural-boundary.md)

Put \(g=\log|f|\). The function \(H=g\circ T-g\) is harmonic on \(A\) and zero along \(\partial K\). At the inner edge it satisfies \(H\ge-g\) and \(g\to0\) uniformly. The minimum principle on inner exhaustions gives \(H\ge0\). If \(H\equiv0\), the antiholomorphic quotient \(f(T(z))/\overline{f(z)}\) has constant modulus one, so it equals a constant \(c\). On \(\partial K\) this would put \(f(\partial K)\) on the line \(\zeta=c\bar\zeta\), which cannot contain a Jordan curve. Thus \(H>0\) in \(A\). Since \(T\) fixes the wall and reverses its unit normal \(\nu\), the Hopf lemma gives
\[
                  -2\partial_\nu g=\partial_\nu H<0
                        \qquad\hbox{on }\partial K .
\]
Conformality turns this into strict positivity of the outer radial normal component on \(f(\partial K)\). Its polar angle consequently increases strictly during positive traversal. Its winding number about zero is one, since it encloses the unit disk. Every ray therefore meets it once and transversely.

Every \(K(O)\) above satisfies the Schwarz hypothesis by the explicit annular reflection \(T(\psi(t))=\psi(1/\bar t)\). Thus even the strict star-shapedness condition, together with exact knowledge of the core at every wave, permits the whole nested family.
