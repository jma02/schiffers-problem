# An explicit volume gap above two equal ground-state balls

Write \(v_n(k)=\omega_n(j_{n/2-1,1}/k)^n\) for the volume of the ball with first Dirichlet eigenvalue \(k^2\). Every bounded open \(\Omega\subset\mathbb R^n\) with \(\lambda_3(\Omega)\le k^2\) satisfies
\[
 \begin{array}{ll}
 |\Omega|\ \ge (2+2\cdot10^{-8})v_2(k),& n=2,\\[2mm]
 |\Omega|\ \ge (2+1.8\cdot10^{-14})v_3(k),& n=3 .
 \end{array}                                                     \tag{1}
\]
These constants also apply to each connected bounded soft discrepancy from one plane wave. Its two independent real projections are Dirichlet eigenfunctions at \(k^2\); the simple ground state on the connected chamber supplies a third independent vector with Rayleigh quotient at most \(k^2\). The proof of (1) allows three distinct eigenvalues and irregular open sets. [Discrepancy construction](finitely-many.md)

## 1. Three low eigenvalues give three sign sets with incompatible ball overlaps

First consider a connected \(\Omega\). Measure volume in units \(v_n(k)\) and distances in units of the corresponding ball radius. Suppose \(|\Omega|\le 2+d\) in these volume units, where \(d=10^{-4}\). Let \(P,N\) be the positive and negative sets of a real second eigenfunction. Testing by its sign truncations shows each has first eigenvalue at most \(k^2\), so each has volume between \(1\) and \(1+d\) by Faber–Krahn.

There is another partition \(S,\Omega\setminus S\) up to null sets, again with both first eigenvalues at most \(k^2\), such that \(|S\cap P|=|P|/2\). To prove this put \(Q(u)=\int_\Omega(|\nabla u|^2-k^2u^2)\) and take the real unit sphere in the span of the first three Dirichlet eigenfunctions. This is \(S^2\) and \(Q\le0\) on it. The map to \(\mathbb R^2\) given by
\[
    u\longmapsto
    \left(Q(u_+)-Q(u_-),\ |P\cap\{u>0\}|-|P\cap\{u<0\}|\right)
\]
is continuous and odd. Truncation is continuous in \(H^1\) for the first component. For the second, any nonzero linear combination is real analytic inside connected \(\Omega\), so its zero set has zero volume and dominated convergence applies. Borsuk–Ulam gives a zero. Its two sign parts are nontrivial because they split \(P\); each has \(Q\le0\) since their two values of \(Q\) are equal and sum to \(Q(u)\). They belong to the zero-trace spaces of their sign regions. For an irregular \(\Omega\), approximate \(u\in H^1_0(\Omega)\) by compactly supported tests and use its quasicontinuous zero extension, or use truncation away from zero with the characterization of \(H^1_0\) by quasi-everywhere vanishing outside the open set. Analyticity in \(\Omega\) identifies the sign regions there as open sets.

It follows that \(1\le |S|\le1+d\) and
\[
 |S\cap P|\ge1/2,\qquad |S\cap N|\ge(1-d)/2 .
\]
For the physical repeated-eigenvalue case the same partition follows directly by rotating a real phase in the two-dimensional eigenspace from \(u\) to \(-u\) and using the intermediate value theorem on its positive overlap with \(P\).

For a set \(E\) write \(a(E)=\inf_{|B|=|E|}|E\triangle B|/|E|\). At least one of \(P,N,S\) has
\[
               a(E)\ge a_n,\qquad a_2=0.04,\quad a_3=0.055.       \tag{2}
\]
If all have smaller asymmetry, approximate each by an equal-volume ball and shrink that ball concentrically to the reference unit-volume ball \(B_E\). Then
\[
  |B_E\setminus E|\le a_n(1+d)/2,\qquad
  |E\setminus B_E|\le a_n(1+d)/2+d .
\]
Thus \(|B_P\cap B_N|\le a_n(1+d)\), while each of the overlaps of \(B_S\) with \(B_P,B_N\) is at least \((1-d)/2-a_n(1+d)-2d\). The fraction of overlap of two unit-radius balls whose centers are distance \(s\le2\) apart is
\[
 I_2(s)=\frac{2}{\pi}\left[\arccos(s/2)-(s/2)\sqrt{1-s^2/4}\right],
 \qquad I_3(s)=1-\tfrac34s+\tfrac1{16}s^3 .
\]
Both are decreasing. In the plane \(I_2(1.78)>0.043>0.040004\); in three dimensions \(I_3(1.6)=0.056>0.0550055\). The centers of \(B_P,B_N\) must therefore be more than \(1.78\) or \(1.6\) apart, respectively. One is at least half that distance from the center of \(B_S\). But \(I_2(0.89)<0.453<0.459746\) and \(I_3(0.8)=0.432<0.4447445\), contradicting the two overlap lower bounds. This proves (2).

If \(\Omega\) is disconnected, either one component has \(\lambda_3\le k^2\), or three ground-state levels are supplied by at least two components. In the latter case the component accounting is \(1+1+1\) or \(2+1\). Faber–Krahn for the single levels and the two sign sets of a second eigenfunction give total volume at least \(3v_n(k)\). Thus it suffices to estimate the connected case.

## 2. Numerical constants in quantitative Faber–Krahn

For a bounded open set \(E\) in dimension \(n=2,3\), with equal-volume ball \(B\), we use
\[
      \frac{\lambda_1(E)}{\lambda_1(B)}-1
        \ge \beta_n a(E)^3,\qquad
      \beta_n=\frac1{8(n+2)C_n^2},\quad
      C_2=10,\quad C_3=\frac{181\cdot3^3}{(2-2^{2/3})^{3/2}}.   \tag{3}
\]
Here \(C_n\) bounds the asymmetry by \(C_n\sqrt{P(E)/P(B)-1}\). The three-dimensional value is the Euclidean specialization \(M_K/m_K=1\) in step one of Figalli, Maggi and Pratelli's proof of Theorem 1.1. [Quantitative isoperimetric inequality, §3.5](https://people.math.ethz.ch/~afigalli/papers-pdf/A-mass-transportation-approach-to-quantitative-isoperimetric-inequalities.pdf)

For the planar constant, it suffices by smooth approximation of perimeter and area to take a bounded smooth set of area \(\pi\), with perimeter \(2\pi(1+z)\). If \(z\ge0.04\), use \(a(E)\le2\). Otherwise let \(a\pi\) be the area of its largest connected component \(E_0\). Summing the componentwise perimeter inequalities gives \(1+z\ge\sum_i\sqrt{a_i}\ge1/\sqrt a\), hence \(a\ge1-2z\). Its convex hull \(H\) has perimeter at most that of \(E_0\), since the perimeter of the convex hull of the outer boundary curve cannot exceed the length of that curve (also by the projection formula). Thus \(|H|/\pi\le(1+z)^2\) and \(|H\setminus E_0|/\pi\le4z+z^2\). For the inradius \(r\) of \(H\), the planar Bonnesen inequality \(P(H)r\ge|H|+\pi r^2\) gives
\[
       r\ge1+z-\sqrt{(1+z)^2-(1-2z)}\ge1-2.01\sqrt z .
\]
The first bound uses that \(p-\sqrt{p^2-a}\) decreases with \(p\) and increases with \(a\). Compare \(E\) with the unit disk centered at an incenter of \(H\). Its missing area fraction is at most \(1-\min(1,r)^2+4z+z^2\), so \(a(E)\le8.04\sqrt z+8.08z\le10\sqrt z\). The same inradius inequality follows without invoking Bonnesen: for convex \(H\), the inner parallel \(H_{-t}\) satisfies \(H_{-t}+B_t\subset H\), hence \(P(H_{-t})+2\pi t\le P(H)\) by perimeter monotonicity and Steiner for convex bodies. Integrate for \(0<t<r\) by coarea to obtain \(|H|\le rP(H)-\pi r^2\).

For completeness, the conversion of the perimeter constants into (3) uses the torsion function \(w\), normalized by \(-\Delta w=1\), and \(T(E)=\int_E w\). Put \(V=|E|\), \(a=a(E)\), and let \(s=|\{w>t\}|\). For almost every level, coarea, the integrated equation, and Cauchy–Schwarz give \(-ds/dt\ge P(\{w>t\})^2/s\). If \(V(1-a/4)<s<V\), the relative asymmetry of this superlevel is at least \(a/2\). Indeed, enlarging its comparison ball concentrically to volume \(V\) gives \(Va\le s\,a(\{w>t\})+2(V-s)\). If \(P_*(s)\) is the perimeter of the volume-\(s\) ball, the inverse level function therefore satisfies
\[
 -\frac{dt}{ds}\le\frac{s}{P_*(s)^2}
 \begin{cases}
   (1+a^2/(4C_n^2))^{-2},&s>V(1-a/4),\\
   1,&s\le V(1-a/4).
 \end{cases}
\]
For smooth bounded \(E\), the torsion function is positive, analytic in its interior, has no positive-volume level sets or critical set, and coarea makes the distribution absolutely continuous locally at positive levels. The differential inequality makes its inverse locally Lipschitz for \(s>0\). General bounded open \(E\) follow by smooth inner exhaustion, continuity of asymmetry under convergence in measure, and variational convergence of first eigenvalues. Integrating against \(s\,ds\) yields the torsion estimate since \(T(E)=\int_0^V s(-dt/ds)\,ds\). For the ball equality holds with integrand \(s^2/P_*(s)^2\), proportional to the increasing function \(s^{2/n}\). Its last \(a/4\) volume fraction carries at least fraction \(a/4\) of the integral. Using \(1-(1+x)^{-2}\ge x\) for \(0\le x\le1/2\), we obtain \(1-T(E)/T(B)\ge a^3/(16C_n^2)\). The Kohler–Jobin inequality \(\lambda_1(E)T(E)^{2/(n+2)}\ge\lambda_1(B)T(B)^{2/(n+2)}\) and Bernoulli's inequality prove (3). [Torsional rigidity and principal frequencies](https://www.numdam.org/articles/10.1051/cocv/2013065/)

Applying (3) to the set in (2) yields \(|E|/v_n(k)\ge (1+\beta_n a_n^3)^{n/2}\). Its opposite sign set costs at least one more unit. Thus the actual excess above 2 is at least
\[
  \min\{10^{-4},(1+\beta_n a_n^3)^{n/2}-1\}.
\]
In dimension two this is \(2\cdot10^{-8}\). In dimension three it exceeds \(1.83\cdot10^{-14}\); the rounded-down value in (1) suffices. The \(10^{-4}\) alternative covers volumes outside the near-minimal regime used in section 1. The [numerical check](third-eigenvalue-gap-check.js) verifies the lens margins and recomputes both volume increments and the excited-ball radii.

Every \(n\ge2\) admits an explicit positive margin from the same proof. Set \(C_n=181n^3/(2-2^{1-1/n})^{3/2}\), \(a_n=\min\{0.01,I_n(1.78)/4\}\), and keep \(d=10^{-4}\). Here \(I_n(s)=\int_{s/2}^1(1-x^2)^{(n-1)/2}dx\,/\,\int_0^1(1-x^2)^{(n-1)/2}dx\). For fixed \(0<s<2\) this decreases with \(n\), since raising dimension reweights the integrand by a decreasing function of \(x\). Thus \(I_n(0.89)\le I_2(0.89)<0.453\) while the required middle overlap is greater than \(0.489\), and the outer overlap is smaller than \(I_n(1.78)\) by choice of \(a_n\). Equations (2) and (3) apply with these constants.

## 3. Capacity implications and a test of spectral optimality

Write \(r_n=(|\Omega|/\omega_n)^{1/n}\). Rearrangement gives the ordinary isocapacitary estimate using the ball of radius \(r_n\). In dimension three the Newtonian capacity with energy normalization \(\inf\int|\nabla u|^2\) is at least \(4\pi r_3\). In dimension two logarithmic capacity is at least \(r_2\), or for a compactly contained chamber in \(B_R\) the relative Dirichlet condenser capacity is at least \(2\pi/\log(R/r_2)\). The volume lower bounds in (1) can be inserted in each formula. The relative estimate follows by Schwarz symmetrization of condenser trials and the radial harmonic solution; exhausting by compact subsets handles open chambers. The whole-plane logarithmic estimate follows by sending \(R\) to infinity in the standard condenser-capacity formula for logarithmic capacity.

To test the scope of the argument, take a disk or ball of radius \(j_{n/2,1}/k\). Its first excited Dirichlet eigenvalue is \(k^2\), with \(n\) independent coordinate angular modes. Its volume in units \(v_n(k)\) is
\[
     (j_{n/2,1}/j_{n/2-1,1})^n=
      \begin{cases}
       2.538733967\ldots,& n=2,\\
       2.926027255\ldots,& n=3 .
      \end{cases}
\]
No lower factor beyond these values can follow from the third eigenvalue and multiplicity alone. In particular a factor of 3 fails even with an exact multiple eigenvalue. Capacity need not be twice that of one ground-state ball either: the three-dimensional example has only \(j_{3/2,1}/\pi=1.4303\ldots\) times the Newtonian capacity of a ground-state ball. The examples are spectral tests; they are not claimed to be physical discrepancy chambers.

**What worked.** The third eigenfunction supplies a balanced partition that cannot coexist with two nearly spherical initial sign sets. Quantitative Faber–Krahn converts this obstruction into a positive, explicit volume increment for arbitrary soft pairs. **Where it stops.** The numerical increments are much smaller than the interval left by the first-excited ball. The argument does not determine the optimal third-eigenvalue constant or exploit source-specific Cauchy compatibility.
