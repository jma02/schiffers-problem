# A three-dimensional sound-soft ball is identified among arbitrary obstacles at every frequency

Let \(D=B_a(c)\subset\mathbb R^3\). At any prescribed \(k>0\) and for any prescribed incident direction \(d\), the full complex far field of the single incident wave \(e^{ikx\cdot d}\) distinguishes \(D\) from **every bounded admissible \(C^2\) sound-soft obstacle with connected exterior**. The rival can be disconnected. Its shape, position and size are unrestricted. The center and radius of the ball need not be supplied with the measurement.

The proof below excludes an entire second complex zero curve of the ball field. Individual zeros of the continued field do occur. All statements concern the exact field at the given \(k,d\).

## Experiment 1. Continue the sphere field in inverse radius and angle

Translate \(c\) to zero, absorb the constant incident phase, and scale to \(k=1\). Write \(a>0\) for the dimensionless true radius, \(r=|x|\) and \(b=x\cdot d/r\). The total field of the ball, initially for real \(r>a\), is
\[
 U(r,b)= e^{irb}+\frac{e^{ir}}{r} A(1/r,b).
\]
The function \(A(t,b)\) is entire on \(\mathbb C^2\) and for a constant \(C=C(a)>0\) satisfies
\[
 \log^+ |A(t,b)|\ \le C(1+|t|)(1+|b|).
 \tag{1}
\]
Here \(b\) becomes an independent complex variable. For \(r>0\) and physical \(b\), the formula defines a single-valued real-analytic continuation throughout the punctured physical space.

Indeed the scattered series is
\[
 -\sum_{\ell\ge0}(2\ell+1)i^\ell
     \frac{j_\ell(a)}{h_\ell^{(1)}(a)}
      h_\ell^{(1)}(r)P_\ell(b).
\]
Write \(i^\ell h_\ell^{(1)}(r)=-i e^{ir}p_\ell(i/r)/r\), where
\[
 p_\ell(z)=\sum_{m=0}^{\ell}
  \frac{(\ell+m)!}{2^m m!(\ell-m)!}z^m .
\]
The coefficient of \(z^\ell\) is \((2\ell-1)!!\). For \(j\ge0\) the coefficient of \(z^{\ell-j}\) divided by the leading coefficient is \(\frac{1}{j!}\prod_{h=0}^{j-1}\frac{2(\ell-h)}{2\ell-h}\le1/j!\). Hence \(|p_\ell(it)|\le e(2\ell-1)!!\max(1,|t|)^\ell\). At fixed \(a>0\), the regular and irregular Bessel large-order formulas give
\[
 \left|j_\ell(a)/h_\ell^{(1)}(a)\right|
 \le C_a\frac{a^{2\ell+1}}{(2\ell+1)!!(2\ell-1)!!}.
\]
Finitely many initial orders can be absorbed in \(C_a\) since \(h_\ell^{(1)}(a)\ne0\). The Legendre integral, or its recurrence, gives \(|P_\ell(b)|\le[2(1+|b|)]^\ell\). The resulting series for \(A\) has an exponential majorant by \((2\ell-1)!!\ge \ell!\), proving normal convergence on compact subsets and (1). [Spherical Hankel formulas](https://dlmf.nist.gov/10.49) · [Fixed-argument large-order asymptotics](https://dlmf.nist.gov/10.19)

**What worked.** The purely outgoing radial factor \(e^{ir}/r\) leaves an entire remainder whose growth is at most exponential separately in inverse radius and angle. **Where the calculation depends on the obstacle.** A general smooth obstacle need not have this single-valued continuation or its factorially decaying angular coefficients.

## Experiment 2. Count the radii on a complex curve of common zeros

For any entire function write \(A^\#(t,b)=\overline{A(\bar t,\bar b)}\). If a common analytic curve of \(U=U^\#=0\) exists in the coordinates \(t=1/r\ne0,b\), it lies in the zero set of the entire function
\[
 H(t,b)=1-t^2 A(t,b)A^\#(t,b),\qquad H(0,b)=1 .
\]
Choose a closed irreducible complex curve \(Z\) which is a component of this zero set and on which both original equations vanish. Existence of such a component from a real zero arc is justified in Experiment 4. It never meets \(t=0\); there are no components with \(b\) constant since \(H(0,b)=1\). Count points of a fiber \(Z_b\) with their positive local intersection multiplicities with the plane of fixed \(b\), using the reduced curve. Jensen's formula in the \(t\)-variable on a disk of radius \(2T\), together with (1), gives
\[
 \#\{t\in Z_b: |t|\le T\}\ \le C(1+T)(1+|b|).
 \tag{2}
\]
The same bound holds for the full divisor of \(H(\cdot,b)\); its multiplicities dominate the intersection multiplicities on the selected curve.

For integers \(p\ge2\) define
\[
 S_p(b)=\sum_{t\in Z_b}t^{-p}.
\]
These are entire functions. Here the projection of \(Z\) to \(b\) need not be proper, so this point requires proof. On compact \(b\)-disks there is a uniformly root-free disk about \(t=0\). Dyadic summation of (2) bounds the tail beyond \(T\ge1\) by \(O_p((1+|b|)T^{1-p})\). Multiply each summand by a smooth cutoff \(\chi(t/T)\) equal to one on the unit disk and zero outside radius two. The resulting trace is continuous, since on bounded \(t\)-sets near any fixed fiber, zeros inside finitely many small separate circles move continuously as unordered finite multisets counted with multiplicities. A slightly larger root-free boundary circle in that fixed fiber can be used locally. The weighted traces converge locally uniformly.

To prove holomorphy put \(w=t/T\), \(H_T(w,b)=H(Tw,b)\), and let \(Z_T\) denote the corresponding rescaled analytic cycle. The area of \(Z_T\) in each fixed bidisk is \(O(T)\) for \(T\ge1\). In fact \(\log^+|H_T|=O(T)\) on every fixed larger bidisk. For each \(b\) the circular means in \(w\) of \(\log|H_T|\) are nonnegative because \(H_T(0,b)=1\). Thus the \(L^1\) norm of \(\log|H_T|\) on a larger bidisk centered in \(w\) is \(O(T)\), including its negative part. The Poincaré–Lelong formula, tested against a smooth compactly supported cutoff times the Euclidean Kähler form that measures complex curve area, gives the claimed bound for the divisor of \(H_T\) and hence for its subcycle \(Z_T\). The argument uses only local integration by parts and the positivity of the integration current.

Against a test form \(\phi(b)\,db\), the distributional \(\bar\partial\) of the truncated trace is, up to sign and the area-form convention,
\[
 \int_{Z_T} T^{-p} w^{-p}\bar\partial\chi(w)\wedge\phi(b)\,db .
\]
This follows by pushing the closed integration current of the curve onto the \(b\)-plane. Off ramification points the projection counts its local sheets, and the integral formula counts the same multiplicities across isolated critical values in each compact truncation. The cutoff error lives in \(1\le|w|\le2\), so its absolute value is \(O(T^{1-p})\) by the area bound. Therefore \(\bar\partial S_p=0\) and the continuous trace is holomorphic throughout the plane. The argument avoids assuming one circle in \(t\) excludes moving roots for every nearby \(b\) and all truncation radii.

**What worked.** Multiplication by the conjugate analytic field produces a global holomorphic divisor with value one at \(t=0\). This supplies both a fiber count and a uniform estimate on the area of rescaled portions of the curve, even if infinitely many radii tend to zero in a fiber. **What a finite-root argument misses.** Analytic curves can have infinitely many sheets over an angle. One cannot assume an algebraic meridian or proper projection.

## Experiment 3. The traveling wave forces every common zero curve to have constant radius

For \(t\in Z_b\) put \(r=1/t\) and \(f=r(b-1)\). The two original zero equations give
\[
 e^{if}=-A(1/r,b)/r,\qquad e^{-if}=-A^\#(1/r,b)/r .
\]
When \(|r|\ge1\), (1) therefore gives \(|\Im f|\le C(1+|b|)\). When \(|r|<1\) we can instead use \(|\Im f|\le |r|(1+|b|)\). By (2) the number with \(|r|\ge1\) is \(O(1+|b|)\), and \(\sum_{|r|<1}|r|^{2m}\le C_m(1+|b|)\) by dyadic summation. Thus for every \(m\ge1\)
\[
 \sum_{Z_b}|\Im f|^{2m}\le C_m(1+|b|)^{2m+1}.
\]
The real part of \(z^{2m}\) is at least \(-C_m|\Im z|^{2m}\) for every complex \(z\): wherever its real part is negative the direction of \(z\) is separated from the real axis by at least \(\pi/(4m)\). Consequently the entire function
\[
 P_{2m}(b)=(b-1)^{2m}S_{2m}(b)=\sum_{Z_b} f^{2m}
\]
has real part bounded below by \(-C_m(1+|b|)^{2m+1}\). Borel–Carathéodory on disks of increasing radii applied to \(-P_{2m}\), followed by Cauchy estimates, makes \(P_{2m}\) a polynomial of degree at most \(2m+1\). Its displayed factor at \(b=1\) now makes **every \(S_{2m}\) affine**.

At each fixed \(b\) the function
\[
 L_b(z)=\sum_{Z_b}\frac{r^2}{1-zr^2}
\]
is meromorphic in \(z\). Its poles are exactly the values \(t^2\) in that fiber, because each summand has residue \(-1\) times its positive multiplicity at its pole. Coincident poles therefore add. Normal convergence away from the discrete pole set follows from the summability of \(|r|^2\). Its Taylor coefficients at zero are \(S_{2m}\), \(m\ge1\). Their affine dependence gives, as meromorphic functions of \(z\),
\[
 L_b(z)=(1-b)L_0(z)+b L_1(z).
\]
Every possible \(t^2\) on \(Z\) belongs to the fixed countable set of poles from the two fibers \(b=0,1\). A connected complex curve has connected image under \(t^2\), hence its image in this countable set is one point. Thus \(t\), and hence \(r\), is constant on \(Z\).

**What worked.** The incident phase gives a uniform bound on the imaginary part of \(r(b-1)\) on an entire analytic component. The zero at \(b=1\) fixes the degree of all even power sums. Positivity of intersection multiplicities then prevents cancellation of poles. **What fails with a single complex equation.** For example \(e^{ir(b-1)}=1/r\) has local nonconstant zero curves obtained from a logarithm of \(r\); the conjugate equation supplies independent information along a physical wall.

## Experiment 4. Return from the complex curve to an arbitrary physical competitor

If \(K\) has the same far field as the ball, Rellich's lemma and continuation identify its physical field with the real restriction of \(U\) throughout \(E_K\setminus\{0\}\), a connected open set. Thus \(U=0\) at every off-axis wall point by exterior continuity, including points inside the true sphere. The map \(x\mapsto(t,b)\) has rank two off the incident axis, with a one-dimensional kernel. On a two-dimensional \(C^2\) wall patch its rank is at least one and cannot be two, since an open meridian image of complex zeros would make \(U\) identically zero. By the constant-rank theorem its local image is a real curve.

This real curve belongs to \(\{H=0\}\). The singularities of a reduced complex analytic curve and the intersections of distinct local branches are isolated locally. A nontrivial real arc thus contains a subarc on a regular complex branch. On that branch both \(U\) and \(U^\#\) vanish by the identity theorem. They extend identically along the irreducible component of the divisor of \(H\) through that branch, since the component misses \(t=0\), and the regular locus of an irreducible curve is connected. Experiment 3 implies that the subarc has constant positive real radius \(r=b_0\) (here \(b_0\) denotes a radius). The angular variable varies there. Hence the whole sphere \(r=b_0\) has zero Dirichlet data by analyticity in the angle.

Equality of the angular coefficients gives \(j_\ell(b_0)h_\ell^{(1)}(a)=j_\ell(a)h_\ell^{(1)}(b_0)\) for all \(\ell\). For large \(\ell\) all the regular factors are nonzero. The ratio \([j_\ell(b_0)/y_\ell(b_0)]/[j_\ell(a)/y_\ell(a)]\) is asymptotic to \((b_0/a)^{2\ell+1}\) by the fixed-argument large-order formulas, whereas the identity makes it one. Thus \(b_0=a\).

Had there been any off-axis wall point at radius different from \(a\), its patch could have been chosen disjoint from that radius, contradicting the preceding subarc. All off-axis wall points therefore lie on the true sphere. The remaining wall points are limits of off-axis wall points since a two-dimensional embedded boundary has no patch on an axis. Consequently \(\partial K\subseteq\partial B_a\). A nonempty compact embedded hypersurface of the same dimension contained in the sphere is both relatively open and closed there and hence equals it. Boundedness and the ordinary one-sided boundary charts now give \(K=B_a\).

**What worked.** The rival's real wall produces a common complex curve without any analytic or algebraic regularity assumed of the rival. Both elementary spatial zeros and singularities at the center are allowed. **Remaining scope.** The proof treats a true three-dimensional Dirichlet ball at every frequency. Its global complex growth estimate has not been proved for an arbitrary prescribed true obstacle.
