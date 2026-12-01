# A detached Dirichlet wall determines straight segments its source must meet

Fix a bounded connected open region \(Q\subset\mathbb R^n\), \(n\ge2\), a wavenumber \(k>0\), and **any** point \(x\in Q\). Suppose \(Q\) lies in the exterior of a bounded sound-soft obstacle \(D\) with connected exterior, and the physical total field of a single unit traveling plane satisfies \(U_D|_Q\in H^1_0(Q)\). This includes a proposed smooth detached zero wall by taking its filled interior. Let \(E\) be the real Dirichlet eigenspace of \(Q\) at \(k^2\), and \(E_\infty\subset E\) the restrictions of entire real Helmholtz solutions. Write \(m=\dim E\), \(\delta=\dim(E/E_\infty)\).

**From \(Q,k,x\) alone one can select at most \(\delta\) finite straight segments beginning at \(x\) whose union every such physical obstacle must meet.** For an a priori band \(0<k\le k_{\max}\), a single finite collection of segments works for every frequency and incidence in the band. If \(m=2\), each segment along which even one interior eigenfunction germ cannot be continued is separately compulsory. In particular this last assertion can force several specified segments to meet the same obstacle. No separation estimate on the host, bound on its diameter or freedom to change the measured illumination is needed. The segment selection is existential and uses singularities of full solution germs. The pointwise restriction of an eigenfunction to a real line can miss all the relevant singularities.

## Continuation on straight segments

Identify an element of \(E\) with its analytic Helmholtz germ at \(x\), by interior regularity and unique continuation on the connected region. For a closed straight segment \(\gamma=[x,y]\) let \(E_\gamma\) be the subspace of those germs admitting continuation by open real Helmholtz neighborhoods along \(\gamma\), including its endpoint. No values outside \(Q\) are prescribed. Then
\[
                         \bigcap_{y\in\mathbb R^n} E_{[x,y]}=E_\infty .
\]
Indeed, if every radial segment works, assign to each endpoint the germ reached on its straight segment. A finite chain of open solution balls covers that segment, with matching solution germs in neighborhoods of successive subdivision points. Perturbing the endpoint slightly keeps the subdivided straight path in the very same chain. Thus the assigned germ locally agrees with the analytic solution on the last ball. These assignments glue to an entire solution and agree with the original throughout \(Q\). This uses neither single-valued continuation on arbitrary paths as a hypothesis nor an assumption about exceptional directions.

Start with \(E\). Whenever the current intersection contains a mode outside \(E_\infty\), choose a segment on which that germ fails and intersect with its \(E_\gamma\). The dimension strictly decreases every time and at most \(\delta\) segments suffice. If \(D\) misses their union, its native quadratures belong to every selected \(E_\gamma\). They then both extend entirely. By continuation on the connected native exterior the extended complex field equals \(U_D\) there. Subtract the incident plane. The resulting entire outgoing solution vanishes, whereas the incident plane never vanishes on the native wall. This proves the source-intersection assertion. Bounded \(Q\) has only finitely many Dirichlet eigenvalues in \((0,k_{\max}^2]\); combine the collections for those that could carry two independent quadratures. [Earlier disjoint-source count and existential bounding ball](45-disjoint-sources.md)

For a stronger test on *any* specified collection \(\Gamma\) of such segments, put \(E_\Gamma=\bigcap_{\gamma\in\Gamma}E_\gamma\). Let \(r\) be the dimension of the physical quadrature span \(L=\operatorname{span}_{\mathbb R}\{\Re U_D,\Im U_D\}|_Q\) modulo \(E_\infty\). The incident asymptotics give \(\dim L=2\); the entire outgoing argument gives \(r\ge1\). This number is also the observed complex rank of \(F,JF\), where \(JF(\theta)=\overline{F(-\theta)}\), by the entire-quadrature criterion. If \(D\) misses all the segments, then \(L+E_\infty\subset E_\Gamma\). Hence
\[
    \operatorname{codim}_E E_\Gamma>\delta-r
       \quad\Longrightarrow\quad D\cap\bigcup_{\gamma\in\Gamma}\gamma\ne\varnothing .
\]
When \(r=\delta\) each failing segment is compulsory on its own. In particular this holds at every doublet, since \(L=E\). For the first finite selection it suffices to use \(r\ge1\), independently of the observed pattern. [Entire-quadrature test from the far column](../unique-deficient-direction.md)

There is a symmetry consequence in every dimension. Suppose \(r=\delta\) and a finite group of isometries preserves \(Q\), fixes \(x\), and has no common nonzero fixed vector in its linear action. Some finite segment from \(x\) fails for a mode since \(\delta\ge1\). The images of that segment under all group elements also fail, by invariance of the full eigenspace. Thus \(D\) meets a whole orbit of segment directions, with the same finite distance bound in each. This forces \(x\in\operatorname{conv}D\). The sum of the orbit unit vectors, counted with repetitions, is fixed by the group and hence zero. If the corresponding material intersections are \(x+t_jv_j\), with \(t_j>0\), weights proportional to \(1/t_j\) give a convex combination equal to \(x\). A convex \(D\) disjoint from \(Q\) is excluded. For planar cyclic symmetry there are already stronger lower bounds on eigenspace multiplicity from comparing several rotated incident directions. The segment test also applies to a chamber with no symmetry, including at higher multiplicity if its modes saturate the observed rank. [Earlier cyclic chamber bounds](../cyclic-discrepancy-chambers-without-global-obstacle-symmetry.md)

## All scalar traces on lines can pass at a genuine detached doublet

There is a physical Dirichlet scattering control in three dimensions in which only **one radial direction** from the detached chamber center fails, both quadratures vanish identically on that entire central line as scalar functions, and the chamber eigenspace has dimension exactly two. The illumination in this control has a smooth Herglotz density. It isolates the information still needed from the single traveling atom.

Take \(k=1\), \(A=0\), \(B=Le_3\), \(r=|x|\), \(s=|x-B|\), and
\[
 J(t)=t^{-3/2}J_{3/2}(t),\qquad Y(t)=t^{-3/2}Y_{3/2}(t).
\]
The total \(U=(x_1+ix_2)[Y(r)+J(s)]\) has incident part \((x_1+ix_2)[iJ(r)+J(s)]\) and outgoing part \(-i(x_1+ix_2)(J+iY)(r)\). For large \(L\), its real amplitude has two disjoint analytic zero surfaces of revolution, one enclosing \(A\) and the other enclosing \(B\). The first bounds the native obstacle. The second bounds the genuine detached room \(Q_L\), near the sphere of radius \(b\) about \(B\), where \(b\) is the first positive zero of \(J\). Its two transverse modes \(x_1[Y(r)+J(s)],x_2[Y(r)+J(s)]\) have eigenvalue one. [Incident density, native obstacle, and both wall traces](02-third.md)

Here is the exact multiplicity check. Choose \(L=\pi/2+2\pi j\) with \(j\) large, and put \(\mu=(x_3-L)/s\). Uniformly near \(s=b\), \(r=L+s\mu+O(L^{-1})\) and
\[
 Y(r)=-\sqrt{2/\pi}\,L^{-2}\cos(s\mu)+O(L^{-3}).
\]
These expansions also hold through two angular derivatives, directly from \(Y(t)=-\sqrt{2/\pi}(\cos t+t\sin t)/t^3\). Thus the radial wall of \(Q_L\) is
\[
       s=b+L^{-2}h(\mu)+O_{C^2}(L^{-3}),\qquad
       h(\mu)=\frac{\sqrt{2/\pi}}{J'(b)}\cos(b\mu).
\]
On the ball the eigenvalue one is precisely the first dipole triplet. The radial order-zero eigenvalues are \((j\pi/b)^2\), \(j\ge1\), and angular orders at least two have strictly higher first eigenvalue by the radial centrifugal term. In the axisymmetric subspace the dipole is simple, with eigenfunction \(s\mu J(s)\) and conormal proportional to \(\mu\). Along the axisymmetric wall \(s=b+\varepsilon h\) its Hadamard derivative is a nonzero constant times
\[
    \int_{-1}^{1}\mu^2\cos(b\mu)\,d\mu
            =2\sin(b)/b\ne0 .
\]
Indeed \(\int_{-1}^1(1-\mu^2)\cos(b\mu)\,d\mu=4(\sin b-b\cos b)/b^3=0\). Differentiating the simple eigenpair in the invariant subspace uses the usual zero-wall derivative \(\dot u=-h\partial_\nu u\) and Green's identity. The \(O_{C^2}(L^{-3})\) correction changes the ordered axisymmetric eigenvalue by \(O(L^{-3})\), by comparing the two pulled-back Rayleigh quotients under an axisymmetric collar map. The axial eigenvalue therefore differs from one. The full isolated cluster retains dimension three by the same variational continuity. As two transverse eigenfields remain exactly at one, they span its entire eigenspace on \(Q_L\). [Hadamard formula for simple eigenvalues](https://www.mdpi.com/2673-9909/4/4/65)

Every nonzero real combination of the two modes has a nonremovable dipole singularity at \(A\), and is real analytic everywhere else. From \(B\), all full-germ failures thus occur only on segments directed toward \(A\) and reaching it. On any other whole real line through \(B\) the modes restrict analytically for all real parameters. On the exceptional axial line both scalar restrictions are identically zero and have the zero analytic extension through \(A\). No central line-trace test detects the obstruction. This shows why the segment test requires ambient germs, and why independent quadratures and an exact detached doublet alone cannot force a broad set of singular directions. The example gives no detached wall for a single incident plane. The physical obstruction above still permits a host that meets the required segments.
